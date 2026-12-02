"""Shared tissue-of-origin model recipe: inputs, label-free feature rules, fitted bundles.

Used by `te origin train` (day 7, TCGA CV), `te origin fit-final` (day 8, all TCGA) and
`te origin external` (days 9-10, frozen MET500 test). Everything here is either label-free
(floor-gene rule, within-cohort TMB z-score) or fit on TCGA training rows only.

Feature rules (decided 2026-12-02, before any model was trained or MET500 prediction made):

* RNA: the 19,063 shared genes minus every gene at the log2(0.001) floor in > 95% of samples
  in EITHER cohort (TCGA in-scope training samples; all MET500 samples with RNA). The model
  then ranks each sample over the kept genes (`evaluate.rank_within_sample`), picks the
  top-variance genes on its training rows, standardizes and fits a multinomial LR with
  temperature scaling (`evaluate.OriginModel`).
* DNA: 299 pinned driver genes (0/1) + `tmb_z` = tmb_log10 z-scored within each cohort over
  all of that cohort's DNA-measured samples. Unmeasured samples have no DNA row: missing,
  never 0.
* Combined: late fusion (`evaluate.combine_late`, geometric mean of the calibrated RNA and
  DNA probabilities). A sample without DNA gets its RNA-only probabilities; without RNA,
  its DNA-only probabilities.
"""

from __future__ import annotations

import hashlib
import io
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from tumor_evidence import paths
from tumor_evidence.origin import sources
from tumor_evidence.origin.classes import IN_SCOPE
from tumor_evidence.origin.evaluate import OriginModel, combine_late

CLASSES: tuple[str, ...] = IN_SCOPE  # label index i = CLASSES[i]
FLOOR_SHARE = 0.95
TMB = "tmb_log10"
TMB_Z = "tmb_z"
MODALITIES = ("rna", "dna")
LIVER_GENES_FILE = paths.CONFIG_DIR / "origin_liver_genes.txt"


# ---------------------------------------------------------------- inputs


def load_tables(columns: list[str] | None = None) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """(metadata, RNA log2 values, DNA features) from data/processed (written by `te origin features`)."""
    d = paths.processed_dir()
    meta = pd.read_parquet(d / "origin_samples.parquet")
    meta.index = pd.Index(meta["sample_id"].to_numpy(), name=None)  # index AND column
    rna = pd.read_parquet(d / "origin_rna.parquet", columns=columns)
    dna = pd.read_parquet(d / "origin_dna.parquet")
    return meta, rna, dna


def label_index(labels: pd.Series) -> np.ndarray:
    """In-scope class names -> integer indices (raises on anything else)."""
    lookup = {c: i for i, c in enumerate(CLASSES)}
    bad = set(labels) - set(lookup)
    if bad:
        raise ValueError(f"labels outside the in-scope classes: {sorted(map(str, bad))}")
    return labels.map(lookup).to_numpy(int)


def floor_filtered_genes(rna: pd.DataFrame, meta: pd.DataFrame, share: float = FLOOR_SHARE,
                         floor: float = sources.FLOOR) -> list[str]:
    """Label-free rule: keep genes at the floor in <= `share` of each cohort's RNA samples.

    TCGA = in-scope training samples (cohort tcga); MET500 = every MET500 sample with RNA,
    whatever its group. Only expression values are read, never labels.
    """
    cohort = meta.loc[rna.index, "cohort"]
    keep = pd.Series(True, index=rna.columns)
    for name in ("tcga", "met500"):
        x = rna.loc[(cohort == name).to_numpy()]
        if len(x):
            keep &= (x <= floor + 1e-3).mean(axis=0) <= share
    return list(rna.columns[keep.to_numpy()])


def dna_features(dna: pd.DataFrame, meta: pd.DataFrame, drivers: list[str]) -> pd.DataFrame:
    """Driver 0/1 columns + tmb_z (tmb_log10 z-scored within each cohort, label-free)."""
    cohort = meta.loc[dna.index, "cohort"]
    tmb = dna[TMB].astype(float)
    z = tmb.groupby(cohort.to_numpy()).transform(lambda s: (s - s.mean()) / s.std(ddof=0))
    out = dna[drivers].astype(float).copy()
    out[TMB_Z] = z.to_numpy()
    return out


def read_gene_list(path: str | Path) -> list[str]:
    lines = [ln.strip() for ln in Path(path).read_text().splitlines()]
    return [ln.split("\t")[0] for ln in lines if ln and not ln.startswith("#")]


# ---------------------------------------------------------------- hashes


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def sha256_list(items: list[str]) -> str:
    """Hash of an ORDERED feature list (one item per line, trailing newline)."""
    return hashlib.sha256(("\n".join(items) + "\n").encode()).hexdigest()


# ---------------------------------------------------------------- fitted bundle


@dataclass
class ModalityModel:
    """A fitted OriginModel plus the ordered input columns it expects."""

    modality: str
    features: list[str]
    model: OriginModel
    meta: dict = field(default_factory=dict)

    def predict_proba(self, x: pd.DataFrame) -> np.ndarray:
        missing = set(self.features) - set(x.columns)
        if missing:
            raise KeyError(f"{self.modality}: {len(missing)} model features missing from input")
        return self.model.predict_proba(x[self.features].to_numpy(float))

    def contributions(self, x: pd.DataFrame, cls: np.ndarray) -> pd.DataFrame:
        """Per-sample, per-feature contribution to the logit of class `cls` (coef x scaled
        input), relative to the mean over classes. Rows = samples, columns = model features."""
        m = self.model
        xs = m._prep(x[self.features].to_numpy(float))[:, m.genes_]
        z = m.scaler_.transform(xs)
        coef = m.clf_.coef_ - m.clf_.coef_.mean(axis=0, keepdims=True)
        contrib = z * coef[np.asarray(cls)]
        cols = [self.features[i] for i in m.genes_]
        return pd.DataFrame(contrib, index=x.index, columns=cols)


def fit_modality(modality: str, x: pd.DataFrame, y: np.ndarray, *, C: float,
                 n_genes: int | None, rank: bool, seed: int = 0) -> ModalityModel:
    model = OriginModel(n_genes=n_genes, rank=rank, C=C, seed=seed).fit(x.to_numpy(float), y)
    return ModalityModel(modality, list(x.columns), model,
                         {"C": C, "n_genes": n_genes, "rank": rank, "seed": seed,
                          "n_train": len(y)})


def fuse(p_rna: np.ndarray | None, p_dna: np.ndarray | None,
         has_rna: np.ndarray, has_dna: np.ndarray) -> np.ndarray:
    """Combined probabilities: late fusion where both exist, else whichever modality exists."""
    n = len(has_rna)
    out = np.full((n, len(CLASSES)), np.nan)
    both = has_rna & has_dna
    if both.any():
        out[both] = combine_late(p_rna[both], p_dna[both])
    only_r = has_rna & ~has_dna
    out[only_r] = p_rna[only_r]
    only_d = has_dna & ~has_rna
    out[only_d] = p_dna[only_d]
    return out


def dump_bytes(obj) -> bytes:
    """Deterministic joblib bytes (so the file hash is reproducible for the same object)."""
    import joblib

    buf = io.BytesIO()
    joblib.dump(obj, buf, compress=3)
    return buf.getvalue()


def load_model(path: str | Path) -> ModalityModel:
    import joblib

    return joblib.load(path)
