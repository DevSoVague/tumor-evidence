"""EXPLORATORY helpers: the frozen RNA model's view of TCGA and MET500, loaded once.

Shared by ood_diagnosis.py, ood_fix.py and conformal.py. Read-only use of the frozen model
(models/origin/rna.joblib) and the processed tables; nothing here fits anything on MET500.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from tumor_evidence import paths
from tumor_evidence.exploratory.ood import MODELS_DIR, embed
from tumor_evidence.origin import modeling
from tumor_evidence.origin.evaluate import patient_folds

SEED = 0
N_FOLDS = 5
ORGANS = ("liver", "lymph_node", "soft_tissue", "bone_marrow")
LIBRARIES = ("polyA", "capture")


@dataclass
class FrozenInputs:
    bundle: modeling.ModalityModel
    genes: list[str]
    tcga: pd.DataFrame      # TCGA in-scope primaries with RNA, sorted by sample_id
    met: pd.DataFrame       # MET500 patients with RNA, sorted by sample_id
    x_t: np.ndarray         # raw log2 inputs (floor-filtered genes)
    y_t: np.ndarray
    x_m: np.ndarray
    z_t: np.ndarray         # frozen model space: ranks -> its 5,000 genes -> its scaler
    z_m: np.ndarray
    logits_t: np.ndarray    # frozen classifier logits (before temperature)
    logits_m: np.ndarray
    proba_m: np.ndarray     # frozen temperature-scaled probabilities (== the frozen run)

    @property
    def scope(self) -> np.ndarray:
        return self.met["scope"].to_numpy()

    @property
    def y_m(self) -> np.ndarray:
        """MET500 class index for in-scope rows, -1 otherwise."""
        lookup = {c: i for i, c in enumerate(modeling.CLASSES)}
        return np.array([lookup.get(v, -1) if s == "in" else -1
                         for v, s in zip(self.met["label"], self.met["scope"], strict=True)])


def load(check_frozen_predictions: bool = True) -> FrozenInputs:
    genes = modeling.read_gene_list(MODELS_DIR / "rna_input_genes.txt")
    meta, rna, _ = modeling.load_tables(columns=genes)
    bundle = modeling.load_model(MODELS_DIR / "rna.joblib")
    if list(bundle.features) != genes:
        raise SystemExit("frozen RNA model inputs differ from models/origin/rna_input_genes.txt")
    tcga = meta[(meta["cohort"] == "tcga") & meta["has_rna"]].sort_values("sample_id")
    met = meta[(meta["cohort"] == "met500") & meta["has_rna"]].sort_values("sample_id")
    x_t = rna.loc[tcga["sample_id"], genes].to_numpy(float)
    x_m = rna.loc[met["sample_id"], genes].to_numpy(float)
    del rna
    m = bundle.model
    z_t, z_m = embed(m, x_t), embed(m, x_m)
    logits_t, logits_m = m.clf_.decision_function(z_t), m.clf_.decision_function(z_m)
    proba_m = m.temp_.transform(logits_m)
    if check_frozen_predictions:
        pred = pd.read_parquet(paths.processed_dir() / "origin_met500_predictions.parquet")
        pred = pred.set_index("sample_id").loc[met["sample_id"]]
        frozen = pred[[f"p_rna_{c}" for c in modeling.CLASSES]].to_numpy(float)
        if not np.allclose(frozen, proba_m, atol=1e-9):
            raise SystemExit("recomputed probabilities differ from the frozen MET500 run")
    return FrozenInputs(bundle, genes, tcga.reset_index(drop=True), met.reset_index(drop=True),
                        x_t, modeling.label_index(tcga["label"]), x_m, z_t, z_m,
                        logits_t, logits_m, proba_m)


def met_folds(y_in: np.ndarray, patients_in: np.ndarray, n_untrained: int,
              n_folds: int = N_FOLDS, seed: int = SEED) -> tuple[np.ndarray, np.ndarray]:
    """Fold ids for cross-fitting on MET500 in-scope patients, plus a fold for each untrained
    case (assigned at random, balanced). Untrained cases are only ever scored, never fit."""
    fold_in = np.full(len(y_in), -1)
    for f, (_, test) in enumerate(patient_folds(y_in, patients_in, n_splits=n_folds, seed=seed)):
        fold_in[test] = f
    rng = np.random.default_rng(seed)
    fold_un = rng.permutation(np.arange(n_untrained) % n_folds)
    return fold_in, fold_un
