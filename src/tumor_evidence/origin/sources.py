"""Readers for the tissue-of-origin inputs (see configs/datasets.yaml, project `origin`).

* Xena genomic matrices (MET500 `M.mx.log2.txt.gz`, TCGA TOIL `tcga_RSEM_gene_fpkm.gz`):
  gzip TSV, first column = versioned Ensembl gene ID, one column per sample. Values are
  log2(FPKM + 0.001) in both. Only the header and the ID column are read here; the full
  matrices (60k x 10.5k for TOIL) are never loaded whole.
* MET500 run annotation (Xena `M.meta.plus.txt`): one row per RNA sequencing run. The run ID
  encodes the library: "MO_1001-capt-SI_..." (exome capture) or "MO_1001-poly-SI_..." (polyA).
* Mutations: the MET500 cBioPortal MAF (one row per variant, sample = patient ID) and the
  TCGA MC3 Xena file (columns sample, chr, start, end, reference, alt, gene, effect, ...).
"""

from __future__ import annotations

import gzip
import re
from collections.abc import Iterator
from pathlib import Path

import pandas as pd

from tumor_evidence.cbioportal import NA_TOKENS

LIBRARIES = {"capt": "capture", "poly": "polyA"}
_RUN_RE = re.compile(r"^(?P<patient>[^-]+)-(?P<lib>capt|poly)-")
# TCGA RNA-seq libraries are poly(A)-selected, so polyA is the MET500 library closest to the
# training data. Capture runs are used only for patients without a polyA run.
LIBRARY_PREFERENCE = ("polyA", "capture")
FLOOR = -9.9658  # log2(0 + 0.001), rounded as in both Xena matrices


def _open_text(path: str | Path):
    path = Path(path)
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def library_from_run(run_id: str) -> str:
    """'MO_1001-poly-SI_5663-C19FAACXX' -> 'polyA'. Raises on an unrecognised ID."""
    match = _RUN_RE.match(run_id)
    if match is None:
        raise ValueError(f"cannot read the library from MET500 run ID {run_id!r}")
    return LIBRARIES[match["lib"]]


def patient_from_run(run_id: str) -> str:
    match = _RUN_RE.match(run_id)
    if match is None:
        raise ValueError(f"cannot read the patient from MET500 run ID {run_id!r}")
    return match["patient"]


def read_met500_runs(path: str | Path) -> pd.DataFrame:
    """One row per MET500 RNA run: run_id, patient_id, library, biopsy_site, ...

    `patient_id` comes from the annotation's `sample_source` column and is checked against
    the patient prefix of the run ID.
    """
    raw = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    raw = raw.where(~raw.isin(NA_TOKENS))
    runs = pd.DataFrame(
        {
            "run_id": raw["Sample_id"],
            "patient_id": raw["sample_source"],
            "library": raw["Sample_id"].map(library_from_run),
            "biopsy_site": raw["biopsy_tissue"].fillna("unknown"),
            "xena_cohort": raw["cohort"],
            "xena_tissue": raw["tissue"],
            "xena_test": raw["test"].str.upper().eq("TRUE"),
            "tumor_content": pd.to_numeric(raw["tc"], errors="coerce"),
        }
    )
    mismatch = runs["run_id"].map(patient_from_run) != runs["patient_id"]
    if mismatch.any():
        bad = runs.loc[mismatch, "run_id"].tolist()[:5]
        raise ValueError(f"{path}: run ID prefix differs from sample_source for {bad}")
    if runs["run_id"].duplicated().any():
        raise ValueError(f"{path}: duplicate run IDs")
    return runs


def choose_runs(runs: pd.DataFrame, preference=LIBRARY_PREFERENCE) -> pd.DataFrame:
    """Keep one RNA run per patient: the first library in `preference` that the patient has.

    Ties within a library (several runs of the same library) are broken by run ID so the
    choice is deterministic. Adds n_runs and libraries_available columns.
    """
    rank = {lib: i for i, lib in enumerate(preference)}
    unknown = set(runs["library"]) - set(rank)
    if unknown:
        raise ValueError(f"no preference given for libraries {sorted(unknown)}")
    ordered = runs.assign(_rank=runs["library"].map(rank)).sort_values(["patient_id", "_rank", "run_id"])
    per_patient = ordered.groupby("patient_id")
    chosen = ordered.drop_duplicates("patient_id").drop(columns="_rank").set_index("patient_id")
    chosen["n_runs"] = per_patient.size()
    chosen["libraries_available"] = per_patient["library"].agg(
        lambda s: "+".join(sorted(set(s), key=rank.get))
    )
    return chosen.reset_index()


def matrix_columns(path: str | Path) -> list[str]:
    """Sample IDs of a Xena genomic matrix (header minus the first, gene-ID column)."""
    with _open_text(path) as fh:
        return fh.readline().rstrip("\n").split("\t")[1:]


def iter_matrix_rows(path: str | Path) -> Iterator[tuple[str, str]]:
    """Yield (row ID, rest of line) for each data row, without splitting the values."""
    with _open_text(path) as fh:
        fh.readline()
        for line in fh:
            row_id, _, rest = line.rstrip("\n").partition("\t")
            yield row_id, rest


def matrix_row_ids(path: str | Path) -> list[str]:
    return [row_id for row_id, _ in iter_matrix_rows(path)]


def matrix_value_summary(path: str | Path, n_rows: int = 2000) -> dict:
    """min / median / max and the share of values at the log2(0.001) floor in the first rows."""
    values: list[float] = []
    rows = 0
    for _, rest in iter_matrix_rows(path):
        if rows >= n_rows:
            break
        values += [float(v) for v in rest.split("\t") if v not in NA_TOKENS]
        rows += 1
    s = pd.Series(values, dtype=float)
    return {
        "rows": rows,
        "min": float(s.min()),
        "median": float(s.median()),
        "max": float(s.max()),
        "at_floor": float((s.round(4) == FLOOR).mean()),
    }


def unversioned(gene_id: str) -> str:
    """'ENSG00000141736.13' -> 'ENSG00000141736' (PAR_Y suffixes are kept)."""
    head, _, tail = gene_id.partition(".")
    return head + tail[tail.find("_"):] if "_" in tail else head


def read_probemap(path: str | Path) -> pd.Series:
    """Xena probe map -> Series gene ID -> gene symbol."""
    df = pd.read_csv(path, sep="\t", dtype=str, usecols=["id", "gene"])
    return df.set_index("id")["gene"]


def read_maf_counts(path: str | Path) -> pd.Series:
    """Mutations per sample in a cBioPortal MAF, after dropping duplicate variant rows.

    A duplicate is the same sample, chromosome, start, reference and alternate allele.
    """
    cols = ["Tumor_Sample_Barcode", "Chromosome", "Start_Position", "Reference_Allele",
            "Tumor_Seq_Allele2"]
    df = pd.read_csv(path, sep="\t", comment="#", dtype=str, usecols=cols)
    return _count(df.drop_duplicates(), "Tumor_Sample_Barcode", n_raw=len(df))


def read_mc3_counts(path: str | Path) -> pd.Series:
    """Mutations per sample in the Xena MC3 file, after dropping duplicate variant rows."""
    df = pd.read_csv(path, sep="\t", dtype=str, usecols=["sample", "chr", "start", "reference", "alt"])
    return _count(df.drop_duplicates(), "sample", n_raw=len(df))


def read_maf_calls(path: str | Path) -> pd.DataFrame:
    """MAF variant rows -> sample_id, gene, variant_class (duplicate variants dropped as in
    `read_maf_counts`). attrs["duplicates_dropped"] records how many rows were removed."""
    cols = ["Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode", "Chromosome",
            "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2"]
    df = pd.read_csv(path, sep="\t", comment="#", dtype=str, usecols=cols)
    return _calls(df, "Tumor_Sample_Barcode", "Hugo_Symbol", "Variant_Classification",
                  ["Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2"])


def read_mc3_calls(path: str | Path) -> pd.DataFrame:
    """Xena MC3 rows -> sample_id, gene, variant_class (duplicate variants dropped)."""
    df = pd.read_csv(path, sep="\t", dtype=str,
                     usecols=["sample", "chr", "start", "reference", "alt", "gene", "effect"])
    return _calls(df, "sample", "gene", "effect", ["chr", "start", "reference", "alt"])


def _calls(df: pd.DataFrame, sample: str, gene: str, effect: str, variant: list[str]) -> pd.DataFrame:
    n_raw = len(df)
    df = df.drop_duplicates([sample, *variant])
    out = pd.DataFrame(
        {"sample_id": df[sample].to_numpy(), "gene": df[gene].to_numpy(),
         "variant_class": df[effect].to_numpy()}
    )
    out.attrs["duplicates_dropped"] = n_raw - len(df)
    return out


def _count(df: pd.DataFrame, sample_col: str, *, n_raw: int) -> pd.Series:
    counts = df[sample_col].value_counts().rename("n_mutations")
    counts.index.name = "sample_id"
    counts.attrs["duplicates_dropped"] = n_raw - len(df)
    return counts


def tcga_patient(sample_id: str) -> str:
    """'TCGA-3B-A9HI-01' -> 'TCGA-3B-A9HI'."""
    return "-".join(sample_id.split("-")[:3])


def tcga_sample_type_code(sample_id: str) -> str:
    """'TCGA-3B-A9HI-01' -> '01' (01 primary solid tumor, 06 metastatic, 11 normal, ...)."""
    return sample_id.split("-")[3][:2]
