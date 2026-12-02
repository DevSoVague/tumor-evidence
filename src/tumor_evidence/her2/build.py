"""Build the HER2 table: one row per tumor with ERBB2 DNA, RNA, protein and the clinical label.

Output: data/processed/her2_tumors.parquet (+ .meta.json with units and data provenance).

Columns
    cohort, sample_id, patient_id
    dna        continuous ERBB2 copy number (units differ by cohort, see meta)
    dna_call   GISTIC2 discrete call: -2 deep loss .. 0 neutral .. 2 high-level amplification
    rna        ERBB2 mRNA, log2 scale
    protein    HER2 protein, log2 scale (mass spec in CPTAC, RPPA antibody in TCGA)
    complete   dna, rna and protein all present
    her2_status, her2_decided_by, ihc_fish_discordant   clinical reference label
    + cohort-specific clinical columns (IHC score, FISH ratio, purity, ...)

Values stay on each cohort's own scale. Standardize within cohort when modeling; never pool
raw values across cohorts.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from tumor_evidence import paths
from tumor_evidence.cbioportal import read_clinical, read_matrix_rows
from tumor_evidence.her2.labels import UNKNOWN, Her2Label, cptac_label, tcga_label

ASSAYS = ("dna", "dna_call", "rna", "protein")
OUTPUT_NAME = "her2_tumors.parquet"


@dataclass(frozen=True)
class Assay:
    file: str
    row: str
    unit: str
    match: str = "symbol"
    log2p1: bool = False


@dataclass(frozen=True)
class Cohort:
    name: str
    study: str
    dna: Assay
    dna_call: Assay
    rna: Assay
    protein: Assay
    primary_tumors_only: bool
    labels: Callable[[pd.DataFrame], pd.DataFrame]


def _label_frame(patients: pd.DataFrame, labels: list[Her2Label], **extra) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "her2_status": [lab.status for lab in labels],
            "her2_decided_by": [lab.decided_by for lab in labels],
            "ihc_fish_discordant": [lab.ihc_fish_discordant for lab in labels],
            **extra,
        },
        index=pd.Index(patients["PATIENT_ID"], name="patient_id"),
    )


def _cptac_labels(patients: pd.DataFrame) -> pd.DataFrame:
    labels = [cptac_label(v) for v in patients["ERBB2_UPDATED_CLINICAL_STATUS"]]
    return _label_frame(
        patients,
        labels,
        # The paper's own call from research DNA + protein. Reference only, never a label.
        paper_pg_status=patients["ERBB2_PROTEOGENOMIC_STATUS"].str.lower().to_numpy(),
        tumor_purity=pd.to_numeric(patients["ESTIMATE_TUMORPURITY"], errors="coerce").to_numpy(),
    )


def _tcga_labels(patients: pd.DataFrame) -> pd.DataFrame:
    labels = [
        tcga_label(ihc, fish)
        for ihc, fish in zip(patients["IHC_HER2"], patients["HER2_FISH_STATUS"], strict=True)
    ]
    return _label_frame(
        patients,
        labels,
        ihc_status=patients["IHC_HER2"].str.lower().to_numpy(),
        ihc_score=pd.to_numeric(patients["HER2_IHC_SCORE"], errors="coerce").to_numpy(),
        fish_status=patients["HER2_FISH_STATUS"].str.lower().to_numpy(),
        fish_ratio=pd.to_numeric(patients["HER2_CENT17_RATIO"], errors="coerce").to_numpy(),
    )


GISTIC = "GISTIC2 call (-2..2)"

COHORTS: dict[str, Cohort] = {
    "cptac2020": Cohort(
        name="cptac2020",
        study="brca_cptac_2020",
        dna=Assay("data_log2_cna.txt", "ERBB2", "log2 copy-number ratio (GISTIC2 input)"),
        dna_call=Assay("data_cna.txt", "ERBB2", GISTIC),
        rna=Assay("data_mrna_seq_fpkm.txt", "ERBB2", "log2 FPKM"),
        protein=Assay("data_protein_quantification.txt", "ERBB2", "log2 ratio, TMT mass spec"),
        primary_tumors_only=False,
        labels=_cptac_labels,
    ),
    "tcga": Cohort(
        name="tcga",
        study="brca_tcga",
        dna=Assay("data_linear_cna.txt", "ERBB2", "capped relative linear copy number (SNP6)"),
        dna_call=Assay("data_cna.txt", "ERBB2", GISTIC),
        rna=Assay("data_mrna_seq_v2_rsem.txt", "ERBB2", "log2(RSEM + 1)", log2p1=True),
        protein=Assay("data_rppa.txt", "ERBB2|HER2", "RPPA log2, total HER2 antibody", "exact"),
        primary_tumors_only=True,  # TCGA sample type 01; drops the few metastases (06)
        labels=_tcga_labels,
    ),
}


def build_cohort(cohort: Cohort, raw: Path) -> pd.DataFrame:
    _require_files(cohort, raw)

    columns = {}
    for name in ASSAYS:
        assay: Assay = getattr(cohort, name)
        values = read_matrix_rows(raw / assay.file, [assay.row], match=assay.match)[assay.row]
        if assay.log2p1:
            values = np.log2(values.clip(lower=0) + 1)
        columns[name] = values
    # Building from a dict of Series outer-joins on sample ID; each file orders columns its own way.
    df = pd.DataFrame(columns)
    df.index.name = "sample_id"
    if cohort.primary_tumors_only:
        df = df[df.index.str.endswith("-01")]

    samples = read_clinical(raw / "data_clinical_sample.txt").set_index("SAMPLE_ID")
    df = df.join(samples["PATIENT_ID"].rename("patient_id"), how="left")
    _drop_with_warning(df, df["patient_id"].isna(), cohort, "samples missing from clinical table")
    df = df[df["patient_id"].notna()]
    _drop_with_warning(df, df["patient_id"].duplicated(), cohort, "extra samples per patient")
    df = df[~df["patient_id"].duplicated()]

    labels = cohort.labels(read_clinical(raw / "data_clinical_patient.txt"))
    df = df.reset_index().merge(labels, left_on="patient_id", right_index=True, how="left")
    df["her2_status"] = df["her2_status"].fillna(UNKNOWN)
    df["ihc_fish_discordant"] = df["ihc_fish_discordant"].fillna(False).astype(bool)
    df["complete"] = df[["dna", "rna", "protein"]].notna().all(axis=1)
    df.insert(0, "cohort", cohort.name)
    return df


def build(cohort_names: list[str] | None = None) -> Path:
    names = cohort_names or list(COHORTS)
    frames, meta = [], {}
    for name in names:
        cohort = COHORTS[name]
        raw = paths.raw_dir(cohort.study)
        frame = build_cohort(cohort, raw)
        frames.append(frame)
        meta[name] = {
            "study": cohort.study,
            "datahub_ref": _datahub_ref(raw),
            "units": {a: getattr(cohort, a).unit for a in ASSAYS},
            "tumors": len(frame),
        }
        print(f"  {name}: {len(frame)} tumors, {int(frame['complete'].sum())} with all 3 assays")

    table = pd.concat(frames, ignore_index=True)
    out = paths.processed_dir() / OUTPUT_NAME
    out.parent.mkdir(parents=True, exist_ok=True)
    table.to_parquet(out, index=False)
    out.with_suffix(".meta.json").write_text(
        json.dumps(
            {"built_at": datetime.now(UTC).isoformat(timespec="seconds"), "cohorts": meta},
            indent=2,
        )
        + "\n"
    )
    print(f"  wrote {out}")
    return out


def _require_files(cohort: Cohort, raw: Path) -> None:
    needed = [getattr(cohort, a).file for a in ASSAYS]
    needed += ["data_clinical_sample.txt", "data_clinical_patient.txt"]
    missing = [f for f in needed if not (raw / f).exists()]
    if missing:
        raise SystemExit(
            f"{cohort.name}: missing {', '.join(missing)} in {raw}. Run `te fetch {cohort.study}`."
        )


def _drop_with_warning(df: pd.DataFrame, mask: pd.Series, cohort: Cohort, why: str) -> None:
    if mask.any():
        print(f"  {cohort.name}: dropping {int(mask.sum())} {why}")


def _datahub_ref(raw: Path) -> str | None:
    manifest = raw / "MANIFEST.json"
    if not manifest.exists():
        return None
    refs = {entry["ref"] for entry in json.loads(manifest.read_text()).values()}
    return refs.pop() if len(refs) == 1 else sorted(refs)
