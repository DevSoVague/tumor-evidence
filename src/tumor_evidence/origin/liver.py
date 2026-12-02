"""`te origin liver-genes`: the liver-gene list for the pre-specified ablation, from TCGA only.

Source: TCGA solid-tissue-normal samples (barcode type 11) in the Xena TOIL matrix. The
patient of each normal sample is matched to its PanCanAtlas study. Normal liver = LIHC
adjacent-normal samples. A gene is a liver gene if, in log2(FPKM + 0.001):

    median over normal liver                                   >= MIN_LIVER (3.0)
    median over normal liver - max over other tissues' medians >= MIN_MARGIN (3.0, i.e. 8-fold)

"Other tissues" = every other study with >= MIN_NORMALS normals, except CHOL (its adjacent
normal is liver too). Only genes in the RNA model's input (shared, floor-filtered) count.
No MET500 data is read. Written to configs/origin_liver_genes.txt (Ensembl ID + symbol).
"""

from __future__ import annotations

from datetime import UTC, datetime

import numpy as np
import pandas as pd

from tumor_evidence import paths
from tumor_evidence.origin import sources
from tumor_evidence.origin.audit import PROBEMAP, TOIL, TOIL_MATRIX, _raw
from tumor_evidence.origin.features import read_toil_subset
from tumor_evidence.origin.modeling import LIVER_GENES_FILE, floor_filtered_genes, load_tables

MIN_LIVER = 3.0
MIN_MARGIN = 3.0
MIN_NORMALS = 10
LIVER_STUDY = "lihc"
ALSO_LIVER = ("chol",)


def liver_specific(values: pd.DataFrame, tissue: pd.Series, min_liver: float = MIN_LIVER,
                   min_margin: float = MIN_MARGIN, min_normals: int = MIN_NORMALS) -> pd.DataFrame:
    """values: normal samples x genes; tissue: study per sample. Returns the liver genes with
    their liver median, the highest other-tissue median and which tissue that was."""
    med = values.groupby(tissue.to_numpy()).median()
    counts = tissue.value_counts()
    others = [t for t in med.index if t != LIVER_STUDY and t not in ALSO_LIVER
              and counts.get(t, 0) >= min_normals]
    liver = med.loc[LIVER_STUDY]
    other_max = med.loc[others].max(axis=0)
    which = med.loc[others].idxmax(axis=0)
    ok = (liver >= min_liver) & (liver - other_max >= min_margin)
    out = pd.DataFrame({"liver_median": liver, "other_max_median": other_max,
                        "other_max_tissue": which, "margin": liver - other_max})[ok]
    return out.sort_values("margin", ascending=False)


def run() -> None:
    meta, rna, _ = load_tables()
    genes = floor_filtered_genes(rna, meta)
    del rna
    tcga = pd.read_parquet(paths.processed_dir() / "origin_tcga_samples.parquet")
    study_of = dict(zip(tcga["patient_id"], tcga["study"], strict=False))
    toil_path = _raw(TOIL, TOIL_MATRIX)
    normals = [c for c in sources.matrix_columns(toil_path)
               if c.startswith("TCGA-") and sources.tcga_sample_type_code(c) == "11"
               and sources.tcga_patient(c) in study_of]
    tissue = pd.Series([study_of[sources.tcga_patient(c)] for c in normals], index=normals)
    print(f"  streaming TOIL: {len(normals)} normal samples, {len(genes)} genes")
    values = read_toil_subset(toil_path, normals, genes)
    table = liver_specific(values, tissue)
    symbols = sources.read_probemap(_raw(TOIL, PROBEMAP))
    counts = tissue.value_counts()
    others = sorted(t for t in counts.index if t != LIVER_STUDY and t not in ALSO_LIVER
                    and counts[t] >= MIN_NORMALS)
    header = [
        "# Liver genes for the pre-specified liver-gene ablation (tissue of origin).",
        (f"# Written {datetime.now(UTC).date()} by `te origin liver-genes` from TCGA only "
        "(no MET500 data)."),
        "# Source: Xena TOIL tcga_RSEM_gene_fpkm, solid-tissue-normal samples (type 11).",
        f"# Normal liver: LIHC adjacent normal, n={counts.get(LIVER_STUDY, 0)}.",
        "# Other tissues (normals per study): "
        + ", ".join(f"{t.upper()} {counts[t]}" for t in others) + ".",
        (f"# Rule: liver median >= {MIN_LIVER} and liver median - max other-tissue median >= "
        f"{MIN_MARGIN} (log2 FPKM), among the {len(genes)} floor-filtered shared genes."),
        (f"# {len(table)} genes. Columns: ensembl_id, symbol, liver_median, margin, "
        "closest_other_tissue."),
    ]
    lines = [
        f"{g}\t{symbols.get(g, '')}\t{r.liver_median:.2f}\t{r.margin:.2f}\t{r.other_max_tissue}"
        for g, r in table.iterrows()
    ]
    LIVER_GENES_FILE.write_text("\n".join(header + lines) + "\n")
    print("\n".join(header))
    print("  top 20:", ", ".join(str(symbols.get(g, g)) for g in table.index[:20]))
    print(f"  saved {LIVER_GENES_FILE} ({len(table)} genes); liver median of medians "
          f"{np.median(table['liver_median']):.1f}")
