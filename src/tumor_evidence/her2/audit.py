"""First look at the HER2 table: how many tumors are usable, and where DNA and protein disagree.

Writes reports/her2_audit.md and prints the same text.
"""

from __future__ import annotations

from datetime import UTC, datetime

import numpy as np
import pandas as pd

from tumor_evidence import paths
from tumor_evidence.her2.build import OUTPUT_NAME
from tumor_evidence.her2.labels import EQUIVOCAL, NEGATIVE, POSITIVE, UNKNOWN

AMPLIFIED = 2  # GISTIC2 high-level amplification
CASE_COLUMNS = ["patient_id", "dna_call", "z_dna", "z_rna", "z_protein", "her2_status",
                "her2_decided_by"]


def load() -> pd.DataFrame:
    path = paths.processed_dir() / OUTPUT_NAME
    if not path.exists():
        raise SystemExit(f"{path} not found. Run `te her2 build` first.")
    return pd.read_parquet(path)


def usable(df: pd.DataFrame) -> pd.Series:
    """All three assays present and a definite clinical label."""
    return df["complete"] & df["her2_status"].isin([POSITIVE, NEGATIVE])


def cohort_counts(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for name, g in df.groupby("cohort", sort=False):
        ok = usable(g)
        rows.append(
            {
                "cohort": name,
                "tumors": len(g),
                "DNA": int(g["dna"].notna().sum()),
                "RNA": int(g["rna"].notna().sum()),
                "protein": int(g["protein"].notna().sum()),
                "all 3 assays": int(g["complete"].sum()),
                "HER2+": int((g["her2_status"] == POSITIVE).sum()),
                "HER2-": int((g["her2_status"] == NEGATIVE).sum()),
                "equivocal": int((g["her2_status"] == EQUIVOCAL).sum()),
                "no label": int((g["her2_status"] == UNKNOWN).sum()),
                "usable": int(ok.sum()),
                "usable HER2+": int((ok & (g["her2_status"] == POSITIVE)).sum()),
            }
        )
    return pd.DataFrame(rows).set_index("cohort")


def dna_vs_clinical(df: pd.DataFrame, cohort: str) -> pd.DataFrame:
    g = df[(df["cohort"] == cohort) & usable(df)]
    amplified = np.where(g["dna_call"] >= AMPLIFIED, "amplified", "not amplified")
    table = pd.crosstab(pd.Series(amplified, name="DNA (GISTIC2)"), g["her2_status"].to_numpy())
    table.columns.name = "clinical"
    return table


def decided_by_counts(df: pd.DataFrame, cohort: str) -> pd.DataFrame:
    g = df[(df["cohort"] == cohort) & usable(df)]
    table = pd.crosstab(g["her2_decided_by"].fillna("-"), g["her2_status"])
    table.index.name = "decided by"
    table.columns.name = "clinical"
    return table


def robust_z(values: pd.Series) -> pd.Series:
    centered = values - values.median()
    scale = 1.4826 * centered.abs().median()
    return centered / scale if scale > 0 else centered * np.nan


def disagreement_cases(df: pd.DataFrame, cohort: str, n: int = 8):
    """Amplified tumors with the lowest protein, and non-amplified tumors with the highest.

    z-scores are robust (median/MAD) within the cohort, over tumors with DNA and protein.
    """
    g = df[(df["cohort"] == cohort) & df["dna"].notna() & df["protein"].notna()].copy()
    for col in ("dna", "rna", "protein"):
        g[f"z_{col}"] = robust_z(g[col])
    amp_low_protein = g[g["dna_call"] >= AMPLIFIED].nsmallest(n, "z_protein")[CASE_COLUMNS]
    protein_high_no_amp = g[g["dna_call"] < AMPLIFIED].nlargest(n, "z_protein")[CASE_COLUMNS]
    return amp_low_protein, protein_high_no_amp


def markdown_table(df: pd.DataFrame) -> str:
    frame = df.reset_index() if df.index.name or df.index.names[0] else df
    header = [str(c) for c in frame.columns]
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    for row in frame.itertuples(index=False):
        lines.append("| " + " | ".join(_fmt(v) for v in row) + " |")
    return "\n".join(lines)


def _fmt(value) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return "-"
    if isinstance(value, float | np.floating):
        return f"{value:.0f}" if float(value).is_integer() and abs(value) < 10 else f"{value:.2f}"
    return str(value)


def report(df: pd.DataFrame) -> str:
    stamp = datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC")
    parts = [
        "# HER2 data audit",
        (
            f"Generated {stamp} by `te her2 audit`. **Usable** = DNA, RNA and protein all "
            "present and a definite clinical label (positive or negative)."
        ),
        "## Tumors per cohort",
        markdown_table(cohort_counts(df)),
    ]
    for cohort in df["cohort"].unique():
        parts += [
            f"## {cohort}",
            "### Research DNA vs clinical label (usable tumors)",
            markdown_table(dna_vs_clinical(df, cohort)),
        ]
        if df.loc[df["cohort"] == cohort, "her2_decided_by"].nunique() > 1:
            discordant = int(df.loc[df["cohort"] == cohort, "ihc_fish_discordant"].sum())
            parts += [
                "### Which clinical test decided the label (usable tumors)",
                (
                    "FISH is a DNA test, so FISH-decided labels agree with research DNA partly "
                    f"by construction. IHC and FISH disagreed outright for {discordant} tumors."
                ),
                markdown_table(decided_by_counts(df, cohort)),
            ]
        amp_low, high_no_amp = disagreement_cases(df, cohort)
        parts += [
            "### DNA amplified, protein lowest",
            "Robust z-scores within the cohort. Candidates for the demo case.",
            markdown_table(amp_low.set_index("patient_id")),
            "### Protein highest, DNA not amplified",
            markdown_table(high_no_amp.set_index("patient_id")),
        ]
    return "\n\n".join(parts) + "\n"


def run() -> None:
    text = report(load())
    out = paths.REPORTS_DIR / "her2_audit.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text)
    print(text)
    print(f"(saved to {out})")
