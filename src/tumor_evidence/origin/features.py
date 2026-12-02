"""`te origin features`: the fair, reproducible TCGA (training) + MET500 (external test) tables.

No model is trained and nothing is fitted here: no normalisation, no gene selection, no
label-vs-feature statistic on MET500. The only fitted object is the data-quality PCA
(fit on TCGA only, MET500 projected), which never feeds a model.

Writes
    data/processed/origin_samples.parquet   METADATA, one row per sample used (both cohorts)
    data/processed/origin_rna.parquet       FEATURES, samples x shared genes, log2(FPKM+0.001)
    data/processed/origin_dna.parquet       FEATURES, DNA-measured samples x driver genes + TMB
    data/processed/origin_features.meta.json
    reports/origin_features.md              exclusions, final counts, leakage check, PCA notes
    reports/origin_pca.png                  PCA data-quality figure

Conventions
* `sample_id` is the row key everywhere: the TCGA barcode (TCGA-XX-XXXX-01) or the MET500
  cBioPortal sample ID (= patient ID, MO_1001). It is the parquet index of the feature
  tables, never a column. Metadata lives only in origin_samples.parquet.
* DNA "not measured" is not "no mutation": origin_dna.parquet has a row only for samples
  whose exome is in the public mutation file (dna_measured=True); a measured sample gets 0/1
  per gene. A sample missing from that table must be treated as missing, never as 0.
* RNA values stay in the raw shared unit. Per-sample ranks (`rank_transform`), variance-based
  gene selection and scaling happen inside the day-7 training folds.
"""

from __future__ import annotations

import json
import re
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from tumor_evidence import paths
from tumor_evidence.cbioportal import read_clinical
from tumor_evidence.her2.audit import markdown_table
from tumor_evidence.origin import sources
from tumor_evidence.origin.audit import (
    MC3,
    MC3_FILE,
    MET500_MATRIX,
    MET500_META,
    MET500_STUDY,
    MET500_XENA,
    PROBEMAP,
    TOIL,
    TOIL_MATRIX,
    _raw,
    met500_patients,
    tcga_samples,
)
from tumor_evidence.origin.classes import BY_NAME, IN_SCOPE, OTHER, OUT_OF_SCOPE, scope_of

DRIVER_FILE = paths.CONFIG_DIR / "driver_genes_bailey2018.txt"
# Coding, non-silent variant classes, identical for both cohorts. Left out on purpose:
# Silent, UTR/flank/intron/IGR/RNA, Splice_Region (MET500 MAF only) and "large deletion"
# (MC3 only), so neither caller contributes a class the other cannot emit.
NONSILENT = frozenset(
    {
        "Missense_Mutation",
        "Nonsense_Mutation",
        "Frame_Shift_Del",
        "Frame_Shift_Ins",
        "In_Frame_Del",
        "In_Frame_Ins",
        "Splice_Site",
        "Nonstop_Mutation",
        "Translation_Start_Site",
    }
)
TMB = "tmb_log10"
GENE_ID_RE = re.compile(r"^ENSG(\d{11}|R\d{10})\.\d+$")  # ENSGR = GENCODE v23 PAR_Y copies
FLOOR_SHARE = 0.95  # leakage check: gene at the floor in > 95% of one cohort's samples
PCA_GENES = 2000
PCA_COMPONENTS = 10
TOIL_CHUNK = 2000


# ---------------------------------------------------------------- pure helpers


def read_driver_genes(path: str | Path = DRIVER_FILE) -> list[str]:
    """One symbol per line, '#' comments ignored. Raises on duplicates."""
    genes = [ln.strip() for ln in Path(path).read_text().splitlines()]
    genes = [g for g in genes if g and not g.startswith("#")]
    if len(set(genes)) != len(genes):
        raise ValueError(f"{path}: duplicate gene symbols")
    return genes


def rank_transform(x: pd.DataFrame) -> pd.DataFrame:
    """Per-sample (row) rank of each gene divided by the number of genes, in (0, 1].

    Ties (e.g. the many genes at the log2(0.001) floor) get their average rank, so a sample's
    output depends only on its own values: nothing is fitted, safe to apply to any cohort.
    NaN stays NaN (and is not counted in that row's gene total).
    """
    n = x.notna().sum(axis=1).replace(0, np.nan)
    return x.rank(axis=1, method="average").div(n, axis=0).astype(np.float32)


def mutation_features(calls: pd.DataFrame, measured: list[str], genes: list[str],
                      classes: frozenset[str] = NONSILENT) -> pd.DataFrame:
    """Binary driver-gene indicators + log10(1 + non-silent calls) for MEASURED samples only.

    calls: sample_id, gene, variant_class (one row per variant). Samples not in `measured`
    are dropped; measured samples without any qualifying call get all zeros. Unmeasured
    samples get no row at all (missing, not "no mutation").
    """
    measured = list(dict.fromkeys(measured))
    keep = calls[calls["variant_class"].isin(classes) & calls["sample_id"].isin(measured)]
    tmb = keep.groupby("sample_id").size().reindex(measured, fill_value=0)
    hits = keep[keep["gene"].isin(genes)].drop_duplicates(["sample_id", "gene"])
    out = pd.crosstab(hits["sample_id"], hits["gene"]).clip(upper=1)
    out = out.reindex(index=measured, columns=genes, fill_value=0).astype(np.int8)
    out[TMB] = np.log10(1 + tmb.to_numpy()).astype(np.float32)
    out.index.name = "sample_id"
    out.columns.name = None
    return out


def one_per_patient(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """Keep one sample per patient: RNA+DNA first, then RNA, then DNA, then sample ID.

    Returns (kept rows, boolean Series over df.index marking dropped duplicates).
    """
    score = df["has_rna"].astype(int) * 2 + df["dna_measured"].astype(int)
    order = df.assign(_s=-score).sort_values(["patient_id", "_s", "sample_id"])
    dup = order["patient_id"].duplicated()
    return order.loc[~dup].drop(columns="_s").sort_index(), dup.reindex(df.index)


def floor_share(x: pd.DataFrame, floor: float = sources.FLOOR) -> pd.Series:
    """Share of samples at the log2(0 + 0.001) floor, per gene (column)."""
    return (x <= floor + 1e-3).mean(axis=0)


def floor_imbalance(share_a: pd.Series, share_b: pd.Series, cut: float = FLOOR_SHARE) -> dict:
    """Genes at the floor in > cut of one cohort but not of the other (count only)."""
    a_only = share_a.index[(share_a > cut) & (share_b <= cut)]
    b_only = share_b.index[(share_b > cut) & (share_a <= cut)]
    return {"a_only": list(a_only), "b_only": list(b_only),
            "a_only_strong": list(a_only[share_b[a_only] < 0.5]),
            "b_only_strong": list(b_only[share_a[b_only] < 0.5])}


FORBIDDEN_NAME_PARTS = ("sample", "patient", "cohort", "study", "oncotree", "biopsy", "site",
                        "library", "diagnos", "cancer_type", "label", "scope", "run_id")


def leakage_problems(feature_columns: list[str], allowed: set[str],
                     meta: pd.DataFrame) -> tuple[list[str], list[str]]:
    """Feature column names that are not allowed features or that echo metadata.

    Returns (problems, coincidences). A column is a problem if it is outside `allowed`
    (the shared gene IDs / pinned driver list / TMB), equals a metadata column name, or
    contains a metadata word (sample, cohort, site, ...). A column that equals a metadata
    VALUE (sample/patient/run ID, OncoTree code, biopsy site, library, study, ...) is a
    problem too, unless it is a pinned feature name: then it is a name coincidence (gene ATM
    vs OncoTree ATM = atypical meningioma), reported but harmless, because the column's
    values come from the mutation file, not from metadata.
    """
    values = set()
    for col in meta.columns:
        if not (pd.api.types.is_numeric_dtype(meta[col]) or pd.api.types.is_bool_dtype(meta[col])):
            values |= {str(v) for v in meta[col].dropna().unique()}
    meta_names = {c.lower() for c in meta.columns}
    problems, coincidences = [], []
    for col in feature_columns:
        name = str(col)
        low = name.lower()
        if name not in allowed:
            problems.append(f"{name}: not a shared gene ID / driver gene / {TMB}")
        if low in meta_names:
            problems.append(f"{name}: equals a metadata column name")
        if name in values:
            if name in allowed:
                coincidences.append(name)
            else:
                problems.append(f"{name}: equals a metadata value")
        if any(p in low for p in FORBIDDEN_NAME_PARTS):
            problems.append(f"{name}: contains a metadata word")
    return problems, coincidences


# ---------------------------------------------------------------- sample tables


TCGA_TO_GROUP = {s: g for g in IN_SCOPE for s in BY_NAME[g].tcga_studies}


def tcga_table(raw: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """audit.tcga_samples rows of the in-scope studies -> (metadata rows kept, exclusions)."""
    df = raw[raw["study"].isin(TCGA_TO_GROUP)].copy()
    df["group"] = df["study"].map(TCGA_TO_GROUP)
    df["dna_measured"] = df["has_mutations"]
    df["primary01"] = df["sample_id"].map(sources.tcga_sample_type_code).eq("01")
    prim = df[df["primary01"]]
    usable = prim[prim["has_rna"] | prim["dna_measured"]]
    kept, dup = one_per_patient(usable)
    conflict = kept.groupby("patient_id")["group"].nunique().gt(1).sum()
    if conflict:
        raise ValueError(f"{conflict} TCGA patients have primaries in two classes")

    rows = []
    for group in IN_SCOPE:
        g = df["group"] == group
        p = g & df["primary01"]
        k = kept[kept["group"] == group]
        rows.append({
            "class": group,
            "TCGA studies": "+".join(s.upper() for s in BY_NAME[group].tcga_studies),
            "cBioPortal samples": int(g.sum()),
            "- not primary (type 01)": int((g & ~df["primary01"]).sum()),
            "primary": int(p.sum()),
            "- no RNA (not in TOIL)": int((p & ~df["has_rna"]).sum()),
            "- no DNA (not WXS or not in public MC3)": int((p & ~df["dna_measured"]).sum()),
            "- neither": int((p & ~df["has_rna"] & ~df["dna_measured"]).sum()),
            "- duplicate patient": int(dup[usable["group"] == group].sum()),
            "kept": len(k),
            "RNA": int(k["has_rna"].sum()),
            "DNA": int(k["dna_measured"].sum()),
            "RNA + DNA": int((k["has_rna"] & k["dna_measured"]).sum()),
        })
    meta = pd.DataFrame({
        "cohort": "tcga",
        "sample_id": kept["sample_id"],
        "patient_id": kept["patient_id"],
        "group": kept["group"],
        "label": kept["group"],
        "scope": "in",
        "tcga_study": kept["study"].str.upper(),
        "oncotree": kept["oncotree"],
        "cancer_type_detailed": kept["cancer_type_detailed"],
        "tcga_like_subtype": True,
        "biopsy_site": pd.NA,
        "library": pd.NA,
        "run_id": pd.NA,
        "libraries_available": pd.NA,
        "has_rna": kept["has_rna"],
        "dna_measured": kept["dna_measured"],
    })
    return meta, pd.DataFrame(rows).set_index("class")


def met500_table(pat: pd.DataFrame, measured_ids: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """audit.met500_patients rows -> (metadata for all MET500 patients, exclusions)."""
    df = pat.copy()
    df["scope"] = df["group"].map(scope_of)
    df["dna_measured"] = df["has_mutations"] & df["dna_sample_id"].isin(measured_ids)
    if df["dna_sample_id"].duplicated().any():
        raise ValueError("MET500: more than one cBioPortal sample per patient")
    groups = [*IN_SCOPE, *OUT_OF_SCOPE]
    others = sorted(set(df["group"]) - set(groups))
    rows = []
    for name, sel in [*((g, df["group"] == g) for g in groups),
                      ("other (pooled: " + ", ".join(o for o in others if o != OTHER)
                       + ", other)", df["scope"] == "other")]:
        g = df[sel]
        rna = g["has_rna"]
        dna = g["dna_measured"]
        rows.append({
            "group": name,
            "scope": g["scope"].iloc[0] if len(g) else "-",
            "cBioPortal patients": len(g),
            "- no RNA run": int((~rna).sum()),
            "- no DNA (not WXS or not in MAF)": int((~dna).sum()),
            "RNA": int(rna.sum()),
            "RNA polyA": int((rna & (g["library"] == "polyA")).sum()),
            "RNA capture": int((rna & (g["library"] == "capture")).sum()),
            "DNA": int(dna.sum()),
            "RNA + DNA": int((rna & dna).sum()),
            "RNA + DNA polyA": int((rna & dna & (g["library"] == "polyA")).sum()),
            "RNA + DNA capture": int((rna & dna & (g["library"] == "capture")).sum()),
            "RNA, TCGA-like subtype": int((rna & g["tcga_like"]).sum()),
        })
    meta = pd.DataFrame({
        "cohort": "met500",
        "sample_id": df["dna_sample_id"],
        "patient_id": df["patient_id"],
        "group": df["group"],
        "label": df["group"].where(df["scope"] == "in"),
        "scope": df["scope"],
        "tcga_study": df["group"].map(
            lambda g: "+".join(s.upper() for s in BY_NAME[g].tcga_studies) if g in BY_NAME else pd.NA
        ),
        "oncotree": df["oncotree"],
        "cancer_type_detailed": df["cancer_type_detailed"],
        "tcga_like_subtype": df["tcga_like"],
        "biopsy_site": df["biopsy_site"],
        "library": df["library"],
        "run_id": df["run_id"],
        "libraries_available": df["libraries_available"],
        "has_rna": df["has_rna"],
        "dna_measured": df["dna_measured"],
    })
    return meta, pd.DataFrame(rows).set_index("group")


# ---------------------------------------------------------------- matrix readers


def read_toil_subset(path: str | Path, columns: list[str], genes: list[str],
                     chunksize: int = TOIL_CHUNK) -> pd.DataFrame:
    """Stream the TOIL matrix, keeping only `columns` (samples) and `genes` (rows).

    Returns samples x genes float32 in the order given. Memory ~ output size + one chunk.
    """
    wanted = set(genes)
    first = sources.matrix_columns(path)
    missing = set(columns) - set(first)
    if missing:
        raise KeyError(f"{path}: {len(missing)} requested samples not in the matrix")
    with sources._open_text(path) as fh:
        id_col = fh.readline().split("\t", 1)[0]
    parts = []
    reader = pd.read_csv(path, sep="\t", usecols=[id_col, *columns], index_col=0,
                         dtype={c: np.float32 for c in columns}, chunksize=chunksize,
                         engine="c")
    for chunk in reader:
        parts.append(chunk[chunk.index.isin(wanted)])
    mat = pd.concat(parts)
    if mat.index.duplicated().any():
        raise ValueError(f"{path}: duplicate gene rows")
    lost = wanted - set(mat.index)
    if lost:
        raise KeyError(f"{path}: {len(lost)} requested genes not in the matrix")
    out = mat.loc[genes, columns].T
    out.index.name = "sample_id"
    out.columns.name = None
    return out.astype(np.float32)


def read_met500_subset(path: str | Path, run_to_sample: dict[str, str],
                       genes: list[str]) -> pd.DataFrame:
    runs = list(run_to_sample)
    with sources._open_text(path) as fh:
        id_col = fh.readline().split("\t", 1)[0]
    mat = pd.read_csv(path, sep="\t", usecols=[id_col, *runs], index_col=0,
                      dtype={r: np.float32 for r in runs})
    out = mat.loc[genes, runs].T.rename(index=run_to_sample)
    out.index.name = "sample_id"
    out.columns.name = None
    return out.astype(np.float32)


# ---------------------------------------------------------------- PCA (data quality only)


def pca_scores(train: pd.DataFrame, test: pd.DataFrame, n_genes: int = PCA_GENES,
               n_components: int = PCA_COMPONENTS) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray]:
    """Per-sample ranks; top-variance genes, centring and PCA all fit on `train` only."""
    from sklearn.decomposition import PCA

    r_train, r_test = rank_transform(train), rank_transform(test)
    top = r_train.var(axis=0).nlargest(n_genes).index
    mean = r_train[top].mean(axis=0)
    pca = PCA(n_components=n_components, random_state=0)
    a = pca.fit_transform((r_train[top] - mean).to_numpy())
    b = pca.transform((r_test[top] - mean).to_numpy())
    cols = [f"PC{i + 1}" for i in range(n_components)]
    return (pd.DataFrame(a, index=train.index, columns=cols),
            pd.DataFrame(b, index=test.index, columns=cols), pca.explained_variance_ratio_)


def cohort_shift(tr: pd.DataFrame, te: pd.DataFrame, groups: pd.Series) -> pd.DataFrame:
    """Per PC: (mean of each test subset - TCGA mean) / TCGA SD, and the share of test
    samples beyond the 99th percentile of TCGA's own Mahalanobis distance (all PCs)."""
    mu, sd = tr.mean(), tr.std()
    d_tr = np.sqrt((((tr - mu) / sd) ** 2).sum(axis=1))
    d_te = np.sqrt((((te - mu) / sd) ** 2).sum(axis=1))
    cut = d_tr.quantile(0.99)
    rows = []
    for name, idx in [("TCGA (reference)", None), *groups.groupby(groups).groups.items()]:
        if idx is None:
            sub, dist = tr, d_tr
        else:
            sub, dist = te.loc[idx], d_te.loc[idx]
        row = {"samples": name, "n": len(sub)}
        row.update({f"{pc} shift (TCGA SD)": round(float((sub[pc].mean() - mu[pc]) / sd[pc]), 2)
                    for pc in tr.columns[:4]})
        row["beyond TCGA 99th pct distance"] = f"{(dist > cut).mean():.0%}"
        rows.append(row)
    return pd.DataFrame(rows).set_index("samples")


SERIES = ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17")
GRAY, LIGHT_GRAY = "#8a8a8a", "#d4d4d4"


def plot_pca(tr: pd.DataFrame, te: pd.DataFrame, meta: pd.DataFrame, var: np.ndarray,
             out: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    m = meta.set_index("sample_id")
    mt, mm = m.loc[tr.index], m.loc[te.index]
    fig, axes = plt.subplots(1, 3, figsize=(17, 6.6), sharex=True, sharey=True)
    xl, yl = f"PC1 ({var[0]:.0%} of TCGA variance)", f"PC2 ({var[1]:.0%})"
    kw = {"s": 9, "linewidths": 0}

    ax = axes[0]
    ax.scatter(tr["PC1"], tr["PC2"], c=SERIES[0], alpha=0.35, label=f"TCGA primary (n={len(tr)})", **kw)
    ax.scatter(te["PC1"], te["PC2"], c=SERIES[1], alpha=0.8, label=f"MET500 metastasis (n={len(te)})",
               s=14, edgecolors="white", linewidths=0.4)
    ax.set_title("By cohort")

    ax = axes[1]
    colors = dict(zip(IN_SCOPE, SERIES[:5], strict=True))
    for g, c in colors.items():
        s = mt["group"] == g
        ax.scatter(tr.loc[s, "PC1"], tr.loc[s, "PC2"], c=c, alpha=0.25, **kw)
    for g, c in colors.items():
        s = mm["group"] == g
        ax.scatter(te.loc[s, "PC1"], te.loc[s, "PC2"], c=c, marker="^", s=26,
                   edgecolors="black", linewidths=0.4, label=f"{g} (TCGA {int((mt['group'] == g).sum())}"
                   f" / MET500 {int(s.sum())})")
    s = mm["scope"] != "in"
    ax.scatter(te.loc[s, "PC1"], te.loc[s, "PC2"], c=GRAY, marker="x", s=16, linewidths=0.8,
               label=f"MET500 out of scope / other ({int(s.sum())})")
    ax.set_title("By class (dots TCGA, triangles MET500)")

    ax = axes[2]
    ax.scatter(tr["PC1"], tr["PC2"], c=LIGHT_GRAY, alpha=0.5, label="TCGA (polyA)", **kw)
    for lib, c in (("polyA", SERIES[0]), ("capture", SERIES[1])):
        s = mm["library"] == lib
        ax.scatter(te.loc[s, "PC1"], te.loc[s, "PC2"], c=c, s=14, edgecolors="white",
                   linewidths=0.4, label=f"MET500 {lib} (n={int(s.sum())})")
    ax.set_title("MET500 by RNA library")

    for ax in axes:
        ax.set_xlabel(xl)
        ax.legend(fontsize=7.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.12),
                  ncol=2, markerscale=1.5)
        ax.grid(color="#eeeeee", linewidth=0.6)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel(yl)
    fig.suptitle("Data-quality PCA: per-sample ranks of the top 2,000 TCGA-variance shared genes; "
                 "fit on TCGA, MET500 projected (not a performance result)", fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------- build + report


def _peak_rss_mb() -> float:
    import resource
    import sys

    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / 1e6 if sys.platform == "darwin" else rss / 1e3


def run() -> None:
    started = time.monotonic()
    timings: dict[str, float] = {}

    def lap(name: str, t0: float) -> float:
        timings[name] = round(time.monotonic() - t0, 1)
        print(f"  {name}: {timings[name]} s")
        return time.monotonic()

    t = time.monotonic()
    drivers = read_driver_genes()
    met_calls = sources.read_maf_calls(_raw(MET500_STUDY, "data_mutations.txt"))
    mc3_calls = sources.read_mc3_calls(_raw(MC3, MC3_FILE))
    t = lap("read mutations", t)

    runs = sources.read_met500_runs(_raw(MET500_XENA, MET500_META))
    met_raw = paths.raw_dir(MET500_STUDY)
    pat = met500_patients(
        runs,
        read_clinical(met_raw / "data_clinical_sample.txt"),
        read_clinical(_raw(MET500_STUDY, "data_gene_panel_matrix.txt")),
        met_calls["sample_id"].value_counts(),
    )
    met_meta, met_excl = met500_table(pat, set(met_calls["sample_id"]))

    toil_path = _raw(TOIL, TOIL_MATRIX)
    toil_cols = set(sources.matrix_columns(toil_path))
    studies = sorted({s for g in IN_SCOPE for s in BY_NAME[g].tcga_studies})
    tcga_raw = tcga_samples(studies, toil_cols, mc3_calls["sample_id"].value_counts())
    tcga_meta, tcga_excl = tcga_table(tcga_raw)
    meta = pd.concat([tcga_meta, met_meta], ignore_index=True)
    if meta["sample_id"].duplicated().any():
        raise ValueError("sample_id is not unique across cohorts")
    t = lap("sample tables", t)

    # ---- genes
    met_path = _raw(MET500_XENA, MET500_MATRIX)
    met_ids = sources.matrix_row_ids(met_path)
    toil_ids = sources.matrix_row_ids(toil_path)
    shared = sorted(set(met_ids) & set(toil_ids))
    symbols = sources.read_probemap(_raw(TOIL, PROBEMAP))
    t = lap("gene IDs", t)

    # ---- RNA
    tcga_rna_ids = tcga_meta.loc[tcga_meta["has_rna"], "sample_id"].tolist()
    print(f"  streaming TOIL: {len(tcga_rna_ids)} of {len(toil_cols)} columns, {len(shared)} genes")
    rna_tcga = read_toil_subset(toil_path, tcga_rna_ids, shared)
    t = lap("TOIL subset", t)
    met_rna_rows = met_meta[met_meta["has_rna"]]
    rna_met = read_met500_subset(met_path, dict(zip(met_rna_rows["run_id"], met_rna_rows["sample_id"],
                                                    strict=True)), shared)
    rna = pd.concat([rna_tcga, rna_met])
    t = lap("MET500 subset", t)

    # ---- DNA
    measured = meta.loc[meta["dna_measured"], "sample_id"].tolist()
    calls = pd.concat([mc3_calls, met_calls], ignore_index=True)
    dna = mutation_features(calls, measured, drivers)
    t = lap("DNA features", t)

    # ---- checks
    assert set(rna.index) == set(meta.loc[meta["has_rna"], "sample_id"])
    assert set(dna.index) == set(meta.loc[meta["dna_measured"], "sample_id"])
    allowed = set(shared) | set(drivers) | {TMB}
    rna_leaks, rna_coinc = leakage_problems(list(rna.columns), set(shared), meta)
    dna_leaks, dna_coinc = leakage_problems(list(dna.columns), set(drivers) | {TMB}, meta)
    leaks = {"RNA": rna_leaks, "DNA": dna_leaks}
    if any(leaks.values()):
        raise AssertionError(f"feature columns echo metadata: {leaks}")
    assert all(GENE_ID_RE.match(c) for c in rna.columns)
    assert not (set(rna.columns) | set(dna.columns)) - allowed
    assert rna.index.name == dna.index.name == "sample_id"
    assert all(dt.kind in "fiu" for dt in [*rna.dtypes.unique(), *dna.dtypes.unique()])
    met_ids_set = set(met_meta["sample_id"])
    tcga_ids = set(tcga_meta["sample_id"])
    in_met = rna.index.isin(list(met_ids_set))
    fs_t, fs_m = floor_share(rna.loc[~in_met]), floor_share(rna.loc[in_met])
    imbalance = floor_imbalance(fs_t, fs_m)
    const_t = rna.loc[~in_met].std(axis=0).eq(0)
    const_m = rna.loc[in_met].std(axis=0).eq(0)
    dna_t = dna.loc[dna.index.isin(list(tcga_ids)), drivers].sum()
    dna_m = dna.loc[dna.index.isin(list(met_ids_set)), drivers].sum()
    t = lap("checks", t)

    # ---- PCA (TCGA fit, MET500 projected)
    sc_t, sc_m, var = pca_scores(rna_tcga, rna_met)
    lib = met_meta.set_index("sample_id").loc[sc_m.index, "library"]
    shift = cohort_shift(sc_t, sc_m, "MET500 " + lib)
    plot_pca(sc_t, sc_m, meta, var, paths.REPORTS_DIR / "origin_pca.png")
    t = lap("PCA", t)

    # ---- write
    processed = paths.processed_dir()
    processed.mkdir(parents=True, exist_ok=True)
    meta.to_parquet(processed / "origin_samples.parquet", index=False)
    rna.to_parquet(processed / "origin_rna.parquet")
    dna.to_parquet(processed / "origin_dna.parquet")
    t = lap("write parquet", t)
    total = round(time.monotonic() - started, 1)
    peak = round(_peak_rss_mb())

    facts = {
        "drivers": drivers, "shared": shared, "met_ids": met_ids, "toil_ids": toil_ids,
        "symbols": symbols, "imbalance": imbalance, "fs_t": fs_t, "fs_m": fs_m,
        "const_t": int(const_t.sum()), "const_m": int(const_m.sum()),
        "const_both": int((const_t & const_m).sum()),
        "dna_t": dna_t, "dna_m": dna_m, "var": var, "shift": shift,
        "dups": {"MET500 MAF": met_calls.attrs["duplicates_dropped"],
                 "TCGA MC3": mc3_calls.attrs["duplicates_dropped"]},
        "classes_t": mc3_calls["variant_class"].value_counts(),
        "classes_m": met_calls["variant_class"].value_counts(),
        "absent_m": sum(g not in set(met_calls["gene"]) and dna_m[g] == 0 and dna_t[g] > 0
                        for g in drivers),
        "rna_nan": int(rna.isna().sum().sum()), "timings": timings, "total": total, "peak": peak,
        "rna_shape": rna.shape, "dna_shape": dna.shape,
        "coincidences": _coincidences(rna_coinc + dna_coinc, meta),
    }
    text = report(meta, tcga_excl, met_excl, dna, facts)
    out = paths.REPORTS_DIR / "origin_features.md"
    out.write_text(text)
    (processed / "origin_features.meta.json").write_text(json.dumps({
        "built_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "samples": len(meta), "rna_shape": list(rna.shape), "dna_shape": list(dna.shape),
        "rna_unit": "log2(FPKM + 0.001), float32, not normalised",
        "dna": "int8 0/1 non-silent coding call per driver gene + tmb_log10; rows = measured only",
        "nonsilent_classes": sorted(NONSILENT),
        "driver_list": DRIVER_FILE.name, "n_drivers": len(drivers),
        "runtime_s": total, "peak_rss_mb": peak,
    }, indent=2) + "\n")
    print(text)
    print(f"(saved to {out}; {total} s, peak RSS {peak} MB)")


def _coincidences(names: list[str], meta: pd.DataFrame) -> str:
    out = []
    for name in names:
        cols = [c for c in meta.columns if meta[c].astype(str).eq(name).any()]
        n = int(meta[cols].astype(str).eq(name).any(axis=1).sum())
        out.append(f"`{name}` (metadata column {', '.join(cols)}; {n} sample(s))")
    return "; ".join(out) or "none"


def pca_observation(shift: pd.DataFrame) -> str:
    """One data-driven sentence per MET500 library from the cohort_shift table."""
    lines = []
    for name, row in shift.drop(index="TCGA (reference)").iterrows():
        pcs = {c.split()[0]: v for c, v in row.items() if c.endswith("(TCGA SD)")}
        worst = max(pcs, key=lambda k: abs(pcs[k]))
        lines.append(
            f"- {name} (n={row['n']}): largest mean shift on {worst} ({pcs[worst]:+.2f} TCGA SD); "
            f"{row['beyond TCGA 99th pct distance']} lie beyond the distance that contains 99% "
            "of TCGA samples."
        )
    lines.append(
        "- Reading: a shift near 0 and a small share beyond the TCGA 99% distance mean the "
        "projected MET500 samples sit inside the TCGA cloud; a large share means a cohort or "
        "library offset that the rank transform did not remove. See the figure for the class "
        "panel; no MET500 class statistic is computed here."
    )
    return "\n".join(lines)


def final_counts(meta: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for group in [*IN_SCOPE, *OUT_OF_SCOPE, "other (pooled)"]:
        sel = meta["scope"].eq("other") if group.startswith("other") else meta["group"].eq(group)
        for cohort in ("tcga", "met500"):
            g = meta[sel & meta["cohort"].eq(cohort)]
            if not len(g):
                continue
            rna, dna = g["has_rna"], g["dna_measured"]
            row = {"class": group, "scope": g["scope"].iloc[0], "cohort": cohort,
                   "samples": len(g), "RNA": int(rna.sum()), "DNA": int(dna.sum()),
                   "RNA + DNA": int((rna & dna).sum())}
            for lib in ("polyA", "capture"):
                lb = g["library"].eq(lib)
                row[f"RNA + DNA, {lib}"] = int((rna & dna & lb).sum()) if cohort == "met500" else "-"
            rows.append(row)
    return pd.DataFrame(rows).set_index("class")


def _sym(ids, symbols: pd.Series, top: int = 12) -> str:
    names = [str(symbols.get(i, i)) for i in ids[:top]]
    return ", ".join(names) + (f", +{len(ids) - top} more" if len(ids) > top else "")


def report(meta: pd.DataFrame, tcga_excl: pd.DataFrame, met_excl: pd.DataFrame,
           dna: pd.DataFrame, f: dict) -> str:
    stamp = datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC")
    imb = f["imbalance"]
    drivers = f["drivers"]
    zero_m = [g for g in drivers if f["dna_m"][g] == 0 and f["dna_t"][g] > 0]
    zero_t = [g for g in drivers if f["dna_t"][g] == 0 and f["dna_m"][g] > 0]
    zero_both = [g for g in drivers if f["dna_t"][g] == 0 and f["dna_m"][g] == 0]
    used = sorted(NONSILENT)
    vc = pd.DataFrame({"TCGA MC3": f["classes_t"], "MET500 MAF": f["classes_m"]}).fillna(0).astype(int)
    vc["used"] = ["yes" if c in NONSILENT else "no" for c in vc.index]
    vc.index.name = "variant class"
    vc = vc.sort_values(["used", "TCGA MC3"], ascending=[False, False])
    timing = ", ".join(f"{k} {v} s" for k, v in f["timings"].items())
    n_shared, n_met, n_toil = len(f["shared"]), len(f["met_ids"]), len(f["toil_ids"])
    shift = f["shift"]

    parts = [
        "# Tissue of origin: feature tables",
        (f"Generated {stamp} by `te origin features`. No model was trained, nothing was fitted "
         "on MET500, and no MET500 label-vs-feature statistic was computed: this report has "
         "counts, a leakage check and a data-quality PCA (fit on TCGA, MET500 projected)."),
        "## Outputs (data/processed/)",
        markdown_table(pd.DataFrame([
            ("origin_samples.parquet", f"{len(meta)} rows", ("METADATA only: cohort, IDs, class, "
             "scope, TCGA study, OncoTree, TCGA-like subtype, biopsy site, library, run ID, "
             "has_rna, dna_measured")),
            ("origin_rna.parquet", f"{f['rna_shape'][0]} x {f['rna_shape'][1]}",
             ("index sample_id; versioned Ensembl IDs; log2(FPKM+0.001) float32, raw (no "
             "normalisation, no gene selection)")),
            ("origin_dna.parquet", f"{f['dna_shape'][0]} x {f['dna_shape'][1]}",
             (f"index sample_id; {len(drivers)} driver genes int8 0/1 + `{TMB}` "
             "(log10(1 + non-silent coding calls), cohort-specific); rows = DNA-measured only")),
        ], columns=["file", "shape", "content"]).set_index("file")),
        ("**Missing is not zero.** A sample with `dna_measured=False` has **no row** in "
         "origin_dna.parquet; a measured sample with no qualifying call has a row of zeros. "
         "Day 7 must join with `how=\"left\"` and keep NaN as missing, never fill with 0. "
         "Per-sample ranks for RNA: `features.rank_transform` (rank / n genes, ties averaged; "
         "nothing fitted). Variance-based gene selection and scaling go inside the training folds."),
        "## Exclusions: TCGA (training; in-scope studies only)",
        ("A sample is kept if it is a primary solid tumour (barcode type 01) with RNA (TOIL) "
         "or DNA (exome-sequenced and present in public MC3), one per patient (preferring "
         "RNA + DNA). The '-' columns count samples removed at or flagged by each step; "
         "'no RNA' and 'no DNA' overlap, only 'neither' is dropped. The out-of-scope TCGA studies "
         "(CHOL, BLCA, SKCM) are not read: they are never trained."),
        markdown_table(tcga_excl),
        "## Exclusions: MET500 (external test; all 500 patients kept)",
        ("Every MET500 patient is kept in the metadata (one biopsy each). RNA: one run per patient, "
         "polyA if available, else capture (`sources.choose_runs`). DNA: WXS-profiled and present "
         "in the cBioPortal MAF. Out-of-scope and other groups are never trained."),
        markdown_table(met_excl),
        "## Final counts (class x cohort)",
        markdown_table(final_counts(meta)),
        "## Genes",
        "\n".join([
            (f"- RNA: TOIL {n_toil} rows, MET500 {n_met} rows; **{n_shared} shared versioned "
            f"Ensembl IDs kept**; dropped {n_toil - n_shared} TOIL-only and {n_met - n_shared} "
            "MET500-only IDs."),
            f"- RNA missing values in the kept matrix: {f['rna_nan']}.",
            (f"- DNA: {len(drivers)} driver genes from Bailey et al. 2018 (Cell) Table S1, pinned "
            "in `configs/driver_genes_bailey2018.txt` (source URL + sha256 in its header). "
            "Chosen from TCGA MC3 by the original authors; no MET500 data was used to choose "
            "or drop genes. All are kept, including those never mutated in a cohort (below)."),
            (f"- Variant classes used in both cohorts: {', '.join(used)}. Duplicate variant rows "
            f"dropped: {f['dups']}."),
        ]),
        markdown_table(vc),
        ("MET500's MAF has almost no Silent calls (the Michigan pipeline filtered them), and "
         "Splice_Region / 'large deletion' exist in one file only: all excluded, so both "
         "cohorts use the same nine classes. Capture kits and callers still differ, so "
         f"`{TMB}` must be standardised within each cohort."),
        "## Leakage check",
        "\n".join([
            "Programmatic assertions in `features.run` (the command fails if any is violated):",
            "",
            ("- PASS: every RNA feature column is a shared versioned Ensembl ID "
            f"(`{GENE_ID_RE.pattern}`); every DNA column is a pinned driver gene or `{TMB}`."),
            ("- PASS: no feature column name equals a metadata column name or any metadata value "
            "(sample / patient / run IDs, OncoTree codes, diagnosis text, biopsy sites, "
            "libraries, studies, cohort names) or contains a metadata word "
            f"({', '.join(FORBIDDEN_NAME_PARTS)})."),
            ("- NOTE: feature names that coincide with a metadata value (allowed, since the "
             f"column is a pinned feature whose values come from the assay): {f['coincidences']}."),
            ("- PASS: sample_id is the parquet index of both feature tables, not a column; all "
            "feature dtypes are numeric; metadata is only in origin_samples.parquet."),
            ("- PASS: the RNA rows are exactly the samples with `has_rna`, the DNA rows exactly "
            "those with `dna_measured`."),
        ]),
        "### Pipeline-artifact candidates (counted, not dropped)",
        "\n".join([
            (f"- RNA genes at the log2(0.001) floor in > {FLOOR_SHARE:.0%} of **TCGA** samples "
             f"but not of MET500: **{len(imb['a_only'])}** (MET500 floor share < 50%: "
             f"{len(imb['a_only_strong'])}). Examples: {_sym(imb['a_only'], f['symbols'])}."),
            (f"- RNA genes at the floor in > {FLOOR_SHARE:.0%} of **MET500** samples but not of "
             f"TCGA: **{len(imb['b_only'])}** (TCGA floor share < 50%: "
             f"{len(imb['b_only_strong'])}). Examples: {_sym(imb['b_only'], f['symbols'])}. "
             f"Of these, {sum(g.startswith('ENSGR') for g in imb['b_only'])} are PAR_Y copies "
             "(ENSGR IDs) and most others belong to multi-copy families (USP17L, CT45/CT47, "
             "GAGE12, PRR20): reads that map to several copies are dropped by MET500's "
             "featureCounts but shared out by TCGA's RSEM. Core chrY genes (RPS4Y1, DDX3Y, "
             "KDM5D, UTY, ...) are not affected."),
            (f"- RNA genes constant within TCGA: {f['const_t']}; within MET500: {f['const_m']}; "
             f"in both: {f['const_both']}."),
            (f"- Driver genes never mutated in MET500 but mutated in TCGA: {len(zero_m)} "
             f"({', '.join(zero_m) or '-'}); {f['absent_m']} of them never appear in the MET500 "
             "MAF under any class (checked by hand for current HGNC aliases such as H3-3A: none "
             "found), so these are zero counts in 500 exomes, not symbol mismatches (HLA-A/B may "
             "be filtered by the MET500 caller). Never mutated in TCGA but in MET500: "
             f"{len(zero_t)}; in neither: {len(zero_both)}."),
            ("- These are the genes a model could use to tell the cohorts apart for technical "
             "reasons. Day 7 decides whether to drop them (e.g. require < 95% floor in TCGA "
             "training folds) and the liver-gene ablation handles the biopsy-organ signal."),
        ]),
        "## PCA data-quality check",
        "![PCA](origin_pca.png)",
        (f"Per-sample ranks of the {n_shared} shared genes; the {PCA_GENES} highest-variance "
         f"genes, the centring and the {PCA_COMPONENTS}-component PCA are all fit on the TCGA "
         "training samples only, and MET500 is projected. Explained TCGA variance PC1-PC4: "
         + ", ".join(f"{v:.1%}" for v in f["var"][:4]) + ". Cohort-level shift of the MET500 "
         "projections (no labels used):"),
        markdown_table(shift),
        pca_observation(shift),
        "## Runtime",
        f"Total {f['total']} s; peak RSS {f['peak']} MB. Steps: {timing}.",
    ]
    return "\n\n".join(parts) + "\n"
