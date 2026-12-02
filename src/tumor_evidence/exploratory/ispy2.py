"""EXPLORATORY: on I-SPY 2, does ERBB2 RNA or HER2 protein agree better with clinical HER2?

Post hoc, added after the HER2 benchmark (TCGA + CPTAC) was finished, as an independent check
on a third cohort. I-SPY 2 has no copy-number data, so this compares RNA with protein only.

Data (GEO, public, downloaded by `fetch` into data/raw/ispy2 with a MANIFEST.json):
  * GSE196093 (RPPA SubSeries of SuperSeries GSE196096): normalized LCM-RPPA, 139 endpoints,
    736 patients, plus clinical HER2 / HR / pCR / arm per patient in the series matrix.
    Total HER2 = endpoint `ERBB2.total` (Dako A0485); phospho `ERBB2.Y1248`, `ERBB2.Y877`.
  * GSE194040 (mRNA SubSeries): ComBat-adjusted gene-level Agilent 44K matrix, 988 arrays for
    987 patients (patient 629606 was arrayed on both platforms; we average the two), and the
    same clinical fields in its two series matrices (used to cross-check the HER2 label).
Join key: the 6-digit I-SPY 2 patient ID (RPPA sample title = mRNA `patient id` = gene-level
column name, minus a platform suffix for the one duplicate).

Analysis (fixed in this file before the first run):
  1. Threshold-free: AUC of ERBB2 RNA alone and HER2 total protein alone vs clinical HER2,
     1,000-sample patient bootstrap CIs, and the paired difference (protein - RNA).
  2. Reveal question: RNA-only, protein-only and RNA+protein logistic models (same model as the
     HER2 benchmark), 5-fold stratified patient-level CV; out-of-fold AUC and balanced accuracy
     at 0.5. Then the RNA-uncertain tumors (0.2 < out-of-fold P(HER2+ | RNA) < 0.8).
  3. The same AUC code on the TCGA strict and CPTAC tables, for a like-for-like comparison.

Run: uv run python -m tumor_evidence.exploratory.ispy2 fetch   (downloads, writes MANIFEST.json)
     uv run python -m tumor_evidence.exploratory.ispy2         (writes reports/her2_ispy2.{md,png})
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import sys
import time
import urllib.request
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedKFold

from tumor_evidence import paths
from tumor_evidence.her2 import audit, benchmark
from tumor_evidence.origin.evaluate import bootstrap_ci

GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series"
GEO_QUERY = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
RPPA_MATRIX = "GSE196093_series_matrix.txt.gz"
RPPA_PLATFORM = "GPL28470.txt"
GENE_LEVEL = "GSE194040_geneLevel_n988.txt.gz"
MRNA_MATRICES = ("GSE194040-GPL20078_series_matrix.txt.gz",
                 "GSE194040-GPL30493_series_matrix.txt.gz")
SOURCES = {
    # RPPA SubSeries: normalized LCM-RPPA values + HER2/HR/pCR/arm per patient (736).
    RPPA_MATRIX: f"{GEO_FTP}/GSE196nnn/GSE196093/matrix/GSE196093_series_matrix.txt.gz",
    # RPPA platform: endpoint ID -> gene, antibody vendor and catalogue number.
    RPPA_PLATFORM: f"{GEO_QUERY}?acc=GPL28470&targ=self&form=text&view=data",
    # mRNA SubSeries: batch-corrected gene-level Agilent 44K matrix (988 arrays, 987 patients).
    GENE_LEVEL: f"{GEO_FTP}/GSE194nnn/GSE194040/suppl/"
                "GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz",
    # mRNA SubSeries clinical characteristics, one matrix per array platform.
    MRNA_MATRICES[0]: f"{GEO_FTP}/GSE194nnn/GSE194040/matrix/{MRNA_MATRICES[0]}",
    MRNA_MATRICES[1]: f"{GEO_FTP}/GSE194nnn/GSE194040/matrix/{MRNA_MATRICES[1]}",
}
USER_AGENT = "tumor-evidence-fetch/0.1"

GENE = "ERBB2"
PROTEIN = "ERBB2.total"
PHOSPHO = ("ERBB2.Y1248", "ERBB2.Y877")
SEED = 0
N_FOLDS = 5
N_BOOT = 1000
UNCERTAIN = (0.2, 0.8)
MODELS = {"RNA only": ["z_rna"], "protein only": ["z_protein"],
          "RNA + protein": ["z_rna", "z_protein"]}
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600"]
GREY = "#8a8a8a"
# Published single-assay AUCs from reports/her2_benchmark.md (used if the HER2 table is absent).
PUBLISHED = {"TCGA strict": (459, 88, 0.93, 0.86), "CPTAC 2020": (95, 13, 0.96, 0.95)}


def raw_dir() -> Path:
    return paths.raw_dir("ispy2")


# ---------------------------------------------------------------- download


def fetch(force: bool = False) -> None:
    dest = raw_dir()
    dest.mkdir(parents=True, exist_ok=True)
    manifest_path = dest / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    for name, url in SOURCES.items():
        out = dest / name
        if out.exists() and not force and name in manifest:
            print(f"  have {name}")
            continue
        t0 = time.time()
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=300) as resp:
            data = resp.read()
        out.write_bytes(data)
        manifest[name] = {"url": url, "bytes": len(data),
                          "sha256": hashlib.sha256(data).hexdigest(),
                          "downloaded_utc": datetime.now(UTC).isoformat(timespec="seconds"),
                          "seconds": round(time.time() - t0, 1)}
        print(f"  got {name}: {len(data):,} bytes in {time.time() - t0:.1f}s")
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")


# ---------------------------------------------------------------- parsing


def _open_text(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def _unquote(value: str) -> str:
    return value.strip().strip('"')


def read_series_matrix(path: Path) -> tuple[pd.DataFrame, pd.DataFrame | None]:
    """A GEO series matrix -> (one row per sample, the data table as features x samples).

    Sample rows hold `title`, `geo_accession`, `platform_id` and every "key: value"
    characteristic as its own column (key lower-cased). The table is None if empty.
    """
    fields: dict[str, list[str]] = {}
    table_lines: list[str] = []
    in_table = False
    with _open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
            elif in_table:
                table_lines.append(line)
            elif line.startswith("!Sample_"):
                key, *values = line.split("\t")
                values = [_unquote(v) for v in values]
                if key == "!Sample_characteristics_ch1":
                    for v in values:
                        if ": " in v:
                            name = v.split(": ", 1)[0].strip().lower()
                            break
                    else:
                        continue
                    fields[name] = [v.split(": ", 1)[1] if ": " in v else None for v in values]
                elif key in ("!Sample_title", "!Sample_geo_accession", "!Sample_platform_id"):
                    fields[key.removeprefix("!Sample_")] = values
    samples = pd.DataFrame(fields)
    table = None
    if len(table_lines) > 1:
        table = pd.read_csv(io.StringIO("\n".join(table_lines)), sep="\t", index_col=0)
        table.index = [_unquote(str(i)) for i in table.index]
        table.columns = [_unquote(str(c)) for c in table.columns]
    return samples, table


def patient_id(column: str) -> str:
    """Gene-level column name -> patient ID ('629606-GPL16233' -> '629606')."""
    return str(column).strip().strip('"').split("-")[0]


def read_gene_rows(path: Path, genes: list[str]) -> pd.DataFrame:
    """Selected genes from the gene-level matrix as patients x genes.

    The header row has one fewer field than the data rows (no name for the gene column).
    Arrays from the same patient (one patient was arrayed on both platforms) are averaged.
    """
    wanted = set(genes)
    rows = {}
    with _open_text(path) as fh:
        header = [_unquote(h) for h in fh.readline().rstrip("\n").split("\t")]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            name = _unquote(parts[0])
            if name in wanted:
                rows[name] = pd.to_numeric(pd.Series(parts[1:]), errors="coerce").to_numpy()
    if len(header) == len(next(iter(rows.values()), header)) + 1:
        header = header[1:]  # header did include a name for the gene column
    missing = wanted - set(rows)
    if missing:
        raise ValueError(f"genes not in {path.name}: {sorted(missing)}")
    wide = pd.DataFrame(rows, index=header)[genes]
    wide.index = [patient_id(c) for c in wide.index]
    return wide.groupby(level=0).mean()


def build_table(rppa_samples: pd.DataFrame, rppa: pd.DataFrame, mrna_samples: pd.DataFrame,
                rna: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """One row per patient with RNA, protein and clinical HER2. Returns (table, counts).

    The HER2 label comes from the RPPA release; the mRNA release's label is a cross-check, and
    patients whose two labels disagree are dropped (and counted).
    """
    r = rppa_samples.rename(columns={"title": "patient_id"})
    r["patient_id"] = r["patient_id"].astype(str)
    prot = rppa.T[[PROTEIN, *PHOSPHO]].rename(columns={PROTEIN: "protein"})
    prot.columns = [c if c == "protein" else "p_" + c.split(".")[1] for c in prot.columns]
    r = r.join(prot, on="geo_accession")
    m = mrna_samples[["patient id", "her2", "hr"]].rename(
        columns={"patient id": "patient_id", "her2": "her2_mrna_release", "hr": "hr_mrna_release"})
    m = m.drop_duplicates("patient_id")
    t = r.merge(m, on="patient_id", how="left")
    t = t.join(rna[[GENE]].rename(columns={GENE: "rna"}), on="patient_id")
    counts = {"rppa_patients": len(t), "mrna_patients": int(rna.index.nunique()),
              "rppa_with_rna": int(t["rna"].notna().sum()),
              "rppa_with_label": int(t["her2"].isin(["0", "1"]).sum())}
    both = t["her2_mrna_release"].isin(["0", "1"]) & t["her2"].isin(["0", "1"])
    disagree = both & (t["her2"] != t["her2_mrna_release"])
    counts["label_disagreements"] = int(disagree.sum())
    keep = t["her2"].isin(["0", "1"]) & t["rna"].notna() & t["protein"].notna() & ~disagree
    t = t[keep].copy()
    t["y"] = t["her2"].astype(int)
    t["hr"] = pd.to_numeric(t["hr"], errors="coerce")
    t["z_rna"] = audit.robust_z(t["rna"])
    t["z_protein"] = audit.robust_z(t["protein"])
    counts["all_three"] = len(t)
    counts["her2_positive"] = int(t["y"].sum())
    cols = ["patient_id", "geo_accession", "y", "hr", "arm", "rna", "protein",
            *[c for c in t.columns if c.startswith("p_Y")], "z_rna", "z_protein"]
    if "rppa array (normalization key)" in t.columns:
        cols.append("rppa array (normalization key)")
    return t[[c for c in cols if c in t.columns]].reset_index(drop=True), counts


def load() -> tuple[pd.DataFrame, dict]:
    d = raw_dir()
    rppa_samples, rppa = read_series_matrix(d / RPPA_MATRIX)
    mrna_samples = pd.concat([read_series_matrix(d / f)[0] for f in MRNA_MATRICES])
    rna = read_gene_rows(d / GENE_LEVEL, [GENE])
    return build_table(rppa_samples, rppa, mrna_samples, rna)


# ---------------------------------------------------------------- analysis


def auc_ci(y, score, n_boot: int = N_BOOT):
    return bootstrap_ci(roc_auc_score, np.asarray(y), np.asarray(score), n_boot=n_boot,
                        seed=SEED)


def paired_auc_diff(y, score_a, score_b, n_boot: int = N_BOOT):
    """AUC(b) - AUC(a) on the same patients, with a paired bootstrap CI."""
    return bootstrap_ci(lambda yy, a, b: roc_auc_score(yy, b) - roc_auc_score(yy, a),
                        np.asarray(y), np.asarray(score_a), np.asarray(score_b),
                        n_boot=n_boot, seed=SEED)


def ba_ci(y, p, n_boot: int = N_BOOT):
    pred = (np.asarray(p) >= 0.5).astype(int)
    return bootstrap_ci(benchmark.balanced_accuracy, np.asarray(y), pred, n_boot=n_boot,
                        seed=SEED)


def paired_ba_diff(y, p_a, p_b, n_boot: int = N_BOOT):
    """Balanced accuracy of b minus a (threshold 0.5) on the same patients, paired bootstrap."""
    a = (np.asarray(p_a) >= 0.5).astype(int)
    b = (np.asarray(p_b) >= 0.5).astype(int)
    return bootstrap_ci(lambda yy, aa, bb: (benchmark.balanced_accuracy(yy, bb)
                                            - benchmark.balanced_accuracy(yy, aa)),
                        np.asarray(y), a, b, n_boot=n_boot, seed=SEED)


def changed_calls(y, p_before, p_after, mask=None) -> dict:
    """Calls (at 0.5) that change when protein is added: how many went wrong->right vs right->wrong."""
    y = np.asarray(y)
    a = (np.asarray(p_before) >= 0.5).astype(int)
    b = (np.asarray(p_after) >= 0.5).astype(int)
    m = np.ones(len(y), bool) if mask is None else np.asarray(mask, bool)
    ch = m & (a != b)
    return {"n": int(m.sum()), "changed": int(ch.sum()),
            "fixed": int((ch & (a != y) & (b == y)).sum()),
            "broke": int((ch & (a == y) & (b != y)).sum())}


def changed_calls_note(y, p_before, p_after, unc) -> str:
    u = changed_calls(y, p_before, p_after, unc)
    a = changed_calls(y, p_before, p_after)
    return (f"Of the {u['changed']} calls that changed in this group (n={u['n']}), adding protein "
            f"turned **{u['fixed']} wrong calls into right ones** and **{u['broke']} right calls "
            f"into wrong ones**. Across all {a['n']} patients: {a['changed']} calls changed, "
            f"{a['fixed']} fixed, {a['broke']} broken.")


def cross_validated(t: pd.DataFrame) -> pd.DataFrame:
    """Out-of-fold P(HER2+) per model; one row per patient, so folds are patient-level."""
    out = pd.DataFrame(index=t.index)
    skf = StratifiedKFold(N_FOLDS, shuffle=True, random_state=SEED)
    for train, test in skf.split(t, t["y"]):
        for name, cols in MODELS.items():
            model = benchmark.new_model().fit(t.iloc[train][cols], t.iloc[train]["y"])
            out.loc[t.index[test], name] = model.predict_proba(t.iloc[test][cols])[:, 1]
    return out


def _fmt(est, lo, hi, digits=3, signed=False) -> str:
    f = f"{{:{'+' if signed else ''}.{digits}f}}"
    return f"{f.format(est)} ({f.format(lo)} to {f.format(hi)})"


def model_rows(y: np.ndarray, oof: pd.DataFrame, mask: np.ndarray | None = None) -> pd.DataFrame:
    mask = np.ones(len(y), bool) if mask is None else mask
    yy = y[mask]
    rows = []
    for name in MODELS:
        p = oof[name].to_numpy()[mask]
        pred = (p >= 0.5).astype(int)
        row = {"model": name, "n": int(mask.sum()), "HER2+": int(yy.sum())}
        if 0 < yy.sum() < len(yy):
            row["out-of-fold AUC (95% CI)"] = _fmt(*auc_ci(yy, p))
        else:
            row["out-of-fold AUC (95% CI)"] = "-"
        row["balanced acc at 0.5 (95% CI)"] = _fmt(*ba_ci(yy, p))
        row["sens"] = f"{pred[yy == 1].mean():.2f}" if (yy == 1).any() else "-"
        row["spec"] = f"{1 - pred[yy == 0].mean():.2f}" if (yy == 0).any() else "-"
        rows.append(row)
    return pd.DataFrame(rows)


def reference_rows() -> tuple[list[dict], str]:
    """RNA and protein AUCs on TCGA strict and CPTAC with the same code, if the table exists."""
    try:
        df = audit.load()
        sets = {"TCGA strict": benchmark.prepare(df, "tcga", "strict"),
                "CPTAC 2020": benchmark.prepare(df, "cptac2020")}
    except (SystemExit, FileNotFoundError, KeyError) as exc:
        rows = [{"cohort": k, "n": n, "HER2+": pos, "AUC RNA": f"{r:.2f}",
                 "AUC protein": f"{p:.2f}", "protein - RNA": "-"}
                for k, (n, pos, r, p) in PUBLISHED.items()]
        return rows, f"published values from reports/her2_benchmark.md ({exc})"
    rows = []
    for name, g in sets.items():
        y = g["y"].to_numpy()
        rows.append({"cohort": name, "n": len(g), "HER2+": int(y.sum()),
                     "AUC RNA": _fmt(*auc_ci(y, g["z_rna"])),
                     "AUC protein": _fmt(*auc_ci(y, g["z_protein"])),
                     "protein - RNA": _fmt(*paired_auc_diff(y, g["z_rna"], g["z_protein"]),
                                           signed=True)})
    return rows, "recomputed here from data/processed/her2_tumors.parquet with the same code"


def run() -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t0 = time.time()
    t, counts = load()
    y = t["y"].to_numpy()

    # 1. Threshold-free single-assay AUCs and the paired difference.
    auc_rna = auc_ci(y, t["rna"])
    auc_prot = auc_ci(y, t["protein"])
    diff = paired_auc_diff(y, t["rna"], t["protein"])
    phospho = []
    for col in [c for c in t.columns if c.startswith("p_Y")]:
        ok = t[col].notna().to_numpy()
        phospho.append({"endpoint": f"ERBB2.{col[2:]} (phospho)", "n": int(ok.sum()),
                        "HER2+": int(y[ok].sum()),
                        "AUC (95% CI)": _fmt(*auc_ci(y[ok], t.loc[ok, col]))})

    # 2. Reveal question: CV models; RNA-uncertain subset.
    oof = cross_validated(t)
    all_rows = model_rows(y, oof)
    d_auc_cv = paired_auc_diff(y, oof["RNA only"], oof["RNA + protein"])
    d_ba_all = paired_ba_diff(y, oof["RNA only"], oof["RNA + protein"])
    unc = oof["RNA only"].between(*UNCERTAIN, inclusive="neither").to_numpy()
    unc_rows = model_rows(y, oof, unc)
    d_ba_unc = paired_ba_diff(y[unc], oof["RNA only"].to_numpy()[unc],
                              oof["RNA + protein"].to_numpy()[unc])
    flips = pd.crosstab(
        pd.Series(np.where(oof["RNA only"].to_numpy()[unc] >= 0.5, "RNA says +", "RNA says -"),
                  name="RNA only"),
        pd.Series(np.where(oof["RNA + protein"].to_numpy()[unc] >= 0.5, "+", "-"),
                  name="RNA + protein"))
    flip_note = changed_calls_note(y, oof["RNA only"].to_numpy(), oof["RNA + protein"].to_numpy(),
                                   unc)

    # 3. Reference cohorts.
    ref, ref_note = reference_rows()

    out = paths.REPORTS_DIR
    _figure(t, plt, out / "her2_ispy2.png")
    text = _report(counts, auc_rna, auc_prot, diff, phospho, all_rows, d_auc_cv, d_ba_all,
                   unc_rows, d_ba_unc, flips, ref, ref_note, t, time.time() - t0, flip_note)
    (out / "her2_ispy2.md").write_text(text)
    print(text)


def _figure(t: pd.DataFrame, plt, path: Path) -> None:
    y = t["y"].to_numpy()
    n, npos = len(y), int(y.sum())
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.6), constrained_layout=True)
    series = [("ERBB2 RNA (array)", t["rna"]), ("HER2 total protein (RPPA)", t["protein"])]
    for color, (name, s) in zip(COLORS, series, strict=False):
        fpr, tpr, _ = roc_curve(y, s)
        a1.plot(fpr, tpr, color=color, lw=2, label=f"{name}: AUC {roc_auc_score(y, s):.3f}")
    a1.plot([0, 1], [0, 1], color=GREY, lw=1, ls="--")
    a1.set(xlabel="False-positive rate (clinical HER2−)",
           ylabel="True-positive rate (clinical HER2+)",
           title=f"I-SPY 2: each assay alone vs clinical HER2\nn={n} patients ({npos} HER2+)")
    a1.legend(frameon=False, loc="lower right")
    for color, (label, val) in zip(COLORS, (("clinical HER2−", 0), ("clinical HER2+", 1)),
                                   strict=False):
        g = t[t["y"] == val]
        a2.scatter(g["z_rna"], g["z_protein"], s=10, alpha=0.6, color=color,
                   label=f"{label} (n={len(g)})", edgecolors="none")
    a2.axhline(0, color=GREY, lw=0.8)
    a2.axvline(0, color=GREY, lw=0.8)
    a2.set(xlabel="ERBB2 RNA (robust z within I-SPY 2)",
           ylabel="HER2 total protein (robust z within I-SPY 2)",
           title=f"RNA vs protein per patient (n={n})")
    a2.legend(frameon=False, loc="upper left")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def _verdict(lo: float, hi: float, better: str, worse: str) -> str:
    if lo > 0:
        return f"{better} is better (CI excludes 0)"
    if hi < 0:
        return f"{worse} is better (CI excludes 0)"
    return "no clear difference (CI includes 0)"


def _md(df: pd.DataFrame) -> str:
    head = "| " + " | ".join(map(str, df.columns)) + " |\n|" + "|".join("---" for _ in df.columns)
    return head + "|\n" + "\n".join("| " + " | ".join(str(v) for v in r) + " |"
                                    for r in df.itertuples(index=False))


def _report(counts, auc_rna, auc_prot, diff, phospho, all_rows, d_auc_cv, d_ba_all, unc_rows,
            d_ba_unc, flips, ref, ref_note, t, seconds, flip_note="") -> str:
    stamp = datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC")
    n, npos = counts["all_three"], counts["her2_positive"]
    hr = t["hr"]
    ref_rows = pd.DataFrame(ref + [{
        "cohort": "**I-SPY 2**", "n": n, "HER2+": npos, "AUC RNA": _fmt(*auc_rna),
        "AUC protein": _fmt(*auc_prot), "protein - RNA": _fmt(*diff, signed=True)}])
    platform = pd.DataFrame([
        {"cohort": "TCGA strict", "RNA": "RNA-seq (bulk)", "protein": "RPPA (bulk)",
         "labels": "clinical IHC/FISH, internally consistent records only",
         "population": "surgical primaries, all stages"},
        {"cohort": "CPTAC 2020", "RNA": "RNA-seq (bulk)", "protein": "mass-spec (TMT)",
         "labels": "centrally reviewed", "population": "surgical primaries"},
        {"cohort": "I-SPY 2", "RNA": "Agilent 44K arrays (bulk, ComBat across 2 platforms)",
         "protein": "RPPA on laser-capture-microdissected tumor epithelium",
         "labels": "trial HER2 status (1/0); IHC/FISH, see limitations",
         "population": "high-risk early-stage, neoadjuvant trial, pretreatment biopsies"},
    ])
    return f"""# EXPLORATORY: I-SPY 2 — does ERBB2 RNA or HER2 protein agree better with clinical HER2?

**Status: exploratory, post hoc.** Added after the HER2 benchmark was finished, as an
independent third cohort. Nothing here changes `reports/her2_benchmark.md` or any frozen
path. Generated {stamp} by `python -m tumor_evidence.exploratory.ispy2` ({seconds:.0f} s).
I-SPY 2 has no copy-number data, so only RNA vs protein can be tested.

## Result in brief

- {n} patients ({npos} HER2+) have ERBB2 RNA, total HER2 protein and clinical HER2.
- Alone, protein − RNA AUC = {_fmt(*diff, signed=True)}: {_verdict(diff[1], diff[2],
  "protein", "RNA")}. On TCGA strict, protein lost to RNA; here it does not.
- Adding protein to RNA (cross-validated): AUC {_fmt(*d_auc_cv, signed=True)}, balanced
  accuracy {_fmt(*d_ba_all, signed=True)}.
- RNA-uncertain tumors (n={int(unc_rows["n"].iloc[0])}, {int(unc_rows["HER2+"].iloc[0])}
  HER2+): balanced accuracy RNA + protein − RNA = {_fmt(*d_ba_unc, signed=True)}.

## Data

| source | contents used |
|---|---|
| [GSE196093](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196093) (RPPA SubSeries of [GSE196096](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196096)) | series matrix: normalized LCM-RPPA (139 endpoints) + `her2`, `hr`, `pcr`, `arm` per patient |
| [GPL28470](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL28470) | endpoint annotation: `ERBB2.total` = Dako A0485 (total HER2); `ERBB2.Y1248`, `ERBB2.Y877` = phospho |
| [GSE194040](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194040) (mRNA SubSeries) | gene-level, ComBat-adjusted Agilent 44K matrix (`ERBB2` row); series matrices for the label cross-check |

URLs, byte counts and sha256 are in `data/raw/ispy2/MANIFEST.json`.

| step | patients |
|---|---|
| with RPPA (GSE196093) | {counts["rppa_patients"]} |
| with mRNA (GSE194040, unique patients) | {counts["mrna_patients"]} |
| RPPA patients also in the mRNA matrix | {counts["rppa_with_rna"]} |
| RPPA patients with a HER2 label (0/1) | {counts["rppa_with_label"]} |
| HER2 label differs between the RPPA and mRNA releases | {counts["label_disagreements"]} |
| **RNA + total protein + clinical HER2** | **{n}** ({npos} HER2+, {n - npos} HER2−) |

HR+ {int((hr == 1).sum())}, HR− {int((hr == 0).sum())}. One patient (629606) has two arrays
(one per platform) in the mRNA matrix; the two values are averaged. Raw values are used for the
AUCs (log2 array signal; RPPA as released, standardized per array); robust z-scores within
I-SPY 2 feed the logistic models.

## 1. Each assay alone vs clinical HER2 (threshold-free)

| assay | n | HER2+ | AUC (95% CI) |
|---|---|---|---|
| ERBB2 RNA | {n} | {npos} | {_fmt(*auc_rna)} |
| HER2 total protein (RPPA) | {n} | {npos} | {_fmt(*auc_prot)} |
| **paired difference, protein − RNA** | {n} | {npos} | **{_fmt(*diff, signed=True)}** |

CIs: {N_BOOT} bootstrap resamples of patients (percentile); the paired difference resamples
the same patients for both assays.

Phospho-HER2 (recorded separately, not used in the models):

{_md(pd.DataFrame(phospho))}

## 2. Reveal question: does protein add to RNA?

Logistic regression (standardize + L2, C=1; the HER2 benchmark's model), {N_FOLDS}-fold
stratified CV over patients (seed {SEED}), out-of-fold predictions.

### All patients

{_md(all_rows)}

Paired, RNA + protein − RNA only: out-of-fold AUC {_fmt(*d_auc_cv, signed=True)};
balanced accuracy {_fmt(*d_ba_all, signed=True)}.

### RNA-uncertain tumors ({UNCERTAIN[0]} < out-of-fold P(HER2+ | RNA) < {UNCERTAIN[1]})

{_md(unc_rows)}

Paired balanced accuracy, RNA + protein − RNA only: **{_fmt(*d_ba_unc, signed=True)}**.

This group was selected on the RNA model's own probability, so RNA's AUC inside it is held
down by construction; compare balanced accuracy (the same patients, the same 0.5 cut) rather
than the AUC column.

Calls in this group (rows: RNA-only call; columns: RNA + protein call):

{_md(flips.reset_index())}

{flip_note}

## 3. Comparison with the HER2 benchmark cohorts

Single assay alone vs clinical HER2 ({ref_note}).

{_md(ref_rows)}

{_md(platform)}

![I-SPY 2 ROC and RNA vs protein](her2_ispy2.png)

## Limitations

- **Exploratory and post hoc.** Chosen after the TCGA/CPTAC results; one look, no tuning.
- **How clinical HER2 was decided is not in the GEO record** (only `her2: 1/0`). Wolf et al.
  2022 (Cancer Cell, PMID 35623341) define HER2+ as "IHC 3+ or FISH+ as currently defined in
  the trial"; the I-SPY 2 neratinib report (Park et al., NEJM 2016) says HER2 was assessed by
  IHC, FISH **and TargetPrint**, an Agilent-microarray ERBB2 mRNA assay. If TargetPrint ever
  decided a label, the RNA measure here (also Agilent arrays) has a built-in advantage. We
  could not tell from public records whether it did, or whether testing was local or central.
- **Platforms differ from TCGA/CPTAC:** expression arrays (two Agilent designs merged by ComBat)
  instead of RNA-seq; RPPA on **laser-capture-microdissected tumor epithelium**, while RNA is
  from the bulk biopsy. Microdissection may help protein (less stroma), so this is not a
  like-for-like tissue comparison.
- RPPA was standardized per array after resampling to a fixed receptor-subtype mix (HR/HER2),
  so the normalization used the HER2 labels' prevalence (not individual labels).
- **Population:** high-risk, early-stage tumors in a neoadjuvant trial (HR+/HER2− tumors
  with low MammaPrint risk were not eligible); HER2+ is {npos / n:.0%} here vs 19% in TCGA
  strict. Prevalence changes balanced accuracy's meaning less than AUC's, but the case mix
  differs.
- **Missing data:** RPPA exists only for 8 of 10 arms (no ganitumab or ganetespib arms), so
  {counts["mrna_patients"] - n} patients with arrays are not scored. No equivocal HER2
  category, IHC score or FISH ratio is released, so a TCGA-style "strict" label is impossible.
- Bootstrap CIs ignore the CV fitting variance; the RNA-uncertain group is small.
"""


if __name__ == "__main__":
    if sys.argv[1:] == ["fetch"]:
        fetch()
    elif sys.argv[1:] == ["fetch", "--force"]:
        fetch(force=True)
    else:
        run()
