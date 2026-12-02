"""`te origin external` (days 9-10): the frozen models on MET500. Nothing here is tuned.

1. `freeze.require_frozen()` first: refuses unless configs/frozen.yaml is committed and
   pushed, no prediction code / config / model changed after the freeze commit, and every
   frozen file (models, gene lists) matches its sha256.
2. Loads the frozen model bundles and thresholds; touches no setting.
3. Predicts every MET500 patient (in scope, out of scope, other) with RNA-only, DNA-only,
   combined (late fusion) and the pre-specified liver-gene ablation.
4. Runs the planned analyses A1-A10 from frozen.yaml in order; anything else is EXPLORATORY.

Writes reports/origin_external.md (+ origin_external_*.png),
data/processed/origin_met500_predictions.parquet and
data/processed/origin_met500_contributions.parquet (read by the case-review page).
"""

from __future__ import annotations

from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from tumor_evidence import paths
from tumor_evidence.her2.audit import markdown_table
from tumor_evidence.origin import plots
from tumor_evidence.origin.evaluate import (
    aurc,
    bootstrap_ci,
    fmt_ci,
    paired_difference,
    risk_coverage,
    threshold_for_coverage,
)
from tumor_evidence.origin.features import read_driver_genes
from tumor_evidence.origin.freeze import FROZEN_PATH, NotFrozenError, load_frozen, require_frozen
from tumor_evidence.origin.modeling import (
    CLASSES,
    ModalityModel,
    dna_features,
    fuse,
    load_model,
    load_tables,
    sha256_list,
)

MODELS = ("rna", "dna", "combined", "rna_no_liver", "combined_no_liver")
NAMES = {"rna": "RNA-only", "dna": "DNA-only", "combined": "combined",
         "rna_no_liver": "RNA-only, no liver genes", "combined_no_liver": "combined, no liver genes"}
ORGANS = ("liver", "lymph_node", "soft_tissue", "bone_marrow")
MIN_ORGAN = 10
FIXED_COVERAGES = (0.5, 0.8, 1.0)
SECONDARY_COVERAGE = 0.8
TOP_CONTRIB = 8
PRED_FILE = "origin_met500_predictions.parquet"
CONTRIB_FILE = "origin_met500_contributions.parquet"


# ---------------------------------------------------------------- predictions


def predict(meta: pd.DataFrame, rna: pd.DataFrame, dna: pd.DataFrame,
            models: dict[str, ModalityModel], thresholds: dict[str, float]) -> pd.DataFrame:
    """One row per MET500 patient: metadata, probabilities per model, call, answered flag.

    `rna` = log2 values (columns >= every RNA model's inputs), `dna` = model-ready DNA features
    (drivers + tmb_z), both indexed by sample_id and covering only measured samples.
    """
    out = meta[["sample_id", "patient_id", "group", "scope", "label", "oncotree",
                "cancer_type_detailed", "tcga_like_subtype", "biopsy_site", "library",
                "has_rna", "dna_measured"]].reset_index(drop=True)
    lookup = {c: i for i, c in enumerate(CLASSES)}
    out["y"] = out["label"].map(lookup).fillna(-1).astype(int)
    has_r = out["has_rna"].to_numpy(bool) & out["sample_id"].isin(rna.index).to_numpy()
    has_d = out["dna_measured"].to_numpy(bool) & out["sample_id"].isin(dna.index).to_numpy()
    k = len(CLASSES)
    p = {}
    for m, x, has in (("rna", rna, has_r), ("rna_no_liver", rna, has_r), ("dna", dna, has_d)):
        arr = np.full((len(out), k), np.nan)
        if has.any():
            arr[has] = models[m].predict_proba(x.loc[out.loc[has, "sample_id"]])
        p[m] = arr
    p["combined"] = fuse(p["rna"], p["dna"], has_r, has_d)
    p["combined_no_liver"] = fuse(p["rna_no_liver"], p["dna"], has_r, has_d)
    cols = {}
    for m in MODELS:
        avail = ~np.isnan(p[m]).any(axis=1)
        for j, c in enumerate(CLASSES):
            cols[f"p_{m}_{c}"] = p[m][:, j]
        pred = np.where(avail, np.nan_to_num(p[m]).argmax(axis=1), -1)
        cols[f"pred_{m}"] = pd.Series(pred).map(dict(enumerate(CLASSES))).to_numpy()
        cols[f"conf_{m}"] = np.where(avail, np.nan_to_num(p[m]).max(axis=1), np.nan)
        if m in thresholds:
            cols[f"answered_{m}"] = pd.array(
                np.where(avail, cols[f"conf_{m}"] >= thresholds[m], pd.NA), dtype="boolean")
    return pd.concat([out, pd.DataFrame(cols)], axis=1)


def probs(preds: pd.DataFrame, m: str) -> np.ndarray:
    return preds[[f"p_{m}_{c}" for c in CLASSES]].to_numpy(float)


def contributions(preds: pd.DataFrame, rna: pd.DataFrame, dna: pd.DataFrame,
                  models: dict[str, ModalityModel], symbols: pd.Series,
                  top: int = TOP_CONTRIB) -> pd.DataFrame:
    """Top features pushing each sample toward its predicted class (RNA-only and DNA-only)."""
    rows = []
    for m, x in (("rna", rna), ("dna", dna)):
        sel = preds[f"pred_{m}"].notna() & preds["sample_id"].isin(x.index)
        if not sel.any():
            continue
        ids = preds.loc[sel, "sample_id"].to_numpy()
        cls = preds.loc[sel, f"pred_{m}"].map({c: i for i, c in enumerate(CLASSES)}).to_numpy()
        con = models[m].contributions(x.loc[ids], cls)
        vals = x.loc[ids, con.columns]
        for i, sid in enumerate(ids):
            row = con.iloc[i]
            if m == "dna":  # only features present in the sample: mutated genes or TMB
                row = row[(vals.iloc[i] != 0) | (row.index == "tmb_z")]
            best = row.sort_values(ascending=False).head(top)
            for rank, (feat, v) in enumerate(best.items(), 1):
                rows.append({"sample_id": sid, "model": m, "rank": rank, "feature": feat,
                             "symbol": symbols.get(feat, feat) if m == "rna" else feat,
                             "value": float(vals.iloc[i][feat]), "contribution": float(v),
                             "toward": CLASSES[cls[i]]})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- statistics


def _mean(a):
    return float(np.mean(a)) if len(a) else np.nan


def accuracy(preds: pd.DataFrame, m: str, k: int = 1, n_boot: int = 1000):
    """(estimate, lo, hi, n) over in-scope rows where model m has a prediction."""
    d = preds[(preds["y"] >= 0) & preds[f"conf_{m}"].notna()]
    if not len(d):
        return (np.nan, np.nan, np.nan, 0)
    p = probs(d, m)
    top = np.argsort(-p, axis=1)[:, :k]
    correct = (top == d["y"].to_numpy()[:, None]).any(axis=1)
    est, lo, hi = bootstrap_ci(_mean, correct, n_boot=n_boot)
    return (est, lo, hi, len(d))


def answered_rate(preds: pd.DataFrame, m: str, key: str = "answered"):
    d = preds[preds[f"{key}_{m}"].notna()]
    if not len(d):
        return (np.nan, np.nan, np.nan, 0)
    a = d[f"{key}_{m}"].to_numpy(bool)
    return (*bootstrap_ci(_mean, a), len(d))


def answered_accuracy(preds: pd.DataFrame, m: str, key: str = "answered"):
    d = preds[(preds["y"] >= 0) & preds[f"{key}_{m}"].fillna(False).to_numpy(bool)]
    if not len(d):
        return (np.nan, np.nan, np.nan, 0)
    correct = d[f"pred_{m}"].to_numpy() == d["label"].to_numpy()
    return (*bootstrap_ci(_mean, correct), len(d))


def accuracy_at_coverage(y: np.ndarray, proba: np.ndarray, coverage: float) -> float:
    """Accuracy among the ceil(coverage * n) most confident cases."""
    rc = risk_coverage(y, proba)
    return float(1 - rc["risk"][max(0, int(np.ceil(coverage * len(y))) - 1)])


def label_free_thresholds(preds: pd.DataFrame, coverage: float = 0.8) -> dict[str, float]:
    """Secondary A5 threshold per model: answers `coverage` of in-scope MET500 cases, from the
    top-class probabilities alone (no correctness labels)."""
    out = {}
    for m in ("rna", "combined", "dna"):
        conf = preds.loc[(preds["scope"] == "in") & preds[f"conf_{m}"].notna(), f"conf_{m}"]
        out[m] = (threshold_for_coverage(conf.to_numpy()[:, None], coverage) if len(conf)
                  else np.nan)
    return out


def add_answered(preds: pd.DataFrame, thresholds: dict[str, float], key: str) -> pd.DataFrame:
    preds = preds.copy()
    for m, t in thresholds.items():
        conf = preds[f"conf_{m}"]
        preds[f"{key}_{m}"] = pd.array(np.where(conf.notna(), conf >= t, pd.NA), dtype="boolean")
    return preds


def paired_rows(preds: pd.DataFrame) -> pd.DataFrame:
    return preds[(preds["y"] >= 0) & preds["conf_rna"].notna() & preds["conf_dna"].notna()]


def acc_cell(t) -> str:
    est, lo, hi, n = t
    return "-" if n == 0 else f"{fmt_ci((est, lo, hi))}, n={n}"


def confusion(d: pd.DataFrame, m: str, rows: list[str], row_col: str = "label") -> np.ndarray:
    mat = np.zeros((len(rows), len(CLASSES)), int)
    for r, pcls in zip(d[row_col], d[f"pred_{m}"], strict=True):
        if r in rows and pcls in CLASSES:
            mat[rows.index(r), CLASSES.index(pcls)] += 1
    return mat


# ---------------------------------------------------------------- analyses


def analyze(preds: pd.DataFrame, thresholds: dict[str, float], out_dir: Path,
            tcga_ref: dict | None = None) -> tuple[list[str], dict]:
    """Planned analyses A1-A10 in order -> markdown lines; figures written to out_dir."""
    met_thr = label_free_thresholds(preds, SECONDARY_COVERAGE)
    preds = add_answered(preds, met_thr, "answered_met")
    ins = preds[preds["y"] >= 0]
    paired = paired_rows(preds)
    L: list[str] = []

    # A1 headline
    L += ["## A1. Headline: in-scope MET500 accuracy", ""]
    rows = []
    for m in ("rna", "dna", "combined"):
        rows.append({"model": NAMES[m],
                     "TCGA nested CV (reference)": tcga_ref.get(m, "-") if tcga_ref else "-",
                     "MET500 top-1, all with modality": acc_cell(accuracy(ins, m)),
                     "MET500 top-2, all": acc_cell(accuracy(ins, m, k=2)),
                     "MET500 top-1, paired": acc_cell(accuracy(paired, m)),
                     "MET500 top-2, paired": acc_cell(accuracy(paired, m, k=2))})
    L += [markdown_table(pd.DataFrame(rows).set_index("model")), ""]
    headline = {m: accuracy(ins, m) for m in ("rna", "dna", "combined")}
    groups = ["all with modality", "paired", "paired, TCGA-like subtype"]
    tl = paired[paired["tcga_like_subtype"].fillna(False).astype(bool)]
    series = {NAMES[m]: [accuracy(ins, m)[:3], accuracy(paired, m)[:3], accuracy(tl, m)[:3]]
              for m in ("rna", "dna", "combined")}
    ns = {NAMES[m]: [accuracy(ins, m)[3], accuracy(paired, m)[3], accuracy(tl, m)[3]]
          for m in ("rna", "dna", "combined")}
    plots.grouped_bars(groups, series, ns, out_dir / "origin_external_headline.png",
                       "MET500 in-scope top-1 accuracy (frozen models, 95% bootstrap CI)",
                       reference=1 / len(CLASSES), reference_label="chance (1/5)")
    L += ["![headline](origin_external_headline.png)", ""]

    # A2 per class
    L += ["## A2. Per class", ""]
    rows = []
    for c in CLASSES:
        d = ins[ins["label"] == c]
        rows.append({"class": c, "patients": len(d), "with RNA": int(d["conf_rna"].notna().sum()),
                     "with DNA": int(d["conf_dna"].notna().sum()),
                     "RNA-only top-1": acc_cell(accuracy(d, "rna")),
                     "RNA-only top-2": acc_cell(accuracy(d, "rna", 2)),
                     "DNA-only top-1": acc_cell(accuracy(d, "dna")),
                     "combined top-1": acc_cell(accuracy(d, "combined")),
                     "combined top-2": acc_cell(accuracy(d, "combined", 2))})
    L += [markdown_table(pd.DataFrame(rows).set_index("class")), ""]
    bc = {NAMES[m]: [accuracy(ins[ins["label"] == c], m) for c in CLASSES]
          for m in ("rna", "dna", "combined")}
    plots.grouped_bars(list(CLASSES), {k: [t[:3] for t in v] for k, v in bc.items()},
                       {k: [t[3] for t in v] for k, v in bc.items()},
                       out_dir / "origin_external_by_class.png",
                       "MET500 top-1 accuracy by true class (95% bootstrap CI)",
                       reference=1 / len(CLASSES), reference_label="chance (1/5)")
    for m in ("rna", "combined"):
        d = ins[ins[f"conf_{m}"].notna()]
        plots.confusion(confusion(d, m, list(CLASSES)), list(CLASSES), list(CLASSES),
                        out_dir / f"origin_external_confusion_{m}.png",
                        f"MET500 in scope: {NAMES[m]} (n={len(d)})")
    L += ["![by class](origin_external_by_class.png)", "",
          ("![confusion RNA](origin_external_confusion_rna.png) "
          "![confusion combined](origin_external_confusion_combined.png)"), ""]

    # A3 subtypes
    L += ["## A3. TCGA-like subtypes vs all subtypes", ""]
    rows = []
    tlike = ins["tcga_like_subtype"].fillna(False).astype(bool)
    for name, d in (("TCGA-like subtypes (headline)", ins[tlike]), ("all subtypes", ins),
                    ("subtypes TCGA lacks", ins[~tlike])):
        rows.append({"patients": name, "RNA-only top-1": acc_cell(accuracy(d, "rna")),
                     "DNA-only top-1": acc_cell(accuracy(d, "dna")),
                     "combined top-1": acc_cell(accuracy(d, "combined"))})
    for c in ("prostate", "sarcoma", "lung_nsclc"):
        d = ins[(ins["label"] == c) & ~tlike]
        if len(d):
            rows.append({"patients": f"{c}, non-TCGA-like ({', '.join(sorted(d['oncotree'].astype(str).unique()))})",
                         "RNA-only top-1": acc_cell(accuracy(d, "rna")),
                         "DNA-only top-1": acc_cell(accuracy(d, "dna")),
                         "combined top-1": acc_cell(accuracy(d, "combined"))})
    L += [markdown_table(pd.DataFrame(rows).set_index("patients")), ""]

    # A4 library
    L += ["## A4. By RNA library", ""]
    rows = []
    for lib in ("polyA", "capture"):
        d = ins[ins["library"] == lib]
        rows.append({"library": lib, "RNA-only top-1": acc_cell(accuracy(d, "rna")),
                     "combined top-1": acc_cell(accuracy(d, "combined")),
                     "RNA-only answered": acc_cell(answered_rate(d, "rna"))})
    L += [markdown_table(pd.DataFrame(rows).set_index("library")), "",
          "DNA-only is not split by RNA library (the library is an RNA property).", ""]

    # A5 deferral
    L += ["## A5. Deferral on MET500", "",
          "### Primary (threshold-free): risk-coverage and accuracy at fixed coverage", ""]
    rows, curves, marks = [], {}, {}
    for m in ("rna", "combined", "dna"):
        d = ins[ins[f"conf_{m}"].notna()]
        y, p = d["y"].to_numpy(), probs(d, m)
        r = {"model": NAMES[m] + (" (primary)" if m == "rna" else ""), "n": len(d),
             "AURC (95% CI)": fmt_ci(bootstrap_ci(aurc, y, p), pct=False) if len(d) else "-"}
        for c in FIXED_COVERAGES:
            r[f"accuracy at {c:.0%} coverage"] = (
                fmt_ci(bootstrap_ci(lambda yy, pp, c=c: accuracy_at_coverage(yy, pp, c), y, p))
                + f", answered {int(np.ceil(c * len(d)))}" if len(d) else "-")
        rows.append(r)
        rc = risk_coverage(y, p)
        curves[NAMES[m]] = (rc["coverage"], rc["risk"])
        cov, acc_a = answered_rate(d, m), answered_accuracy(d, m)
        if cov[3]:
            marks[NAMES[m]] = (cov[0], 1 - acc_a[0] if acc_a[3] else np.nan)
    L += [markdown_table(pd.DataFrame(rows).set_index("model")), "",
          "![risk-coverage](origin_external_risk_coverage.png)", "",
          "### Pre-registered TCGA threshold (80% coverage on TCGA)", ""]
    plots.risk_coverage(curves, out_dir / "origin_external_risk_coverage.png",
                        "MET500 in scope: error vs. coverage\n(dots = frozen TCGA thresholds)",
                        marks)
    rows = []
    for m in ("rna", "combined", "dna"):
        d = ins[ins[f"conf_{m}"].notna()]
        rows.append({"model": NAMES[m] + (" (primary)" if m == "rna" else ""),
                     "frozen threshold": f"{thresholds[m]:.5f}",
                     "TCGA coverage": "80%",
                     "MET500 coverage achieved": acc_cell(answered_rate(d, m)),
                     "accuracy among answered": acc_cell(answered_accuracy(d, m)),
                     "accuracy if all answered": acc_cell(accuracy(d, m))})
    L += [markdown_table(pd.DataFrame(rows).set_index("model")), "",
          ("Coverage = share of in-scope patients answered (top-class probability >= the frozen "
           "threshold). The thresholds were set on TCGA, where almost every case is confident "
           "and correct."), "",
          "### Secondary (pre-registered, label-free): threshold from MET500 confidences", ""]
    rows = []
    for m in ("rna", "combined", "dna"):
        d = ins[ins[f"conf_{m}"].notna()]
        rows.append({"model": NAMES[m] + (" (primary)" if m == "rna" else ""),
                     "MET500 threshold (80% of in-scope answered)": f"{met_thr[m]:.5f}",
                     "coverage": acc_cell(answered_rate(d, m, "answered_met")),
                     "accuracy among answered": acc_cell(answered_accuracy(d, m, "answered_met"))})
    L += [markdown_table(pd.DataFrame(rows).set_index("model")), "",
          ("This threshold is the top-class probability that answers 80% of the in-scope "
           "MET500 patients. It uses MET500 confidence scores (and the recorded in-scope "
           "diagnosis group to define the set), but never whether a prediction was correct. "
           "It shows what a site could set from its own unlabeled cases; it is not a "
           "TCGA-only threshold."), ""]

    # A6 by organ
    L += ["## A6. By biopsy organ", ""]
    rows, organs = [], []
    for o in ORGANS:
        d = ins[ins["biopsy_site"] == o]
        if len(d) < MIN_ORGAN:
            continue
        organs.append(o)
        counts = d["label"].value_counts()
        rows.append({"organ": o, "patients": len(d),
                     "classes (n)": ", ".join(f"{c} {counts.get(c, 0)}" for c in CLASSES
                                              if counts.get(c, 0)),
                     "RNA-only top-1": acc_cell(accuracy(d, "rna")),
                     "combined top-1": acc_cell(accuracy(d, "combined")),
                     "RNA-only answered": acc_cell(answered_rate(d, "rna"))})
    d = ins[~ins["biopsy_site"].isin(organs)]
    rows.append({"organ": "all other organs", "patients": len(d), "classes (n)": "",
                 "RNA-only top-1": acc_cell(accuracy(d, "rna")),
                 "combined top-1": acc_cell(accuracy(d, "combined")),
                 "RNA-only answered": acc_cell(answered_rate(d, "rna"))})
    L += [markdown_table(pd.DataFrame(rows).set_index("organ")), ""]
    og = [*organs, "other organs"]
    sets = [ins[ins["biopsy_site"] == o] for o in organs] + [d]
    plots.grouped_bars(og, {NAMES[m]: [accuracy(s, m)[:3] for s in sets] for m in ("rna", "combined")},
                       {NAMES[m]: [accuracy(s, m)[3] for s in sets] for m in ("rna", "combined")},
                       out_dir / "origin_external_by_organ.png",
                       "MET500 in scope: top-1 accuracy by biopsy organ (95% bootstrap CI)",
                       reference=1 / len(CLASSES), reference_label="chance (1/5)")
    L += ["![by organ](origin_external_by_organ.png)", ""]

    # A7 flagship liver
    liv = ins[ins["biopsy_site"] == "liver"]
    L += ["## A7. FLAGSHIP: liver biopsies only", "",
          (f"Every in-scope MET500 patient whose metastasis was biopsied from the liver "
          f"(n={len(liv)}). Can the model tell different primaries apart in the same organ?"), ""]
    rows = []
    for c in [*CLASSES, "all"]:
        d = liv if c == "all" else liv[liv["label"] == c]
        rows.append({"true class": c, "patients": len(d),
                     "RNA-only top-1": acc_cell(accuracy(d, "rna")),
                     "RNA-only top-2": acc_cell(accuracy(d, "rna", 2)),
                     "combined top-1": acc_cell(accuracy(d, "combined")),
                     "RNA-only answered": acc_cell(answered_rate(d, "rna")),
                     "RNA-only accuracy among answered": acc_cell(answered_accuracy(d, "rna"))})
    L += [markdown_table(pd.DataFrame(rows).set_index("true class")), ""]
    lc = {NAMES[m]: [accuracy(liv[liv["label"] == c], m) for c in CLASSES]
          for m in ("rna", "combined")}
    plots.grouped_bars([f"{c}" for c in CLASSES], {k: [t[:3] for t in v] for k, v in lc.items()},
                       {k: [t[3] for t in v] for k, v in lc.items()},
                       out_dir / "origin_external_liver.png",
                       f"Liver biopsies only (n={len(liv)}): top-1 accuracy by true primary "
                       "(95% bootstrap CI)", reference=1 / len(CLASSES),
                       reference_label="chance (1/5)")
    plots.confusion(confusion(liv[liv["conf_rna"].notna()], "rna", list(CLASSES)), list(CLASSES),
                    list(CLASSES), out_dir / "origin_external_confusion_liver_rna.png",
                    f"Liver biopsies: RNA-only (n={int(liv['conf_rna'].notna().sum())})")
    L += ["![liver](origin_external_liver.png)", "",
          "![liver confusion](origin_external_confusion_liver_rna.png)", ""]

    # A8 out of scope
    L += ["## A8. Out-of-scope cancers: how often are they answered with confidence?", ""]
    oos_groups = [("in scope (reference)", preds["scope"] == "in")]
    oos_groups += [(g, preds["group"] == g) for g in ("cholangio", "bladder", "melanoma")]
    oos_groups += [("other (pooled)", preds["scope"] == "other")]
    series_keys = [(m, key, f"{NAMES[m]}, {lab}") for m in ("rna", "combined")
                   for key, lab in (("answered", "TCGA threshold"),
                                    ("answered_met", "MET500 label-free threshold"))]
    rows = []
    ans_series = {s_: [] for _, _, s_ in series_keys}
    ans_n = {s_: [] for _, _, s_ in series_keys}
    for name, sel in oos_groups:
        d = preds[sel]
        r = {"group": name, "patients": len(d)}
        for m, key, s_ in series_keys:
            t = answered_rate(d, m, key)
            r[f"{s_}: answered"] = acc_cell(t)
            ans_series[s_].append(t[:3])
            ans_n[s_].append(t[3])
        if name != "in scope (reference)":
            calls = d["pred_rna"].value_counts()
            r["RNA-only top class (all)"] = ", ".join(f"{c} {n}" for c, n in calls.items())
            a = d[d["answered_met_rna"].fillna(False).to_numpy(bool)]["pred_rna"].value_counts()
            r["RNA-only top class (answered, MET500 threshold)"] = (
                ", ".join(f"{c} {n}" for c, n in a.items()) or "-")
        rows.append(r)
    L += [markdown_table(pd.DataFrame(rows).set_index("group")), "",
          ("*Answered* = top-class probability at or above the threshold, so the model "
           "confidently assigns one of the five trained classes. For out-of-scope cancers every "
           "answer is wrong by construction; lower is better. Both thresholds are shown: the "
           "TCGA-frozen one and the A5 label-free MET500 one."), ""]
    plots.grouped_bars([n for n, _ in oos_groups], ans_series, ans_n,
                       out_dir / "origin_external_out_of_scope.png",
                       "Share answered (out of scope: lower is better; in scope: reference)",
                       ylabel="share answered")
    oos = preds[preds["scope"] != "in"].assign(
        row=lambda x: x["group"].where(x["scope"] == "out", "other"))
    rows_oos = ["cholangio", "bladder", "melanoma", "other"]
    plots.confusion(confusion(oos[oos["conf_rna"].notna()], "rna", rows_oos, row_col="row"),
                    rows_oos, list(CLASSES), out_dir / "origin_external_out_of_scope_calls.png",
                    "Out of scope: RNA-only top class")
    L += ["![out of scope](origin_external_out_of_scope.png)", "",
          "![out-of-scope calls](origin_external_out_of_scope_calls.png)", ""]

    # A9 liver-gene ablation
    L += ["## A9. Liver-gene ablation (pre-specified)", "",
          ("RNA-only model refit on all TCGA without the 229 liver genes (same recipe); combined = "
          "its late fusion with the DNA model. Threshold-free: top-1 accuracy and mean top-class "
          "probability."), ""]
    rows = []
    non_liver = ins[ins["biopsy_site"] != "liver"]
    abl_bars, abl_n = {}, {}
    for full, abl in (("rna", "rna_no_liver"), ("combined", "combined_no_liver")):
        for name, d in (("liver biopsies", liv), ("non-liver biopsies (control)", non_liver)):
            d = d[d[f"conf_{full}"].notna() & d[f"conf_{abl}"].notna()]
            a, b = accuracy(d, full), accuracy(d, abl)
            if len(d):
                diff = paired_difference(d["y"].to_numpy(), probs(d, abl), probs(d, full))
                diff_s = f"{diff[0]:+.1%} ({diff[1]:+.1%} to {diff[2]:+.1%})"
            else:
                diff_s = "-"
            rows.append({"model": NAMES[full], "patients": f"{name}",
                         "with liver genes": acc_cell(a), "without liver genes": acc_cell(b),
                         "difference (without - with), paired": diff_s,
                         "mean top-class prob. with / without":
                         f"{d[f'conf_{full}'].mean():.3f} / {d[f'conf_{abl}'].mean():.3f}"
                         if len(d) else "-"})
            if full == "rna":
                abl_bars.setdefault("with liver genes", []).append(a[:3])
                abl_bars.setdefault("without liver genes", []).append(b[:3])
                abl_n.setdefault("with liver genes", []).append(a[3])
                abl_n.setdefault("without liver genes", []).append(b[3])
    L += [markdown_table(pd.DataFrame(rows).set_index("model")), ""]
    per_class = []
    for c in CLASSES:
        d = liv[liv["label"] == c]
        per_class.append({"liver biopsies, true class": c, "patients": len(d),
                          "RNA-only with": acc_cell(accuracy(d, "rna")),
                          "RNA-only without": acc_cell(accuracy(d, "rna_no_liver"))})
    L += [markdown_table(pd.DataFrame(per_class).set_index("liver biopsies, true class")), ""]
    plots.grouped_bars(["liver biopsies", "non-liver (control)"], abl_bars, abl_n,
                       out_dir / "origin_external_ablation.png",
                       "Liver-gene ablation, RNA-only: top-1 accuracy (95% bootstrap CI)",
                       reference=1 / len(CLASSES), reference_label="chance (1/5)")
    L += ["![ablation](origin_external_ablation.png)", ""]

    # A10 paired difference
    d = paired
    diff = paired_difference(d["y"].to_numpy(), probs(d, "combined"), probs(d, "rna"))
    L += ["## A10. Paired difference, combined − RNA-only (MET500)", "",
          (f"On the {len(d)} in-scope patients with RNA and DNA: "
          f"**{diff[0]:+.1%} (95% CI {diff[1]:+.1%} to {diff[2]:+.1%})**."), ""]
    facts = {"met_thresholds": met_thr, "headline": headline, "liver": {m: accuracy(liv, m) for m in ("rna", "combined")},
             "diff": diff, "n_liver": len(liv)}
    return L, facts


def tcga_reference() -> dict:
    """TCGA nested-CV top-1 for the A1 table (from `te origin train` output)."""
    path = paths.processed_dir() / "origin_tcga_oof.parquet"
    if not path.exists():
        return {}
    oof = pd.read_parquet(path)
    out = {}
    for m, sel in (("rna", oof["has_rna"]), ("dna", oof["dna_measured"]),
                   ("combined", oof["has_rna"] & oof["dna_measured"])):
        d = oof[sel]
        p = d[[f"nested_{m}_{c}" for c in CLASSES]].to_numpy()
        correct = p.argmax(axis=1) == d["y"].to_numpy()
        est, lo, hi = bootstrap_ci(_mean, correct)
        out[m] = f"{fmt_ci((est, lo, hi))}, n={len(d)}"
    return out


# ---------------------------------------------------------------- run


def run(frozen_path: Path = FROZEN_PATH, repo: Path = paths.REPO_ROOT,
        out_dir: Path = paths.REPORTS_DIR) -> None:
    try:
        freeze_commit = require_frozen(frozen_path, repo)
    except NotFrozenError as err:
        raise SystemExit(f"te origin external: REFUSED, the experiment is not frozen: {err}") \
            from err
    cfg = load_frozen(frozen_path)
    print(f"  freeze commit {freeze_commit}; code_commit {cfg['code_commit']}")
    mdir = repo / cfg["model"]["models_dir"]
    models = {m: load_model(mdir / cfg["model"][m]["file"]) for m in ("rna", "dna", "rna_no_liver")}
    if sha256_list(models["rna"].features) != cfg["rna"]["input_genes_sha256"]:
        raise SystemExit("RNA model inputs differ from frozen.yaml")
    if sha256_list(models["dna"].features) != cfg["dna"]["features_sha256"]:
        raise SystemExit("DNA model inputs differ from frozen.yaml")
    thresholds = {k: float(v) for k, v in cfg["deferral"]["thresholds"].items()}

    meta, rna_all, dna_raw = load_tables()
    met = meta[meta["cohort"] == "met500"].sort_values("sample_id")
    rna = rna_all.loc[rna_all.index.isin(met["sample_id"])]
    del rna_all
    drivers = read_driver_genes(repo / cfg["dna"]["driver_list"])
    dna_m = dna_raw.loc[dna_raw.index.isin(met["sample_id"])]
    dna = dna_features(dna_m, meta, drivers)  # z-scored over MET500 only (its own cohort)
    preds = predict(met, rna, dna, models, thresholds)
    met_thr = label_free_thresholds(preds, SECONDARY_COVERAGE)
    preds = add_answered(preds, met_thr, "answered_met")
    for m, t in met_thr.items():
        preds[f"threshold_met_{m}"] = t
    for m, t in thresholds.items():
        preds[f"threshold_tcga_{m}"] = t

    from tumor_evidence.origin import sources
    from tumor_evidence.origin.audit import PROBEMAP, TOIL, _raw

    try:
        symbols = sources.read_probemap(_raw(TOIL, PROBEMAP))
    except (FileNotFoundError, SystemExit):  # probe map not downloaded: show Ensembl IDs
        symbols = pd.Series(dtype=str)
    contrib = contributions(preds, rna, dna, models, symbols)
    preds["rna_top_genes"] = preds["sample_id"].map(
        contrib[contrib["model"] == "rna"].groupby("sample_id")["symbol"]
        .apply(lambda s: ", ".join(map(str, s))))
    processed = paths.processed_dir()
    preds.assign(freeze_commit=freeze_commit).to_parquet(processed / PRED_FILE, index=False)
    contrib.to_parquet(processed / CONTRIB_FILE, index=False)

    out_dir.mkdir(parents=True, exist_ok=True)
    body, facts = analyze(preds, thresholds, out_dir, tcga_reference())
    text = report_text(preds, cfg, freeze_commit, body, facts)
    (out_dir / "origin_external.md").write_text(text)
    print(text)


def report_text(preds: pd.DataFrame, cfg: dict, freeze_commit: str, body: list[str],
                facts: dict) -> str:
    ins = preds[preds["y"] >= 0]
    h = facts["headline"]
    lv = facts["liver"]
    head = [
        "# Tissue of origin: MET500 external test (days 9–10)",
        "",
        (f"**Freeze commit:** `{freeze_commit}` · **code_commit:** `{cfg['code_commit']}` · "
        f"frozen at {cfg.get('frozen_at', '?')}"),
        "",
        (f"Generated {datetime.now(UTC):%Y-%m-%d %H:%M} UTC by `te origin external`, which "
        "refuses to run unless the freeze guard passes (config committed and pushed, no "
        "prediction code, config or model changed after the freeze commit, every model file "
        "matching its sha256). Models, features and thresholds are exactly those in "
        "`configs/frozen.yaml`; nothing was tuned on MET500. Analyses A1–A10 are the planned "
        "ones, in the frozen order; anything else is marked EXPLORATORY."),
        "",
        "## Summary",
        "",
        (f"- MET500 patients: {len(preds)} ({len(ins)} in scope, "
        f"{int((preds['scope'] == 'out').sum())} out of scope, "
        f"{int((preds['scope'] == 'other').sum())} other). In scope with RNA "
        f"{int(ins['conf_rna'].notna().sum())}, with DNA {int(ins['conf_dna'].notna().sum())}, "
        f"paired {len(paired_rows(preds))}."),
        (f"- Top-1, in scope: RNA-only {acc_cell(h['rna'])}; DNA-only {acc_cell(h['dna'])}; "
        f"combined {acc_cell(h['combined'])}."),
        (f"- Liver biopsies (flagship, n={facts['n_liver']}): RNA-only {acc_cell(lv['rna'])}; "
        f"combined {acc_cell(lv['combined'])}."),
        (f"- Combined − RNA-only (paired): {facts['diff'][0]:+.1%} "
        f"({facts['diff'][1]:+.1%} to {facts['diff'][2]:+.1%})."),
        "- 95% CIs: 1,000 bootstrap resamples of patients (one biopsy per patient).",
        "",
    ]
    tail = [
        "## Limitations",
        "",
        ("- These are metastases of **known** origin, five common types only. This is not a "
        "cancer-of-unknown-primary validation; CUP tumors are harder by definition."),
        ("- MET500 is one center's sequencing (Michigan) with polyA and capture libraries; the "
        "TCGA training data are primaries from many centers. Small classes (lung 26, "
        "esophagogastric 20 with RNA) give wide CIs."),
        ("- Out-of-scope detection uses only the top-class probability; no distance-based "
        "detector was built."),
        "",
    ]
    return "\n".join(head + body + tail)
