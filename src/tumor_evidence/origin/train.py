"""`te origin train` (day 7): TCGA-only cross-validation of RNA-only, DNA-only and combined.

No MET500 row is used for training, selection or scoring. (The label-free floor-gene rule
reads MET500 expression values to find pipeline-artifact genes; no MET500 label is read.)

Design
* Classes: the 5 in-scope groups, integer labels (`modeling.CLASSES`).
* Folds: 5 patient-level stratified folds over ALL TCGA samples (`evaluate.patient_folds`,
  seed 0); every modality uses the same folds, trained on the fold's samples that have it.
* Hyperparameters: nested CV. For each outer fold, a 3-fold inner CV on the outer-training
  samples picks the grid point with the lowest log loss; the outer-test predictions of that
  grid point form the nested out-of-fold (OOF) predictions, which are the reported numbers.
* Final recipe (frozen on day 8): the grid point with the lowest mean log loss over the 5
  outer folds; its plain 5-fold OOF probabilities set the deferral thresholds (80% coverage).
* Combined = late fusion of the calibrated RNA and DNA probabilities (`modeling.fuse`).
  Early fusion is not run (late fusion was the planned design; an early-fusion model would
  need its own gene-selection rule across mixed feature types).

Writes reports/origin_tcga.md, reports/origin_tcga_*.png, reports/origin_tcga_selection.json
(chosen recipe + thresholds, read by `te origin fit-final`) and
data/processed/origin_tcga_oof.parquet.
"""

from __future__ import annotations

import json
import os
import time
from datetime import UTC, datetime
from itertools import product

import numpy as np
import pandas as pd

from tumor_evidence import paths
from tumor_evidence.her2.audit import markdown_table
from tumor_evidence.origin import plots
from tumor_evidence.origin.evaluate import (
    OriginModel,
    answered_metrics,
    bootstrap_ci,
    fmt_ci,
    paired_difference,
    patient_folds,
    rank_within_sample,
    reliability_bins,
    risk_coverage,
    summary,
    threshold_for_coverage,
)
from tumor_evidence.origin.features import read_driver_genes
from tumor_evidence.origin.modeling import (
    CLASSES,
    LIVER_GENES_FILE,
    dna_features,
    floor_filtered_genes,
    fuse,
    label_index,
    load_tables,
    read_gene_list,
    sha256_list,
)

SEED = 0
N_SPLITS = 5
INNER_SPLITS = 3
TARGET_COVERAGE = 0.80
GRID = {
    "rna": [{"C": c, "n_genes": g} for c, g in product((0.01, 0.1, 1.0), (1000, 2000, 5000))],
    "dna": [{"C": c, "n_genes": None} for c in (0.01, 0.1, 1.0)],
}
MODEL_NAMES = {"rna": "RNA-only", "dna": "DNA-only", "combined": "combined (late fusion)"}
SELECTION_FILE = paths.REPORTS_DIR / "origin_tcga_selection.json"


def log_loss(y: np.ndarray, proba: np.ndarray) -> float:
    return float(-np.mean(np.log(np.clip(proba[np.arange(len(y)), y], 1e-12, 1))))


def _fit_predict(x, y, train, test, cfg, seed=SEED):
    # Inputs are pre-ranked (RNA) or already final (DNA): rank=False is identical to
    # OriginModel(rank=True) on raw values because ranks are per sample (nothing is fitted).
    m = OriginModel(n_genes=cfg["n_genes"], rank=False, C=cfg["C"], seed=seed)
    return m.fit(x[train], y[train]).predict_proba(x[test])


def nested_cv(x: np.ndarray, y: np.ndarray, rows: np.ndarray, folds, grid, n_jobs: int):
    """x/y: this modality's samples; rows: their positions among all TCGA samples.

    Returns (nested OOF proba, per-config plain OOF proba list, per-fold chosen config idx,
    per-config mean outer log loss)."""
    from joblib import Parallel, delayed

    pos = {r: i for i, r in enumerate(rows)}
    outer = []
    for tr_all, te_all in folds:
        tr = np.array([pos[r] for r in tr_all if r in pos])
        te = np.array([pos[r] for r in te_all if r in pos])
        outer.append((tr, te))
    inner = []
    for tr, _ in outer:
        sub = patient_folds(y[tr], tr, n_splits=INNER_SPLITS, seed=SEED + 1)
        inner.append([(tr[a], tr[b]) for a, b in sub])

    tasks = [("outer", o, c, None) for o in range(len(outer)) for c in range(len(grid))]
    tasks += [("inner", o, c, i) for o in range(len(outer)) for c in range(len(grid))
              for i in range(INNER_SPLITS)]

    def split(kind, o, i):
        return outer[o] if kind == "outer" else inner[o][i]

    results = Parallel(n_jobs=n_jobs, verbose=0)(
        delayed(_fit_predict)(x, y, *split(k, o, i), grid[c]) for k, o, c, i in tasks
    )
    per_config = [np.full((len(y), len(CLASSES)), np.nan) for _ in grid]
    inner_loss = np.zeros((len(outer), len(grid)))
    for (kind, o, c, i), p in zip(tasks, results, strict=True):
        tr, te = split(kind, o, i)
        if kind == "outer":
            per_config[c][te] = p
        else:
            inner_loss[o, c] += log_loss(y[te], p) / INNER_SPLITS
    chosen = inner_loss.argmin(axis=1)
    nested = np.full((len(y), len(CLASSES)), np.nan)
    for o, (_, te) in enumerate(outer):
        nested[te] = per_config[chosen[o]][te]
    outer_loss = np.array([np.mean([log_loss(y[te], per_config[c][te]) for _, te in outer])
                           for c in range(len(grid))])
    return nested, per_config, chosen, outer_loss, inner_loss


def by_class(y: np.ndarray, proba: np.ndarray) -> list[dict]:
    rows = []
    top2 = np.argsort(-proba, axis=1)[:, :2]
    for k, name in enumerate(CLASSES):
        s = y == k
        c1 = proba[s].argmax(axis=1) == k
        c2 = (top2[s] == k).any(axis=1)
        rows.append({"class": name, "n": int(s.sum()),
                     "top1": bootstrap_ci(lambda a: float(a.mean()), c1) if s.any() else (np.nan,) * 3,
                     "top2": bootstrap_ci(lambda a: float(a.mean()), c2) if s.any() else (np.nan,) * 3})
    return rows


def confusion_matrix(y: np.ndarray, proba: np.ndarray) -> np.ndarray:
    m = np.zeros((len(CLASSES), len(CLASSES)), int)
    for t, p in zip(y, proba.argmax(axis=1), strict=True):
        m[t, p] += 1
    return m


def run(n_jobs: int | None = None) -> None:
    started = time.monotonic()
    n_jobs = n_jobs or max(1, (os.cpu_count() or 2))
    out_dir = paths.REPORTS_DIR
    meta, rna_all, dna_raw = load_tables()
    genes = floor_filtered_genes(rna_all, meta)
    liver = read_gene_list(LIVER_GENES_FILE)
    drivers = read_driver_genes()
    dna_all = dna_features(dna_raw, meta, drivers)

    tcga = meta[meta["cohort"] == "tcga"].sort_values("sample_id")
    ids = tcga["sample_id"].to_numpy()
    y_all = label_index(tcga["label"])
    folds = patient_folds(y_all, tcga["patient_id"].to_numpy(), n_splits=N_SPLITS, seed=SEED)
    has_rna = tcga["has_rna"].to_numpy(bool)
    has_dna = tcga["dna_measured"].to_numpy(bool)
    print(f"  TCGA: {len(ids)} samples, RNA {has_rna.sum()}, DNA {has_dna.sum()}, "
          f"both {(has_rna & has_dna).sum()}; RNA genes after floor rule {len(genes)}")

    rows = {"rna": np.flatnonzero(has_rna), "dna": np.flatnonzero(has_dna)}
    t0 = time.monotonic()
    x_rna = rank_within_sample(rna_all.loc[ids[has_rna], genes].to_numpy(float))
    x_dna = dna_all.loc[ids[has_dna]].to_numpy(float)
    del rna_all
    print(f"  ranked RNA {x_rna.shape} in {time.monotonic() - t0:.1f} s")

    res = {}
    for m, x in (("rna", x_rna), ("dna", x_dna)):
        t0 = time.monotonic()
        nested, per_cfg, chosen, outer_loss, _inner_loss = nested_cv(
            x, y_all[rows[m]], rows[m], folds, GRID[m], n_jobs)
        best = int(outer_loss.argmin())
        res[m] = {"nested": nested, "per_cfg": per_cfg, "chosen": chosen,
                  "outer_loss": outer_loss, "best": best, "seconds": time.monotonic() - t0}
        print(f"  {m}: nested CV {res[m]['seconds']:.0f} s; chosen per fold "
              f"{[GRID[m][c] for c in chosen]}; final {GRID[m][best]}")

    # liver-gene ablation on TCGA (planned sanity check; final RNA recipe without liver genes)
    t0 = time.monotonic()
    keep = np.array([g not in set(liver) for g in genes])
    x_abl = rank_within_sample(
        load_tables(columns=[g for g, k in zip(genes, keep, strict=True) if k])[1]
        .loc[ids[has_rna]].to_numpy(float))
    cfg = GRID["rna"][res["rna"]["best"]]
    abl = np.full((len(rows["rna"]), len(CLASSES)), np.nan)
    pos = {r: i for i, r in enumerate(rows["rna"])}
    from joblib import Parallel, delayed

    splits = [(np.array([pos[r] for r in tr if r in pos]), np.array([pos[r] for r in te if r in pos]))
              for tr, te in folds]
    for (tr, te), p in zip(splits, Parallel(n_jobs=n_jobs)(
            delayed(_fit_predict)(x_abl, y_all[rows["rna"]], tr, te, cfg) for tr, te in splits),
            strict=True):
        abl[te] = p
    abl_seconds = time.monotonic() - t0
    del x_abl, x_rna

    # full-length probability arrays over all TCGA samples
    def full(m, arr):
        out = np.full((len(ids), len(CLASSES)), np.nan)
        out[rows[m]] = arr
        return out

    nested = {m: full(m, res[m]["nested"]) for m in ("rna", "dna")}
    final = {m: full(m, res[m]["per_cfg"][res[m]["best"]]) for m in ("rna", "dna")}
    nested["combined"] = fuse(nested["rna"], nested["dna"], has_rna, has_dna)
    final["combined"] = fuse(final["rna"], final["dna"], has_rna, has_dna)
    p_abl = full("rna", abl)
    paired = has_rna & has_dna

    # ---- metrics
    def subset(name):
        return {"all RNA": has_rna, "all DNA": has_dna, "paired": paired,
                "all": has_rna | has_dna}[name]

    evals = [("rna", "all RNA"), ("rna", "paired"), ("dna", "all DNA"), ("dna", "paired"),
             ("combined", "paired"), ("combined", "all")]
    summaries = {(m, s): summary(y_all[subset(s)], nested[m][subset(s)]) for m, s in evals}
    thresholds = {}
    answered = {}
    for m, s in (("rna", "all RNA"), ("dna", "all DNA"), ("combined", "paired")):
        sel = subset(s)
        thresholds[m] = threshold_for_coverage(final[m][sel], TARGET_COVERAGE)
        answered[m] = {
            "final_oof": answered_metrics(y_all[sel], final[m][sel], thresholds[m]),
            "nested_oof": answered_metrics(y_all[sel], nested[m][sel], thresholds[m]),
        }
    diffs = {
        "combined - RNA-only": paired_difference(y_all[paired], nested["combined"][paired],
                                                 nested["rna"][paired]),
        "DNA-only - RNA-only": paired_difference(y_all[paired], nested["dna"][paired],
                                                 nested["rna"][paired]),
        "combined - DNA-only": paired_difference(y_all[paired], nested["combined"][paired],
                                                 nested["dna"][paired]),
    }
    abl_diff = paired_difference(y_all[has_rna], p_abl[has_rna], final["rna"][has_rna])
    abl_sum = summary(y_all[has_rna], p_abl[has_rna])
    rna_final_sum = summary(y_all[has_rna], final["rna"][has_rna])
    primary = "combined" if summaries[("combined", "paired")]["top1"][0] >= \
        summaries[("rna", "paired")]["top1"][0] else "rna"

    # ---- figures
    rel = {MODEL_NAMES[m]: reliability_bins(y_all[subset(s)], nested[m][subset(s)])
           for m, s in (("rna", "all RNA"), ("dna", "all DNA"), ("combined", "paired"))}
    pd.concat([pd.DataFrame({"model": k, "bin": range(len(v[0])), "mean_confidence": v[0],
                             "accuracy": v[1], "n": v[2]}) for k, v in rel.items()]).to_csv(
        out_dir / "origin_tcga_reliability.csv", index=False, float_format="%.4f")
    plots.reliability(
        rel,
        out_dir / "origin_tcga_reliability.png",
        "TCGA nested-CV reliability (top-class probability)")
    curves, marks = {}, {}
    for m, s in (("rna", "paired"), ("dna", "paired"), ("combined", "paired")):
        rc = risk_coverage(y_all[paired], nested[m][paired])
        curves[MODEL_NAMES[m]] = (rc["coverage"], rc["risk"])
        a = answered_metrics(y_all[paired], nested[m][paired], thresholds[m])
        marks[MODEL_NAMES[m]] = (a["coverage"], 1 - a["accuracy_answered"])
    plots.risk_coverage(curves, out_dir / "origin_tcga_risk_coverage.png",
                        "TCGA nested CV, paired patients: error vs. coverage\n"
                        "(dots = 80%-coverage threshold applied to nested OOF)", marks)
    bc = {m: by_class(y_all[paired], nested[m][paired]) for m in ("rna", "dna", "combined")}
    plots.grouped_bars(
        list(CLASSES),
        {MODEL_NAMES[m]: [r["top1"] for r in bc[m]] for m in bc},
        {MODEL_NAMES[m]: [r["n"] for r in bc[m]] for m in bc},
        out_dir / "origin_tcga_by_class.png",
        "TCGA nested CV, paired patients: top-1 accuracy by class (95% bootstrap CI)")
    for m in ("rna", "combined"):
        sel = has_rna if m == "rna" else paired
        plots.confusion(confusion_matrix(y_all[sel], nested[m][sel]), list(CLASSES), list(CLASSES),
                        out_dir / f"origin_tcga_confusion_{m}.png",
                        f"TCGA nested CV: {MODEL_NAMES[m]} ({'all RNA' if m == 'rna' else 'paired'})")

    # ---- persist
    oof = pd.DataFrame({"sample_id": ids, "patient_id": tcga["patient_id"].to_numpy(),
                        "label": tcga["label"].to_numpy(), "y": y_all,
                        "has_rna": has_rna, "dna_measured": has_dna})
    for m in ("rna", "dna", "combined"):
        for k, c in enumerate(CLASSES):
            oof[f"nested_{m}_{c}"] = nested[m][:, k]
            oof[f"final_{m}_{c}"] = final[m][:, k]
    oof.to_parquet(paths.processed_dir() / "origin_tcga_oof.parquet", index=False)

    selection = {
        "written_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "classes": list(CLASSES),
        "rna": {**GRID["rna"][res["rna"]["best"]], "rank": True, "seed": SEED},
        "dna": {**GRID["dna"][res["dna"]["best"]], "rank": False, "seed": SEED},
        "rna_genes": {"n": len(genes), "sha256": sha256_list(genes)},
        "liver_genes": {"n": len(liver), "in_rna_input": int((~keep).sum())},
        "target_coverage": TARGET_COVERAGE,
        "thresholds": thresholds,
        "threshold_basis": {"rna": "final-recipe 5-fold OOF, all TCGA RNA samples",
                            "dna": "final-recipe 5-fold OOF, all TCGA DNA samples",
                            "combined": "late fusion of the two final-recipe OOFs, paired samples"},
        "primary_model": primary,
        "grid_outer_logloss": {m: [dict(**GRID[m][c], logloss=float(res[m]["outer_loss"][c]))
                                   for c in range(len(GRID[m]))] for m in ("rna", "dna")},
    }
    SELECTION_FILE.write_text(json.dumps(selection, indent=2) + "\n")

    facts = {"tcga": tcga, "has_rna": has_rna, "has_dna": has_dna, "paired": paired, "genes": genes,
                 "liver": liver, "keep": keep, "res": res, "summaries": summaries, "thresholds": thresholds,
                 "answered": answered, "diffs": diffs, "bc": bc, "abl_diff": abl_diff, "abl_sum": abl_sum,
                 "rna_final_sum": rna_final_sum, "primary": primary, "abl_seconds": abl_seconds,
                 "total": time.monotonic() - started, "n_jobs": n_jobs, "y": y_all}
    text = report(facts)
    (out_dir / "origin_tcga.md").write_text(text)
    print(text)


def _cfg(c: dict) -> str:
    return f"C={c['C']}" + (f", {c['n_genes']} genes" if c.get("n_genes") else "")


def report(f: dict) -> str:
    tcga, res, S = f["tcga"], f["res"], f["summaries"]
    has_rna, has_dna, paired = f["has_rna"], f["has_dna"], f["paired"]
    lines = [
        "# Tissue of origin: TCGA cross-validation (day 7)",
        "",
        (f"Generated {datetime.now(UTC):%Y-%m-%d %H:%M} UTC by `te origin train`. **TCGA only:** no "
        "MET500 sample was used to train, select or score anything here. (The label-free "
        "floor-gene rule reads MET500 expression values, never MET500 labels.)"),
        "",
        "## Setup",
        "",
        (f"- Samples: {len(tcga)} TCGA in-scope primaries, one per patient; RNA {has_rna.sum()}, "
        f"DNA {has_dna.sum()}, **paired (RNA + DNA) {paired.sum()}**."),
        "- Classes: " + ", ".join(f"{c} ({int((f['y'] == k).sum())})" for k, c in enumerate(CLASSES))
        + ".",
        (f"- RNA input: {len(f['genes'])} shared genes after the floor rule (drop genes at the "
        "log2(0.001) floor in > 95% of TCGA or of MET500 samples); per-sample ranks; top-variance "
        "genes, scaling, logistic regression and temperature scaling fit inside each training fold."),
        ("- DNA input: 299 pinned driver genes (0/1) + TMB (log10, z-scored within cohort). "
        "Unmeasured DNA is missing, never 0: DNA-only is trained and scored on DNA-measured "
        "samples only."),
        ("- Combined: late fusion (geometric mean of the calibrated RNA and DNA probabilities). "
        "Early fusion not run (see the module docstring)."),
        (f"- Splits: {N_SPLITS} patient-level stratified folds (seed {SEED}), same folds for every "
        f"model. Hyperparameters by nested CV ({INNER_SPLITS}-fold inner, lowest log loss). "
        "All numbers below are nested out-of-fold unless marked otherwise. 95% CIs: 1,000 "
        "bootstrap resamples of patients."),
        "",
        "## Hyperparameters",
        "",
    ]
    for m in ("rna", "dna"):
        grid = GRID[m]
        t = pd.DataFrame([{"grid point": _cfg(g), "mean outer log loss": f"{res[m]['outer_loss'][c]:.3f}",
                           "chosen by inner CV in folds": ", ".join(
                               str(o + 1) for o in range(N_SPLITS) if res[m]["chosen"][o] == c)
                           or "-", "final recipe": "**yes**" if c == res[m]["best"] else ""}
                          for c, g in enumerate(grid)])
        lines += [f"**{MODEL_NAMES[m]}** (nested CV {res[m]['seconds']:.0f} s on {f['n_jobs']} CPU workers)",
                  "", markdown_table(t.set_index("grid point")), ""]
    lines += [
        "The final recipe (frozen on day 8) is the grid point with the lowest mean outer log loss.",
        "",
        "## Headline: nested out-of-fold accuracy",
        "",
    ]
    t = pd.DataFrame([{
        "model": MODEL_NAMES[m], "patients": s, "n": S[(m, s)]["n"],
        "top-1 (95% CI)": fmt_ci(S[(m, s)]["top1"]), "top-2": fmt_ci(S[(m, s)]["top2"]),
        "macro-F1": f"{S[(m, s)]['macro_f1']:.3f}", "ECE": fmt_ci(S[(m, s)]["ece"], pct=False),
        "AURC": f"{S[(m, s)]['aurc']:.3f}"} for m, s in S])
    lines += [markdown_table(t.set_index("model")), "",
              ("*combined, all* = late fusion where both modalities exist, otherwise the one that "
              "exists."), "", "### Paired difference (same patients, top-1)", ""]
    t = pd.DataFrame([{"comparison": k, "n": int(paired.sum()),
                       "difference (95% CI)": f"{v[0]:+.1%} ({v[1]:+.1%} to {v[2]:+.1%})"}
                      for k, v in f["diffs"].items()])
    lines += [markdown_table(t.set_index("comparison")), ""]
    d = f["diffs"]["combined - RNA-only"]
    verdict = ("adds accuracy over RNA-only" if d[1] > 0 else
               "is worse than RNA-only" if d[2] < 0 else "is not distinguishable from RNA-only")
    lines += [(f"**Reading:** on the {paired.sum()} paired patients the combined model {verdict} "
              f"({d[0]:+.1%}, 95% CI {d[1]:+.1%} to {d[2]:+.1%})."), "",
              "## By class (paired patients)", ""]
    rows = []
    for k, c in enumerate(CLASSES):
        r = {"class": c, "n": f["bc"]["rna"][k]["n"]}
        for m in ("rna", "dna", "combined"):
            r[f"{MODEL_NAMES[m]} top-1"] = fmt_ci(f["bc"][m][k]["top1"])
            r[f"{MODEL_NAMES[m]} top-2"] = f"{f['bc'][m][k]['top2'][0]:.1%}"
        rows.append(r)
    lines += [markdown_table(pd.DataFrame(rows).set_index("class")), "",
              "![by class](origin_tcga_by_class.png)", "",
              ("Confusion matrices: ![RNA](origin_tcga_confusion_rna.png) "
              "![combined](origin_tcga_confusion_combined.png)"), "",
              "## Calibration", "",
              "![reliability](origin_tcga_reliability.png)", "",
              "## Deferral threshold (to be frozen)", ""]
    rows = []
    for m in ("rna", "dna", "combined"):
        a = f["answered"][m]
        rows.append({"model": MODEL_NAMES[m], "threshold (max prob.)": f"{f['thresholds'][m]:.4f}",
                     "set on": {"rna": "all RNA", "dna": "all DNA", "combined": "paired"}[m],
                     "coverage, final-recipe OOF": f"{a['final_oof']['coverage']:.1%} "
                     f"(n={a['final_oof']['n']})",
                     "error among answered, final-recipe OOF":
                     f"{1 - a['final_oof']['accuracy_answered']:.1%} (answered {a['final_oof']['n_answered']})",
                     "coverage, nested OOF": f"{a['nested_oof']['coverage']:.1%}",
                     "error among answered, nested OOF":
                     f"{1 - a['nested_oof']['accuracy_answered']:.1%}"})
    lines += [markdown_table(pd.DataFrame(rows).set_index("model")), "",
              (f"Threshold = the top-class probability that answers {TARGET_COVERAGE:.0%} of TCGA "
              "cases, computed on the out-of-fold probabilities of the final recipe (the model "
              "that will be frozen). The nested-OOF columns show how it carries to models whose "
              "hyperparameters were picked without the test fold."), "",
              "![risk-coverage](origin_tcga_risk_coverage.png)", "",
              (f"**Primary model for answer-or-defer (rule: combined unless RNA-only has higher "
              f"paired nested top-1):** {MODEL_NAMES[f['primary']]}."), "",
              "## Liver-gene ablation on TCGA (planned sanity check)", ""]
    ad, a_s, r_s = f["abl_diff"], f["abl_sum"], f["rna_final_sum"]
    lines += [
        (f"Liver genes: {len(f['liver'])} genes from `configs/origin_liver_genes.txt` (TCGA "
        f"normal liver vs other TCGA normal tissues; see that file's header), "
        f"{int((~f['keep']).sum())} of them in the RNA input. Final RNA recipe refit without "
        f"them, plain 5-fold OOF on all {has_rna.sum()} TCGA RNA samples "
        f"({f['abl_seconds']:.0f} s):"),
        "",
        (f"- with liver genes: top-1 {fmt_ci(r_s['top1'])}; without: {fmt_ci(a_s['top1'])}; "
        f"difference {ad[0]:+.1%} (95% CI {ad[1]:+.1%} to {ad[2]:+.1%})."),
        ("- TCGA primaries are not liver biopsies, so a small change is expected here; the "
        "planned MET500 ablation asks whether liver biopsies change."),
        "",
        f"## Runtime\n\nTotal {f['total']:.0f} s on {f['n_jobs']} CPU workers.",
        "",
    ]
    return "\n".join(lines)
