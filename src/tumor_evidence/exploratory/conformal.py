"""EXPLORATORY, post hoc: conformal prediction sets for the frozen RNA model, and coverage under
the primary -> metastasis shift.

Settings (fixed before the first run, listed in reports/origin_exploratory_ood_fix_plan.md):
  * Split conformal, alpha = 0.10 (target coverage 90%), on the frozen RNA model's
    temperature-scaled probabilities. Quantile: the k-th smallest calibration score,
    k = ceil((n+1)(1-alpha)). (The first run used numpy's "higher" quantile at level k/n, one
    rank too high; corrected 2026-12-02, see conformal_quantile.)
  * Added with the correction: fixed-size lists (always the top 1, 2 or 3 origins) as a
    baseline for the MET500 coverage and list length.
  * Scores. LAC: 1 - p_true; set = {k : 1 - p_k <= q}. APS (Romano et al. 2020), primary
    non-randomised: score of label k = total probability of the classes ranked strictly above k
    plus p_k; set = {k : score_k <= q}. APS randomised (u ~ U(0,1), seed 0) as a sensitivity.
  * Calibration = TCGA out-of-fold probabilities of the frozen recipe (final_rna_* columns of
    data/processed/origin_tcga_oof.parquet: 5 patient-level folds, C=0.01, 5,000 genes; no
    MET500). Applied to the frozen model's MET500 probabilities.
  * TCGA held-out check: cross-conformal over the TCGA OOF rows (5 patient folds, seed 0):
    calibrate on 4, evaluate on 1.
  * Variant (same idea as ood_fix candidate 4): cross-conformal on MET500 in-scope patients,
    the same 5 folds as ood_fix (calibrate on 4 folds' in-scope metastases, test on the 5th);
    each untrained case gets the sets of the fold it was assigned to. Uses MET500 in-scope
    labels for calibration.
  * An empty set (no class passes) is a natural "none of these" flag.

Run: uv run python -m tumor_evidence.exploratory.conformal      (on te-dev; needs the
processed tables, not the RNA matrix)
Writes reports/origin_exploratory_conformal.{md,png} and origin_exploratory_conformal_sets.csv.
"""

from __future__ import annotations

import time
from datetime import UTC, datetime

import numpy as np
import pandas as pd

from tumor_evidence import paths
from tumor_evidence.exploratory import frozen_inputs
from tumor_evidence.exploratory.ood import FROZEN_FREEZE_COMMIT, N_BOOT, SEED, _md
from tumor_evidence.exploratory.ood_fix import GREY, PALETTE
from tumor_evidence.origin.evaluate import bootstrap_ci, patient_folds
from tumor_evidence.origin.modeling import CLASSES

ALPHA = 0.10
METHODS = {"lac": "LAC", "aps": "APS", "aps_rand": "APS randomised"}


# ---------------------------------------------------------------- conformal core


def conformal_quantile(scores: np.ndarray, alpha: float = ALPHA) -> float:
    """Split-conformal cutoff: the k-th smallest calibration score, k = ceil((n+1)(1-alpha)).
    +inf when k > n (too few calibration cases for that level).

    Corrected 2026-12-02: the first version took numpy's "higher" quantile at level k/n, which
    lands one rank too high for most n (e.g. the 92nd of 100 scores instead of the 91st).
    """
    s = np.sort(np.asarray(scores, float))
    n = len(s)
    k = int(np.ceil((n + 1) * (1 - alpha) - 1e-9))  # tolerance for float noise in (n+1)(1-a)
    if k > n:
        return float("inf")
    return float(s[k - 1])


def topk_sets(proba: np.ndarray, k: int) -> np.ndarray:
    """Fixed-size baseline: the k most probable classes for every case."""
    p = np.asarray(proba, float)
    sets = np.zeros(p.shape, bool)
    np.put_along_axis(sets, np.argsort(-p, axis=1)[:, :k], True, axis=1)
    return sets


def lac_all_scores(proba: np.ndarray) -> np.ndarray:
    """LAC score of every candidate label: 1 - p_k. Shape (n, K)."""
    return 1 - np.asarray(proba, float)


def aps_all_scores(proba: np.ndarray, u: np.ndarray | None = None) -> np.ndarray:
    """APS score of every candidate label: mass of classes ranked strictly above k, plus p_k
    (non-randomised) or u * p_k (randomised). Shape (n, K)."""
    p = np.asarray(proba, float)
    above = ((p[:, None, :] > p[:, :, None]) * p[:, None, :]).sum(axis=2)
    own = p if u is None else np.asarray(u, float)[:, None] * p
    return above + own


def all_scores(method: str, proba: np.ndarray, u: np.ndarray | None = None) -> np.ndarray:
    if method == "lac":
        return lac_all_scores(proba)
    if method == "aps":
        return aps_all_scores(proba)
    if method == "aps_rand":
        if u is None:
            raise ValueError("randomised APS needs u")
        return aps_all_scores(proba, u)
    raise ValueError(method)


def true_scores(method: str, proba: np.ndarray, y: np.ndarray,
                u: np.ndarray | None = None) -> np.ndarray:
    s = all_scores(method, proba, u)
    return s[np.arange(len(s)), np.asarray(y)]


def prediction_sets(method: str, proba: np.ndarray, qhat: float,
                    u: np.ndarray | None = None) -> np.ndarray:
    """Boolean (n, K): label k is in the set when its score <= qhat."""
    return all_scores(method, proba, u) <= qhat


def cross_conformal(method: str, proba: np.ndarray, y: np.ndarray, fold: np.ndarray,
                    u: np.ndarray | None = None, alpha: float = ALPHA,
                    extra: tuple[np.ndarray, np.ndarray, np.ndarray | None] | None = None):
    """Sets for each row of `proba` from the quantile of the OTHER folds' scores. `extra` =
    (proba, fold, u) of rows that are only scored (never calibrate). Returns (sets, extra_sets,
    qhat per fold)."""
    scores = true_scores(method, proba, y, u)
    sets = np.zeros(proba.shape, bool)
    ex_sets = None if extra is None else np.zeros(extra[0].shape, bool)
    qs = {}
    for f in np.unique(fold):
        q = conformal_quantile(scores[fold != f], alpha)
        qs[int(f)] = q
        m = fold == f
        sets[m] = prediction_sets(method, proba[m], q, None if u is None else u[m])
        if extra is not None:
            pe, fe, ue = extra
            me = fe == f
            if me.any():
                ex_sets[me] = prediction_sets(method, pe[me], q, None if ue is None else ue[me])
    return sets, ex_sets, qs


def covered(sets: np.ndarray, y: np.ndarray) -> np.ndarray:
    return sets[np.arange(len(sets)), np.asarray(y)]


# ---------------------------------------------------------------- summaries


def _mean_ci(a: np.ndarray):
    return bootstrap_ci(lambda x: float(np.mean(x)), np.asarray(a, float), n_boot=N_BOOT,
                        seed=SEED)


def _pct_ci(t) -> str:
    return f"{t[0]:.1%} ({t[1]:.1%}-{t[2]:.1%})"


def coverage_row(sets: np.ndarray, y: np.ndarray) -> dict:
    size = sets.sum(axis=1)
    cov = _mean_ci(covered(sets, y))
    return {"n": len(y), "coverage (95% CI)": _pct_ci(cov), "mean set size": f"{size.mean():.2f}",
            "empty sets": f"{np.mean(size == 0):.1%}", "size 1": f"{np.mean(size == 1):.1%}",
            "_cov": cov, "_size": float(size.mean())}


def size_row(sets: np.ndarray) -> dict:
    size = sets.sum(axis=1)
    row = {"n": len(size), "empty (95% CI)": _pct_ci(_mean_ci(size == 0)),
           "mean set size": f"{size.mean():.2f}"}
    for k in range(len(CLASSES) + 1):
        row[f"size {k}"] = f"{np.mean(size == k):.0%}"
    return row


def _clean(rows: list[dict]) -> pd.DataFrame:
    return pd.DataFrame([{k: v for k, v in r.items() if not k.startswith("_")} for r in rows])


# ---------------------------------------------------------------- run


def load_probabilities():
    d = paths.processed_dir()
    oof = pd.read_parquet(d / "origin_tcga_oof.parquet")
    oof = oof[oof["has_rna"]].sort_values("sample_id").reset_index(drop=True)
    p_t = oof[[f"final_rna_{c}" for c in CLASSES]].to_numpy(float)
    if np.isnan(p_t).any() or not np.allclose(p_t.sum(axis=1), 1, atol=1e-6):
        raise SystemExit("TCGA OOF probabilities are missing or do not sum to 1")
    met = pd.read_parquet(d / "origin_met500_predictions.parquet")
    met = met[met["has_rna"]].sort_values("sample_id").reset_index(drop=True)
    p_m = met[[f"p_rna_{c}" for c in CLASSES]].to_numpy(float)
    lookup = {c: i for i, c in enumerate(CLASSES)}
    y_m = np.array([lookup[v] if s == "in" else -1
                    for v, s in zip(met["label"], met["scope"], strict=True)])
    return oof, p_t, oof["y"].to_numpy(int), met, p_m, y_m


def run() -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t0 = time.monotonic()
    started = datetime.now(UTC)
    oof, p_t, y_t, met, p_m, y_m = load_probabilities()
    scope, group = met["scope"].to_numpy(), met["group"].to_numpy()
    organ, library = met["biopsy_site"].to_numpy(), met["library"].to_numpy()
    is_in = scope == "in"
    rng = np.random.default_rng(SEED)
    u_t, u_m = rng.uniform(size=len(y_t)), rng.uniform(size=len(y_m))

    # TCGA cross-conformal (held-out check)
    fold_t = np.full(len(y_t), -1)
    for f, (_, te) in enumerate(patient_folds(y_t, oof["patient_id"].to_numpy(), 5, seed=SEED)):
        fold_t[te] = f
    # MET500 folds: identical to ood_fix candidate 4
    fold_in, fold_un = frozen_inputs.met_folds(y_m[is_in], met.loc[is_in, "patient_id"].to_numpy(),
                                               int((~is_in).sum()))

    q_tcga, sets_tc, sets_met, q_met_folds = {}, {}, {}, {}
    tcga_rows, rows_overall = [], []
    sub_rows, un_rows, flag_rows = [], [], []
    out = met[["sample_id", "scope", "group", "biopsy_site", "library"]].copy()
    for m, name in METHODS.items():
        ut = u_t if m == "aps_rand" else None
        um = u_m if m == "aps_rand" else None
        # held-out TCGA
        s_tc, _, _ = cross_conformal(m, p_t, y_t, fold_t, ut)
        tcga_rows.append({"method": name, **coverage_row(s_tc, y_t)})
        # TCGA-calibrated, applied to MET500
        q = conformal_quantile(true_scores(m, p_t, y_t, ut))
        q_tcga[m] = q
        sets_tc[m] = prediction_sets(m, p_m, q, um)
        # MET500 cross-conformal
        s_in, s_un, qs = cross_conformal(
            m, p_m[is_in], y_m[is_in], fold_in, None if um is None else um[is_in],
            extra=(p_m[~is_in], fold_un, None if um is None else um[~is_in]))
        q_met_folds[m] = qs
        s_met = np.zeros(p_m.shape, bool)
        s_met[is_in], s_met[~is_in] = s_in, s_un
        sets_met[m] = s_met
        for cal, S in (("TCGA", sets_tc[m]), ("MET500 cross", s_met)):
            out[f"set_{m}_{cal.split()[0].lower()}"] = [
                ",".join(CLASSES[k] for k in np.flatnonzero(r)) for r in S]
            rows_overall.append({"method": name, "calibrated on": cal,
                                 **coverage_row(S[is_in], y_m[is_in])})
            for label, sel in ([(o.replace("_", " "), organ == o) for o in frozen_inputs.ORGANS]
                               + [("other organs", ~np.isin(organ, frozen_inputs.ORGANS))]
                               + [(f"library {lib}", library == lib)
                                  for lib in frozen_inputs.LIBRARIES]):
                k = is_in & sel
                sub_rows.append({"subgroup": label, "method": name, "calibrated on": cal,
                                 **coverage_row(S[k], y_m[k])})
            for label, sel in (("out of scope", scope == "out"), ("  cholangio", group == "cholangio"),
                               ("  bladder", group == "bladder"), ("  melanoma", group == "melanoma"),
                               ("other untrained", scope == "other"), ("all untrained", ~is_in),
                               ("in scope (for comparison)", is_in)):
                un_rows.append({"group": label, "method": name, "calibrated on": cal,
                                **size_row(S[sel])})
            empty = S.sum(axis=1) == 0
            flag_rows.append({"method": name, "calibrated on": cal,
                              "in scope flagged (false alarm)": _pct_ci(_mean_ci(empty[is_in])),
                              "out of scope flagged": _pct_ci(_mean_ci(empty[scope == "out"])),
                              "all untrained flagged": _pct_ci(_mean_ci(empty[~is_in]))})
    out.to_csv(paths.REPORTS_DIR / "origin_exploratory_conformal_sets.csv", index=False)

    # Fixed-size baseline: always return the top k origins (no calibration at all).
    topk_rows = []
    for label, sel in (("all in scope", is_in), ("liver", is_in & (organ == "liver"))):
        for k in (1, 2, 3):
            topk_rows.append({"cases": label, "list": f"always top {k}",
                              **coverage_row(topk_sets(p_m[sel], k), y_m[sel])})
        lac = sets_met["lac"][sel]
        topk_rows.append({"cases": label, "list": "LAC, calibrated on MET500 (cross)",
                          **coverage_row(lac, y_m[sel])})

    _figure(tcga_rows, rows_overall, sub_rows, sets_tc, sets_met, scope, plt)
    text = _report(len(y_t), q_tcga, q_met_folds, tcga_rows, rows_overall, sub_rows, un_rows,
                   flag_rows, int(is_in.sum()), fold_in, started, time.monotonic() - t0,
                   topk_rows)
    (paths.REPORTS_DIR / "origin_exploratory_conformal.md").write_text(text)
    print(text)


def _figure(tcga_rows, rows_overall, sub_rows, sets_tc, sets_met, scope, plt) -> None:
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.4), constrained_layout=True)
    series = [("LAC", "TCGA"), ("APS", "TCGA"), ("LAC", "MET500 cross"), ("APS", "MET500 cross")]
    cats = ["TCGA held-out"] + ["MET500 in scope"] + [
        "liver", "lymph node", "soft tissue", "bone marrow", "other organs",
        "library polyA", "library capture"]
    ns = {}
    ypos = np.arange(len(cats))[::-1]
    for j, (meth, cal) in enumerate(series):
        est, lo, hi, yy = [], [], [], []
        for i, c in enumerate(cats):
            if c == "TCGA held-out":
                if cal != "TCGA":
                    continue
                r = next(r for r in tcga_rows if r["method"] == meth)
            elif c == "MET500 in scope":
                r = next(r for r in rows_overall if r["method"] == meth and r["calibrated on"] == cal)
            else:
                r = next(r for r in sub_rows if r["subgroup"] == c and r["method"] == meth
                         and r["calibrated on"] == cal)
            ns[c] = r["n"]
            est.append(r["_cov"][0])
            lo.append(r["_cov"][1])
            hi.append(r["_cov"][2])
            yy.append(ypos[i] + 0.3 - 0.2 * j)
        est, lo, hi = map(np.array, (est, lo, hi))
        a1.errorbar(est, yy, xerr=[est - lo, hi - est], fmt="o", ms=4, color=PALETTE[j],
                    capsize=2, label=f"{meth}, calibrated on {cal}")
    a1.axvline(1 - ALPHA, color=GREY, ls="--", lw=1)
    a1.set_yticks(ypos, [f"{c} (n={ns[c]})" for c in cats], fontsize=8)
    a1.set(xlabel="Coverage: true class inside the set (95% CI); target 90%",
           title="Coverage under shift (alpha = 0.10)")
    a1.legend(frameon=False, fontsize=7.5, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.1))

    groups = [("in scope", scope == "in"), ("out of scope", scope == "out"),
              ("other untrained", scope == "other")]
    combos = [("LAC", "lac", "TCGA", sets_tc), ("APS", "aps", "TCGA", sets_tc),
              ("LAC", "lac", "MET500 cross", sets_met), ("APS", "aps", "MET500 cross", sets_met)]
    labels, rows = [], []
    for gname, sel in groups:
        for meth, key, cal, S in combos:
            size = S[key][sel].sum(axis=1)
            rows.append([np.mean(size == 0), np.mean(size == 1), np.mean(size == 2),
                         np.mean(size >= 3)])
            labels.append(f"{gname} (n={int(sel.sum())}) | {meth}, {cal}")
    rows = np.array(rows)
    y = np.arange(len(labels))[::-1]
    left = np.zeros(len(labels))
    for k, name in enumerate(["empty", "1 class", "2 classes", "3+ classes"]):
        a2.barh(y, rows[:, k], left=left, color=PALETTE[k], label=name, height=0.75)
        left += rows[:, k]
    a2.set_yticks(y, labels, fontsize=7)
    a2.set(xlabel="Share of cases", xlim=(0, 1), title="Prediction-set size")
    a2.legend(frameon=False, fontsize=7.5, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.1))
    fig.savefig(paths.REPORTS_DIR / "origin_exploratory_conformal.png", dpi=150)
    plt.close(fig)


def _report(n_tcga, q_tcga, q_met_folds, tcga_rows, rows_overall, sub_rows, un_rows, flag_rows,
            n_in, fold_in, started, seconds, topk_rows) -> str:
    qrows = [{"method": METHODS[m], "q (TCGA, n=" + f"{n_tcga:,})": f"{q_tcga[m]:.6g}",
              "q range over MET500 folds": f"{min(q_met_folds[m].values()):.4g} to "
                                           f"{max(q_met_folds[m].values()):.4g}"}
             for m in METHODS]
    lac_thr = 1 - q_tcga["lac"]
    sub = _clean([r for r in sub_rows if r["method"] != METHODS["aps_rand"]])
    un = _clean([r for r in un_rows if r["method"] != METHODS["aps_rand"]])
    sizes = np.bincount(fold_in).tolist()
    return f"""# EXPLORATORY: conformal prediction sets and coverage under shift

Status: exploratory, post hoc (designed after the frozen MET500 results; freeze {FROZEN_FREEZE_COMMIT[:7]} unchanged)

Generated {started:%Y-%m-%d %H:%M} UTC by `python -m tumor_evidence.exploratory.conformal`
({seconds:.0f} s on te-dev). Settings fixed before the run (module docstring; plan file).

**Correction (2026-12-02):** the first version of this report used a calibration cutoff one
rank too high (numpy's "higher" quantile at level k/n instead of the k-th smallest score,
k = ceil((n+1)(1-alpha))). That made sets slightly too large. Every number below uses the
corrected cutoff; the fixed-size comparison was added with the correction.

## Method

- Frozen RNA model probabilities (temperature-scaled). alpha = 0.10, target coverage 90%.
- **LAC**: score 1 - p(true class); the set keeps every class with p >= 1 - q.
- **APS** (non-randomised, primary): the set keeps classes in order of probability while the
  probability mass ranked above a class, plus its own, stays <= q. **APS randomised** is a
  sensitivity check.
- **Calibrated on TCGA**: final-recipe out-of-fold probabilities of {n_tcga:,} TCGA primaries
  (no MET500). **Calibrated on MET500 (cross-conformal)**: 5 folds over the {n_in} in-scope MET500
  patients (fold sizes {sizes}), calibrate on 4, test on the 5th; uses MET500 labels.

Calibration quantiles:

{_md(pd.DataFrame(qrows))}

With TCGA calibration, LAC keeps a class only if its probability is >= {lac_thr:.6f}.

## TCGA held-out (cross-conformal over the TCGA OOF rows, 5 patient folds)

{_md(_clean(tcga_rows))}

## MET500 in scope: coverage under shift

{_md(_clean(rows_overall))}

### Compared with fixed-size lists (in scope)

Does calibration buy anything over simply returning the model's top 1, 2 or 3 origins? Same
patients, same frozen probabilities. The fixed lists use no calibration data at all; the
conformal row uses labelled metastases (cross-fitted).

{_md(_clean(topk_rows))}

### By biopsy organ and library (in scope)

{_md(sub)}

## Untrained cancers: set sizes

{_md(un)}

## Empty set as a "none of these" flag

{_md(pd.DataFrame(flag_rows))}

![conformal](origin_exploratory_conformal.png)

## How to read this

- A **prediction set** is the list of origins the model cannot rule out. Conformal calibration
  promises that, for cases like the calibration cases, the true origin is in the set 90% of the
  time (**coverage**). Smaller sets are more useful.
- **Coverage under shift**: the promise only holds when new cases resemble the calibration
  cases. Calibrated on TCGA primaries and applied to metastases, it can fail; the MET500 rows
  show by how much.
- An **empty set** means no origin passes: a natural "none of these" answer. It is useful only
  if it happens more often for untrained cancers than for in-scope metastases.
- **Calibrated on MET500** uses labelled metastases (cross-fitted, so no case calibrates its
  own set). It answers "what would a small labelled set of metastases buy".

## Limitations

- Exploratory and post hoc; designed after the frozen MET500 results.
- TCGA calibration uses out-of-fold probabilities of fold models, while MET500 uses the final
  model fit on all TCGA (same recipe); this is standard but not exactly exchangeable.
- Conformal guarantees are marginal (on average over cases), not per organ or per class.
- Coverage CIs resample patients but do not refit the calibration quantile, so they understate
  calibration uncertainty, most for the cross-conformal variant (about 220 calibration cases
  per fold, esophagogastric 20 patients in total).
- Untrained cancers have no true class in the label set, so "coverage" does not apply to them;
  only set size and empty sets are reported.
"""


if __name__ == "__main__":
    run()
