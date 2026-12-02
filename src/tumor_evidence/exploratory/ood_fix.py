"""EXPLORATORY, post hoc: four pre-specified fixes for the failed distance detector.

Designed after the frozen MET500 results (freeze f70165f) and after the negative distance
result (reports/origin_exploratory_ood.md). Candidates and settings are listed in
reports/origin_exploratory_ood_fix_plan.md, committed together with this file BEFORE the
first run. Nothing here changes the frozen experiment.

Space: the frozen RNA model's own view (ranks -> its 5,000 genes -> its scaler), and PCA-50
fit on all 3,399 TCGA training primaries (the same Detector as ood.py).

Candidates (higher score = less familiar = more likely untrained):
  1. Relative Mahalanobis distance (Ren et al. 2021), PCA-50: min_k [MD_k(x) - MD_0(x)],
     MD_k = squared Mahalanobis to class k (class means + pooled within-class Ledoit-Wolf
     covariance), MD_0 = squared Mahalanobis to one class-agnostic Gaussian (mean and
     Ledoit-Wolf covariance of all TCGA training samples).
  2a. Max-logit: -max_k logit_k of the frozen classifier (raw logits, before temperature).
  2b. Energy: -logsumexp_k logit_k (T = 1), same logits.
  3. kNN: Euclidean distance to the 10th nearest TCGA training sample after L2-normalising
     every row, in the frozen model's standardised 5,000-gene space (not PCA).
  4. Metastasis-calibrated distance, CROSS-FITTED. Uses MET500 in-scope labels for fitting.
     5 patient folds over the 277 in-scope MET500 patients (stratified by class, seed 0);
     each untrained case is assigned at random to one fold (balanced, seed 0). For each
     fold, class means and a pooled within-class Ledoit-Wolf covariance are fit in the same
     TCGA PCA-50 coordinates on the OTHER folds' in-scope metastases; the held-out in-scope
     patients and that fold's untrained cases are scored by Mahalanobis distance to the
     nearest class. Untrained cases never enter any fit. Answers "what if you had a small
     labelled set of metastases".
References (not candidates): confidence (1 - top probability) and the original distance.

Evaluation: AUROC out of scope (53) vs in scope (277) and all untrained (219) vs in scope,
1,000-sample bootstrap CIs (cases resampled, seed 0); share caught at 20% false alarms;
paired bootstrap AUROC difference vs confidence. All candidates reported.

Run: uv run python -m tumor_evidence.exploratory.ood_fix     (on te-dev; needs the features)
Writes reports/origin_exploratory_ood_fix.{md,png} and origin_exploratory_ood_fix_scores.csv.
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from datetime import UTC, datetime

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from sklearn.covariance import LedoitWolf
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.neighbors import NearestNeighbors

from tumor_evidence import paths
from tumor_evidence.exploratory import frozen_inputs
from tumor_evidence.exploratory.ood import (
    FROZEN_FREEZE_COMMIT,
    N_BOOT,
    N_PCS,
    SEED,
    Detector,
    _md,
    auroc_ci,
    read_note,
    tpr_at_fpr,
)
from tumor_evidence.origin.evaluate import bootstrap_ci

K_NN = 10
FPR_POINT = 0.20
PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
GREY = "#8a8a8a"
CANDIDATES = {
    "rmd": "1 Relative Mahalanobis (PCA-50)",
    "max_logit": "2a Max-logit",
    "energy": "2b Energy",
    "knn": "3 kNN, k=10 (gene space)",
    "met_cal": "4 Metastasis-calibrated (cross-fitted)",
}
REFERENCES = {"confidence": "ref: confidence (1 - top p)",
              "distance": "ref: original distance"}
GROUPS = ("cholangio", "bladder", "melanoma", "other")


# ---------------------------------------------------------------- scores


def mahalanobis_sq(p: np.ndarray, means: np.ndarray, precision: np.ndarray) -> np.ndarray:
    """Squared Mahalanobis distance of every row of p to every row of means: (n, k)."""
    return np.stack([np.einsum("ij,jk,ik->i", p - m, precision, p - m) for m in means], axis=1)


@dataclass
class ClassGaussians:
    """Class means + one pooled within-class (Ledoit-Wolf) covariance."""

    means: np.ndarray
    precision: np.ndarray

    @classmethod
    def fit(cls, p: np.ndarray, y: np.ndarray) -> ClassGaussians:
        classes = np.unique(y)
        means = np.vstack([p[y == c].mean(axis=0) for c in classes])
        resid = p - means[np.searchsorted(classes, y)]
        return cls(means, LedoitWolf().fit(resid).precision_)

    def nearest(self, p: np.ndarray) -> np.ndarray:
        """Mahalanobis distance to the nearest class mean."""
        return np.sqrt(np.clip(mahalanobis_sq(p, self.means, self.precision).min(axis=1), 0,
                               None))


@dataclass
class RelativeMahalanobis:
    """Ren et al. 2021: class-conditional minus class-agnostic (background) Mahalanobis."""

    detector: Detector
    bg_mean: np.ndarray
    bg_precision: np.ndarray

    @classmethod
    def fit(cls, z: np.ndarray, y: np.ndarray, n_pcs: int = N_PCS) -> RelativeMahalanobis:
        det = Detector.fit(z, y, n_pcs=n_pcs)
        p = det.pca.transform(z)
        bg = LedoitWolf().fit(p)
        return cls(det, bg.location_, bg.precision_)

    def score(self, z: np.ndarray) -> np.ndarray:
        p = self.detector.pca.transform(z)
        md_k = mahalanobis_sq(p, self.detector.means, self.detector.precision)
        md_0 = mahalanobis_sq(p, self.bg_mean[None, :], self.bg_precision)[:, 0]
        return (md_k - md_0[:, None]).min(axis=1)


def max_logit_score(logits: np.ndarray) -> np.ndarray:
    return -np.asarray(logits, float).max(axis=1)


def energy_score(logits: np.ndarray, temperature: float = 1.0) -> np.ndarray:
    """Free energy E(x) = -T logsumexp(logits / T). Higher = less familiar."""
    return -temperature * logsumexp(np.asarray(logits, float) / temperature, axis=1)


def l2_normalise(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, float)
    return x / np.clip(np.linalg.norm(x, axis=1, keepdims=True), 1e-12, None)


def knn_score(reference: np.ndarray, query: np.ndarray, k: int = K_NN) -> np.ndarray:
    """Distance to the k-th nearest reference row, both sides L2-normalised (Sun et al. 2022)."""
    nn = NearestNeighbors(n_neighbors=k).fit(l2_normalise(reference))
    dist, _ = nn.kneighbors(l2_normalise(query))
    return dist[:, k - 1]


def cross_fit_metastasis_distance(p_in: np.ndarray, y_in: np.ndarray, fold_in: np.ndarray,
                                  p_un: np.ndarray, fold_un: np.ndarray):
    """Candidate 4. In-scope rows are scored by the fit on the other folds; each untrained row
    by the fit of the fold it was assigned to. Untrained rows are never fit on."""
    s_in, s_un = np.full(len(p_in), np.nan), np.full(len(p_un), np.nan)
    for f in np.unique(fold_in):
        ref = ClassGaussians.fit(p_in[fold_in != f], y_in[fold_in != f])
        s_in[fold_in == f] = ref.nearest(p_in[fold_in == f])
        if (fold_un == f).any():
            s_un[fold_un == f] = ref.nearest(p_un[fold_un == f])
    return s_in, s_un


# ---------------------------------------------------------------- evaluation


def auroc_diff_ci(is_out: np.ndarray, a: np.ndarray, b: np.ndarray, n_boot: int = N_BOOT):
    """AUROC(a) - AUROC(b) on the same cases, paired bootstrap CI."""
    y = is_out.astype(int)
    return bootstrap_ci(lambda yy, aa, bb: roc_auc_score(yy, aa) - roc_auc_score(yy, bb),
                        y, a, b, n_boot=n_boot, seed=SEED)


def tpr_ci(is_out: np.ndarray, score: np.ndarray, n_boot: int = N_BOOT):
    return bootstrap_ci(lambda yy, ss: tpr_at_fpr(yy, ss, FPR_POINT), is_out.astype(int),
                        score, n_boot=n_boot, seed=SEED)


def evaluate(scores: pd.DataFrame, columns: dict[str, str], n_boot: int = N_BOOT):
    """Main table (2 comparisons x every score) and a per-group AUROC table."""
    inn = scores["scope"] == "in"
    comps = {"out of scope vs in scope": scores["scope"] == "out",
             "all untrained vs in scope": scores["scope"] != "in"}
    rows, raw = [], []
    for cname, mask in comps.items():
        sub = scores[inn | mask]
        is_out = (sub["scope"] != "in").to_numpy()
        for col, label in columns.items():
            s = sub[col].to_numpy()
            auc = auroc_ci(is_out, s, n_boot=n_boot)
            tpr = tpr_ci(is_out, s, n_boot=n_boot)
            diff = (auroc_diff_ci(is_out, s, sub["confidence"].to_numpy(), n_boot=n_boot)
                    if col != "confidence" else (np.nan, np.nan, np.nan))
            raw.append({"comparison": cname, "score": col, "auc": auc, "tpr": tpr, "diff": diff,
                        "n_in": int((~is_out).sum()), "n_out": int(is_out.sum())})
            rows.append({"comparison": f"{cname} ({int(is_out.sum())} vs {int((~is_out).sum())})",
                         "score": label,
                         "AUROC (95% CI)": f"{auc[0]:.3f} ({auc[1]:.3f}-{auc[2]:.3f})",
                         "caught at 20% false alarms": f"{tpr[0]:.0%} ({tpr[1]:.0%}-{tpr[2]:.0%})",
                         "AUROC minus confidence": "-" if col == "confidence" else
                         f"{diff[0]:+.3f} ({diff[1]:+.3f} to {diff[2]:+.3f})"})
    grp_rows = []
    for g in GROUPS:
        sub = scores[inn | (scores["group"] == g) & ~inn]
        is_out = (sub["scope"] != "in").to_numpy()
        row = {"untrained group": g, "n": int(is_out.sum())}
        for col, label in columns.items():
            est, lo, hi = auroc_ci(is_out, sub[col].to_numpy(), n_boot=n_boot)
            row[label] = f"{est:.2f} ({lo:.2f}-{hi:.2f})"
        grp_rows.append(row)
    return pd.DataFrame(rows), pd.DataFrame(grp_rows), raw


# ---------------------------------------------------------------- run


def compute_scores(inp: frozen_inputs.FrozenInputs) -> pd.DataFrame:
    scope = inp.scope
    rmd = RelativeMahalanobis.fit(inp.z_t, inp.y_t)
    det = rmd.detector
    p_m = det.pca.transform(inp.z_m)
    is_in = scope == "in"
    y_m = inp.y_m
    fold_in, fold_un = frozen_inputs.met_folds(
        y_m[is_in], inp.met.loc[is_in, "patient_id"].to_numpy(), int((~is_in).sum()))
    s_in, s_un = cross_fit_metastasis_distance(p_m[is_in], y_m[is_in], fold_in, p_m[~is_in],
                                               fold_un)
    met_cal = np.full(len(scope), np.nan)
    met_cal[is_in], met_cal[~is_in] = s_in, s_un
    fold = np.full(len(scope), -1)
    fold[is_in], fold[~is_in] = fold_in, fold_un
    return pd.DataFrame({
        "sample_id": inp.met["sample_id"].to_numpy(), "scope": scope,
        "group": inp.met["group"].to_numpy(), "biopsy_site": inp.met["biopsy_site"].to_numpy(),
        "library": inp.met["library"].to_numpy(), "met_fold": fold,
        "confidence": 1 - inp.proba_m.max(axis=1), "distance": det.distance(inp.z_m),
        "rmd": rmd.score(inp.z_m), "max_logit": max_logit_score(inp.logits_m),
        "energy": energy_score(inp.logits_m), "knn": knn_score(inp.z_t, inp.z_m),
        "met_cal": met_cal})


def run() -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t0 = time.monotonic()
    started = datetime.now(UTC)
    inp = frozen_inputs.load()
    scores = compute_scores(inp)
    scores.to_csv(paths.REPORTS_DIR / "origin_exploratory_ood_fix_scores.csv", index=False)
    columns = {**{k: REFERENCES[k] for k in REFERENCES}, **CANDIDATES}
    main, groups, raw = evaluate(scores, columns)
    _figure(scores, raw, plt)
    text = _report(main, groups, raw, scores, started, time.monotonic() - t0)
    (paths.REPORTS_DIR / "origin_exploratory_ood_fix.md").write_text(text)
    print(text)


def _figure(scores: pd.DataFrame, raw: list[dict], plt) -> None:
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 4.8), constrained_layout=True)
    sub = scores[scores["scope"].isin(["in", "out"])]
    is_out = (sub["scope"] == "out").to_numpy().astype(int)
    n_in, n_out = int((sub["scope"] == "in").sum()), int(is_out.sum())
    for col, ls in (("confidence", "--"), ("distance", ":")):
        fpr, tpr, _ = roc_curve(is_out, sub[col].to_numpy())
        a1.plot(fpr, tpr, color=GREY, lw=1.6, ls=ls, label=REFERENCES[col])
    for color, (col, label) in zip(PALETTE, CANDIDATES.items(), strict=True):
        fpr, tpr, _ = roc_curve(is_out, sub[col].to_numpy())
        a1.plot(fpr, tpr, color=color, lw=1.8, label=label)
    a1.plot([0, 1], [0, 1], color=GREY, lw=0.8)
    a1.axvline(FPR_POINT, color=GREY, lw=0.8, ls="-.")
    a1.set(xlabel="In-scope metastases wrongly flagged (false-alarm rate)",
           ylabel="Out-of-scope cases flagged",
           title=f"Out of scope (n={n_out}) vs in scope (n={n_in})")
    a1.legend(frameon=False, fontsize=7.5, loc="lower right")

    labels = list(REFERENCES) + list(CANDIDATES)
    names = {**REFERENCES, **CANDIDATES}
    ypos = np.arange(len(labels))[::-1]
    for color, (cname, off) in zip(PALETTE[:2], (("out of scope vs in scope", 0.15),
                                                  ("all untrained vs in scope", -0.15)),
                                   strict=True):
        rs = {r["score"]: r for r in raw if r["comparison"] == cname}
        est = np.array([rs[k]["auc"][0] for k in labels])
        lo = np.array([rs[k]["auc"][1] for k in labels])
        hi = np.array([rs[k]["auc"][2] for k in labels])
        n_out_c = rs[labels[0]]["n_out"]
        a2.errorbar(est, ypos + off, xerr=[est - lo, hi - est], fmt="o", color=color, capsize=2,
                    label=f"{cname} (n={n_out_c} vs {rs[labels[0]]['n_in']})")
    a2.axvline(0.5, color=GREY, lw=0.8, ls="--")
    a2.set_yticks(ypos, [names[k] for k in labels], fontsize=8)
    a2.set(xlabel="AUROC (95% bootstrap CI); 0.5 = chance", title="All candidates, MET500")
    a2.legend(frameon=False, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.12))
    fig.savefig(paths.REPORTS_DIR / "origin_exploratory_ood_fix.png", dpi=150)
    plt.close(fig)


def _report(main: pd.DataFrame, groups: pd.DataFrame, raw: list[dict], scores: pd.DataFrame,
            started: datetime, seconds: float) -> str:
    oo = {r["score"]: r for r in raw if r["comparison"] == "out of scope vs in scope"}
    best = max(CANDIDATES, key=lambda k: oo[k]["auc"][0])
    b = oo[best]
    conf = oo["confidence"]
    n = scores["scope"].value_counts()
    if b["diff"][1] > 0:
        verdict = "Its paired CI against confidence excludes 0 (better than confidence here)."
    elif b["diff"][2] < 0:
        verdict = "Even this one is worse than confidence (paired CI below 0)."
    else:
        verdict = "Its paired CI against confidence includes 0: not shown to beat confidence."
    fold_sizes = scores[scores["scope"] == "in"]["met_fold"].value_counts().sort_index().tolist()
    return f"""# EXPLORATORY: four pre-specified fixes for the untrained-cancer detector

Status: exploratory, post hoc (designed after the frozen MET500 results; freeze {FROZEN_FREEZE_COMMIT[:7]} unchanged)

Generated {started:%Y-%m-%d %H:%M} UTC by `python -m tumor_evidence.exploratory.ood_fix`
({seconds:.0f} s on te-dev). Candidates and settings were committed before this run in
`reports/origin_exploratory_ood_fix_plan.md`; plan commit `e4ea3d8`, pushed 2026-12-02 10:55:55 EST; the first run started 15:57:39 UTC
(10:57:39 EST). Since that commit `ood_fix.py` changed only in a plot legend and in reading the
hand-written notes from `reports/notes/`; every number is unchanged.

## Question

The distance detector (`origin_exploratory_ood.md`) could not tell untrained cancers from
in-scope metastases (AUROC 0.54). Do any of four pre-specified fixes do better, and do they
beat the frozen model's own confidence?

## Data

MET500 patients with RNA: in scope {n.get("in", 0)}, out of scope {n.get("out", 0)}
(cholangio, bladder, melanoma), other untrained {n.get("other", 0)}. Fit sets: TCGA 3,399 training
primaries for candidates 1-3; candidate 4 is fit on MET500 in-scope metastases, cross-fitted
over 5 folds (in-scope fold sizes {fold_sizes}). MET500 labels are otherwise used only to
score.

## Results: all candidates (AUROC; 0.5 = chance, 1 = perfect)

{_md(main)}

"Caught at 20% false alarms" = share of untrained cases flagged when the cutoff wrongly flags
20% of in-scope metastases. "AUROC minus confidence" is a paired bootstrap difference on the
same cases; a CI that excludes 0 means the candidate is better (+) or worse (-) than
confidence.

### By untrained group (each vs all in-scope; AUROC, 95% CI)

{_md(groups)}

![fixes](origin_exploratory_ood_fix.png)

## Most promising

**Most promising, needs a separate test: {CANDIDATES[best]}**, AUROC {b["auc"][0]:.3f}
({b["auc"][1]:.3f}-{b["auc"][2]:.3f}) for out of scope vs in scope, vs confidence
{conf["auc"][0]:.3f}; difference {b["diff"][0]:+.3f} ({b["diff"][1]:+.3f} to {b["diff"][2]:+.3f}).
It was picked as the highest of five scores on the same {b["n_in"] + b["n_out"]} cases it is evaluated on, so
its AUROC is optimistic (winner's curse). {verdict} It needs a fresh cohort before any claim.

## What the numbers say (written by hand after the run)

{read_note("origin_exploratory_ood_fix_numbers.md")}

## How to read this

- Each score ranks MET500 cases from "looks like something the model was trained on" to "looks
  unfamiliar". AUROC is the chance a random untrained case ranks as less familiar than a random
  in-scope metastasis.
- The grey references are the frozen model's confidence (the bar to beat) and the original
  distance (the failure being fixed).
- Candidate 4 is different in kind: it learns what in-scope **metastases** look like from
  labelled MET500 cases (cross-fitted, so no case scores itself). It answers "what would a
  small labelled set of metastases buy", not "does the TCGA-only model generalise".

## Limitations

- Exploratory and post hoc; candidates were chosen after seeing that the distance detector
  failed. Settings were committed before this run, and nothing was tuned on MET500.
- Picking the best of five scores on the same data is optimistic; no candidate is validated.
- Untrained groups are small (bile duct 24, bladder 16, melanoma 13) and "other" is a mix.
- Candidate 4 uses MET500 in-scope labels; its folds are small (esophagogastric has 20
  patients in total), and the bootstrap CI does not refit the folds, so it understates the
  uncertainty from the fit.
- No TCGA operating point is reported here; these are threshold-free comparisons on MET500.
"""


if __name__ == "__main__":
    run()
