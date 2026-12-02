"""EXPLORATORY, post hoc: WHY did the distance detector fail? Four pre-specified checks.

The distance score of ood.py (Mahalanobis to the nearest class centre, PCA-50 of the frozen
RNA model's space) separated untrained cancers from in-scope metastases at AUROC 0.54. This
module measures four candidate explanations; it fits nothing on MET500.

H1 primary -> metastasis shift. Distance for TCGA held-out primaries (5-fold patient CV,
   classifier + detector refit per fold, as in ood.py) vs MET500 in scope vs untrained:
   medians, IQRs, bootstrap CIs; AUROC TCGA held-out vs MET500 in scope.
H2 biopsy organ / normal-tissue admixture. In-scope distance by biopsy organ and library;
   untrained-vs-in-scope AUROC within the same organ where both arms have n >= 10; a
   liver-tissue score (mean within-sample rank of the 229 pinned liver genes) vs distance.
H3 which directions carry the shift. Share of the MET500-vs-TCGA mean shift (frozen model's
   standardised 5,000-gene space) inside vs outside the top-50 PCs; shift size relative to
   between-class separation in PCA-50 vs in the classifier's logit space.
H4 nearest-class confusion. For each case, distance to the nearest and 2nd-nearest class
   centre; which class is nearest; untrained cases vs in-scope metastases of that class.

Run: uv run python -m tumor_evidence.exploratory.ood_diagnosis   (on te-dev)
Writes reports/origin_exploratory_ood_diagnosis.{md,png} and *_diagnosis_scores.csv.
"""

from __future__ import annotations

import time
from datetime import UTC, datetime

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import spearmanr
from sklearn.covariance import LedoitWolf

from tumor_evidence import paths
from tumor_evidence.exploratory import frozen_inputs
from tumor_evidence.exploratory.ood import (
    FROZEN_FREEZE_COMMIT,
    N_BOOT,
    N_FOLDS,
    PASS_TCGA,
    SEED,
    Detector,
    _md,
    auroc_ci,
    embed,
    read_note,
)
from tumor_evidence.exploratory.ood_fix import GREY, PALETTE, mahalanobis_sq
from tumor_evidence.origin import modeling
from tumor_evidence.origin.evaluate import (
    OriginModel,
    bootstrap_ci,
    patient_folds,
    rank_within_sample,
)

MIN_N_ORGAN = 10
CLASSES = modeling.CLASSES


# ---------------------------------------------------------------- helpers (pure)


def nearest_two(d2: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """From squared distances (n, k): d1, d2 (distances), nearest and 2nd-nearest class."""
    order = np.argsort(d2, axis=1)
    rows = np.arange(len(d2))
    d = np.sqrt(np.clip(d2, 0, None))
    return d[rows, order[:, 0]], d[rows, order[:, 1]], order[:, 0], order[:, 1]


def subspace_share(delta: np.ndarray, components: np.ndarray,
                   weights: np.ndarray | None = None) -> float:
    """Share of sum_i w_i ||delta_i||^2 that lies in the span of `components` (orthonormal
    rows). delta: (m, D) shift vectors."""
    delta = np.atleast_2d(delta)
    w = np.ones(len(delta)) if weights is None else np.asarray(weights, float)
    inside = ((delta @ components.T) ** 2).sum(axis=1)
    total = (delta ** 2).sum(axis=1)
    return float((w * inside).sum() / (w * total).sum())


def shift_vs_separation(r_ref: np.ndarray, y_ref: np.ndarray, r_new: np.ndarray,
                        y_new: np.ndarray) -> dict:
    """Class-conditional mean shift (new - ref) in Mahalanobis units of the reference pooled
    within-class covariance, and the median between-class separation in the same units."""
    classes = np.unique(y_ref)
    mu = np.vstack([r_ref[y_ref == c].mean(axis=0) for c in classes])
    prec = LedoitWolf().fit(r_ref - mu[np.searchsorted(classes, y_ref)]).precision_
    shifts, n = [], []
    for i, c in enumerate(classes):
        if (y_new == c).any():
            d = r_new[y_new == c].mean(axis=0) - mu[i]
            shifts.append(float(np.sqrt(d @ prec @ d)))
            n.append(int((y_new == c).sum()))
    seps = [float(np.sqrt((mu[a] - mu[b]) @ prec @ (mu[a] - mu[b])))
            for a in range(len(classes)) for b in range(a + 1, len(classes))]
    shift = float(np.average(shifts, weights=n))
    sep = float(np.median(seps))
    return {"shift": shift, "separation": sep, "ratio": shift / sep,
            "per_class": dict(zip([int(c) for c in classes if (y_new == c).any()], shifts,
                                  strict=True))}


def centred_logits(logits: np.ndarray) -> np.ndarray:
    """Logits minus their row mean, last column dropped (sum-to-zero -> full-rank coords)."""
    c = np.asarray(logits, float) - np.asarray(logits, float).mean(axis=1, keepdims=True)
    return c[:, :-1]


def median_ci(a: np.ndarray, n_boot: int = N_BOOT):
    return bootstrap_ci(lambda x: float(np.median(x)), np.asarray(a, float), n_boot=n_boot,
                        seed=SEED)


def median_diff_ci(a: np.ndarray, b: np.ndarray, n_boot: int = N_BOOT, seed: int = SEED):
    """median(a) - median(b), two independent bootstrap resamples."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    rng = np.random.default_rng(seed)
    boots = [np.median(a[rng.integers(0, len(a), len(a))]) -
             np.median(b[rng.integers(0, len(b), len(b))]) for _ in range(n_boot)]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return float(np.median(a) - np.median(b)), float(lo), float(hi)


def spearman_ci(a: np.ndarray, b: np.ndarray, n_boot: int = N_BOOT):
    return bootstrap_ci(lambda x, y: float(spearmanr(x, y).statistic), np.asarray(a, float),
                        np.asarray(b, float), n_boot=n_boot, seed=SEED)


def _iqr(a) -> str:
    q1, q3 = np.percentile(a, [25, 75])
    return f"{q1:.2f}-{q3:.2f}"


def _ci(t, fmt=".2f") -> str:
    return f"{t[0]:{fmt}} ({t[1]:{fmt}} to {t[2]:{fmt}})"


# ---------------------------------------------------------------- TCGA cross-validation


def _fold(x_t, y_t, x_m, train, test):
    model = OriginModel(n_genes=5000, rank=True, C=0.01, seed=SEED).fit(x_t[train], y_t[train])
    z_tr, z_te, z_m = embed(model, x_t[train]), embed(model, x_t[test]), embed(model, x_m)
    det = Detector.fit(z_tr, y_t[train])
    d2_te = mahalanobis_sq(det.pca.transform(z_te), det.means, det.precision)
    return {"test": test, "d2": d2_te, "conf": model.predict_proba(x_t[test]).max(axis=1),
            "logits": model.clf_.decision_function(z_te), "met_dist": det.distance(z_m)}


def tcga_cv(inp: frozen_inputs.FrozenInputs, n_jobs: int = N_FOLDS) -> dict:
    folds = patient_folds(inp.y_t, inp.tcga["sample_id"].to_numpy(), n_splits=N_FOLDS, seed=SEED)
    out = Parallel(n_jobs=n_jobs)(delayed(_fold)(inp.x_t, inp.y_t, inp.x_m, tr, te)
                                  for tr, te in folds)
    n = len(inp.y_t)
    d2 = np.full((n, len(CLASSES)), np.nan)
    conf, logits = np.full(n, np.nan), np.full((n, len(CLASSES)), np.nan)
    for r in out:
        d2[r["test"]], conf[r["test"]], logits[r["test"]] = r["d2"], r["conf"], r["logits"]
    return {"d2": d2, "conf": conf, "logits": logits,
            "met_dist_folds": np.mean([r["met_dist"] for r in out], axis=0)}


# ---------------------------------------------------------------- run


def run() -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t0 = time.monotonic()
    started = datetime.now(UTC)
    inp = frozen_inputs.load()
    t_load = time.monotonic() - t0
    cv = tcga_cv(inp)
    t_cv = time.monotonic() - t0 - t_load
    det = Detector.fit(inp.z_t, inp.y_t)
    p_t, p_m = det.pca.transform(inp.z_t), det.pca.transform(inp.z_m)
    d1_m, d2nd_m, near_m, second_m = nearest_two(mahalanobis_sq(p_m, det.means, det.precision))
    d1_t, d2nd_t, _, _ = nearest_two(cv["d2"])
    cut = float(np.quantile(d1_t, PASS_TCGA))

    met = inp.met
    scope, group = met["scope"].to_numpy(), met["group"].to_numpy()
    organ, library = met["biopsy_site"].to_numpy(), met["library"].to_numpy()
    conf_m = 1 - inp.proba_m.max(axis=1)
    is_in, is_out = scope == "in", scope == "out"

    # liver-tissue score: mean within-sample rank (over all input genes) of the pinned liver genes
    liver = set(modeling.read_gene_list(modeling.LIVER_GENES_FILE))
    liver_idx = np.array([i for i, g in enumerate(inp.genes) if g in liver])
    liver_m = rank_within_sample(inp.x_m)[:, liver_idx].mean(axis=1)

    scores = pd.DataFrame({
        "sample_id": met["sample_id"], "scope": scope, "group": group, "biopsy_site": organ,
        "library": library, "distance": d1_m, "distance_2nd": d2nd_m,
        "nearest": [CLASSES[i] for i in near_m], "second": [CLASSES[i] for i in second_m],
        "pred_rna": [CLASSES[i] for i in inp.proba_m.argmax(axis=1)],
        "distance_fold_detectors": cv["met_dist_folds"], "confidence_score": conf_m,
        "liver_score": liver_m})
    scores.to_csv(paths.REPORTS_DIR / "origin_exploratory_ood_diagnosis_scores.csv", index=False)

    R = {}  # everything the report needs
    # ---- H1
    sets = {"TCGA held-out primaries (5-fold CV)": d1_t,
            "MET500 in scope": d1_m[is_in],
            "MET500 out of scope (all)": d1_m[is_out],
            **{f"  {g}": d1_m[group == g] for g in ("cholangio", "bladder", "melanoma")},
            "MET500 other untrained": d1_m[scope == "other"]}
    R["h1"] = pd.DataFrame([{"group": k, "n": len(v), "median distance (95% CI)": _ci(median_ci(v)),
                             "IQR": _iqr(v), f"above TCGA {PASS_TCGA:.0%} cutoff ({cut:.2f})":
                             f"{np.mean(v > cut):.0%}"} for k, v in sets.items()])
    R["h1_fold"] = {k: float(np.median(v)) for k, v in
                    (("in", cv["met_dist_folds"][is_in]), ("out", cv["met_dist_folds"][is_out]),
                     ("other", cv["met_dist_folds"][scope == "other"]))}
    R["h1_diff_in_tcga"] = median_diff_ci(d1_m[is_in], d1_t)
    R["h1_diff_out_in"] = median_diff_ci(d1_m[is_out], d1_m[is_in])
    R["h1_diff_un_in"] = median_diff_ci(d1_m[~is_in], d1_m[is_in])
    lab = np.r_[np.zeros(len(d1_t)), np.ones(is_in.sum())]
    R["h1_auc_dist"] = auroc_ci(lab, np.r_[d1_t, d1_m[is_in]])
    R["h1_auc_conf"] = auroc_ci(lab, np.r_[1 - cv["conf"], conf_m[is_in]])
    R["h1_auc_out_in"] = auroc_ci(is_out[is_in | is_out], d1_m[is_in | is_out])
    R["cut"], R["n_tcga"] = cut, len(d1_t)

    # ---- H2
    rows = []
    for o in (*frozen_inputs.ORGANS, "other organs"):
        m = ~np.isin(organ, frozen_inputs.ORGANS) if o == "other organs" else organ == o
        row = {"biopsy organ": o}
        for name, sel in (("in scope", is_in), ("out of scope", is_out),
                          ("other untrained", scope == "other")):
            v = d1_m[m & sel]
            row[f"{name}: n"] = len(v)
            row[f"{name}: median (IQR)"] = (f"{np.median(v):.2f} ({_iqr(v)})" if len(v) else "-")
        rows.append(row)
    R["h2_organ"] = pd.DataFrame(rows)
    rows = []
    for o in (*frozen_inputs.ORGANS, "all organs"):
        m = np.ones(len(organ), bool) if o == "all organs" else organ == o
        for cname, sel in (("out of scope", is_out), ("all untrained", ~is_in)):
            n_in, n_un = int((m & is_in).sum()), int((m & sel).sum())
            if n_in < MIN_N_ORGAN or n_un < MIN_N_ORGAN:
                continue
            keep = m & (is_in | sel)
            lbl = (~is_in[keep]).astype(int)
            rows.append({"organ": o, "comparison": cname, "n untrained": n_un, "n in scope": n_in,
                         "AUROC distance": _ci(auroc_ci(lbl, d1_m[keep]), ".2f"),
                         "AUROC confidence": _ci(auroc_ci(lbl, conf_m[keep]), ".2f")})
    R["h2_within"] = pd.DataFrame(rows)
    rows = []
    for lib in frozen_inputs.LIBRARIES:
        row = {"library": lib}
        for name, sel in (("in scope", is_in), ("out of scope", is_out),
                          ("other untrained", scope == "other")):
            v = d1_m[(library == lib) & sel]
            row[f"{name}: n"] = len(v)
            row[f"{name}: median"] = f"{np.median(v):.2f}" if len(v) else "-"
        rows.append(row)
    R["h2_library"] = pd.DataFrame(rows)
    R["h2_lib_diff"] = median_diff_ci(d1_m[is_in & (library == "capture")],
                                      d1_m[is_in & (library == "polyA")])
    R["h2_liver_vs_rest"] = median_diff_ci(d1_m[is_in & (organ == "liver")],
                                           d1_m[is_in & (organ != "liver")])
    R["h2_liver_score"] = {
        "median liver score, in-scope liver biopsies": float(np.median(liver_m[is_in & (organ == "liver")])),
        "median liver score, in-scope other organs": float(np.median(liver_m[is_in & (organ != "liver")])),
        "rho_all_in": spearman_ci(liver_m[is_in], d1_m[is_in]),
        "rho_liver_in": spearman_ci(liver_m[is_in & (organ == "liver")],
                                    d1_m[is_in & (organ == "liver")]),
        "n_liver_genes": len(liver_idx), "n_in": int(is_in.sum()),
        "n_liver_in": int((is_in & (organ == "liver")).sum())}

    # ---- H3
    comps = det.pca.components_
    zt_mean = inp.z_t.mean(axis=0)
    y_m = inp.y_m
    deltas_c = np.vstack([inp.z_m[is_in & (y_m == c)].mean(axis=0) - inp.z_t[inp.y_t == c].mean(axis=0)
                          for c in range(len(CLASSES))])
    w_c = np.array([(is_in & (y_m == c)).sum() for c in range(len(CLASSES))])
    d_in = inp.z_m[is_in].mean(axis=0) - zt_mean
    d_out = inp.z_m[is_out].mean(axis=0) - zt_mean
    d_un = inp.z_m[~is_in].mean(axis=0) - zt_mean
    d_out_in = inp.z_m[is_out].mean(axis=0) - inp.z_m[is_in].mean(axis=0)
    R["h3_share"] = pd.DataFrame([
        {"shift vector": "MET500 in scope minus TCGA, within class (weighted by MET500 n)",
         "share inside top-50 PCs": f"{subspace_share(deltas_c, comps, w_c):.1%}",
         "length (SD units, 5,000-gene space)": f"{np.sqrt(np.average((deltas_c ** 2).sum(1), weights=w_c)):.1f}"},
        {"shift vector": "MET500 in scope minus TCGA, pooled",
         "share inside top-50 PCs": f"{subspace_share(d_in, comps):.1%}",
         "length (SD units, 5,000-gene space)": f"{np.linalg.norm(d_in):.1f}"},
        {"shift vector": "MET500 out of scope minus TCGA, pooled",
         "share inside top-50 PCs": f"{subspace_share(d_out, comps):.1%}",
         "length (SD units, 5,000-gene space)": f"{np.linalg.norm(d_out):.1f}"},
        {"shift vector": "MET500 all untrained minus TCGA, pooled",
         "share inside top-50 PCs": f"{subspace_share(d_un, comps):.1%}",
         "length (SD units, 5,000-gene space)": f"{np.linalg.norm(d_un):.1f}"},
        {"shift vector": "MET500 out of scope minus MET500 in scope",
         "share inside top-50 PCs": f"{subspace_share(d_out_in, comps):.1%}",
         "length (SD units, 5,000-gene space)": f"{np.linalg.norm(d_out_in):.1f}"}])
    R["h3_var_share"] = float(det.pca.explained_variance_ratio_.sum())
    R["h3_dim_share"] = len(comps) / inp.z_t.shape[1]
    # whitened cosine between the in-scope and out-of-scope shifts in PCA-50
    w_half = np.linalg.cholesky(det.precision)  # precision = L L^T; L^T d is whitened
    a, b = w_half.T @ (comps @ d_in), w_half.T @ (comps @ d_out)
    R["h3_cos"] = float(a @ b / np.linalg.norm(a) / np.linalg.norm(b))
    sv = {"PCA-50 (the detector's space), TCGA all": shift_vs_separation(p_t, inp.y_t, p_m[is_in],
                                                                         y_m[is_in]),
          "classifier logits (centred), TCGA in-sample, frozen model":
              shift_vs_separation(centred_logits(inp.logits_t), inp.y_t,
                                  centred_logits(inp.logits_m[is_in]), y_m[is_in]),
          "classifier logits (centred), TCGA held-out (CV fold models)":
              shift_vs_separation(centred_logits(cv["logits"]), inp.y_t,
                                  centred_logits(inp.logits_m[is_in]), y_m[is_in])}
    R["h3_sep"] = pd.DataFrame([{
        "space": k, "metastasis shift (Mahalanobis, within class)": f"{v['shift']:.2f}",
        "median between-class separation": f"{v['separation']:.2f}",
        "shift / separation": f"{v['ratio']:.2f}",
        "per class shift": ", ".join(f"{CLASSES[c]} {s:.1f}" for c, s in v["per_class"].items())}
        for k, v in sv.items()])
    R["h3_sv"] = sv

    # ---- H4
    gnames = {"in scope": is_in, "cholangio": group == "cholangio", "bladder": group == "bladder",
              "melanoma": group == "melanoma", "other untrained": scope == "other"}
    rows = [{"group": "TCGA held-out", "n": len(d1_t), "median d1": f"{np.median(d1_t):.2f}",
             "median d2": f"{np.median(d2nd_t):.2f}",
             "median gap d2-d1": f"{np.median(d2nd_t - d1_t):.2f}",
             "median ratio d1/d2": f"{np.median(d1_t / d2nd_t):.2f}",
             "nearest = predicted class": "-"}]
    pred = inp.proba_m.argmax(axis=1)
    for g, m in gnames.items():
        rows.append({"group": g, "n": int(m.sum()), "median d1": f"{np.median(d1_m[m]):.2f}",
                     "median d2": f"{np.median(d2nd_m[m]):.2f}",
                     "median gap d2-d1": f"{np.median(d2nd_m[m] - d1_m[m]):.2f}",
                     "median ratio d1/d2": f"{np.median(d1_m[m] / d2nd_m[m]):.2f}",
                     "nearest = predicted class": f"{np.mean(near_m[m] == pred[m]):.0%}"})
    R["h4"] = pd.DataFrame(rows)
    ct = pd.crosstab(pd.Series(np.where(is_in, "in scope", np.where(
        scope == "other", "other untrained", group)), name="group"),
        pd.Series([CLASSES[i] for i in near_m], name="nearest class"))
    R["h4_ct"] = ct.reindex(["in scope", "cholangio", "bladder", "melanoma", "other untrained"])
    rows = []
    for g in ("cholangio", "bladder", "melanoma", "other untrained"):
        m = gnames[g]
        c = int(np.bincount(near_m[m], minlength=len(CLASSES)).argmax())
        ref = is_in & (y_m == c)
        own = np.sqrt(mahalanobis_sq(p_m[ref], det.means[[c]], det.precision)[:, 0])
        rows.append({"untrained group": g, "modal nearest class": CLASSES[c],
                     "share nearest to it": f"{np.mean(near_m[m] == c):.0%}",
                     "untrained: median distance to it": f"{np.median(d1_m[m & (near_m == c)]):.2f}"
                     f" (n={int((m & (near_m == c)).sum())})",
                     "in-scope metastases of that class: median distance to own centre":
                     f"{np.median(own):.2f} (n={int(ref.sum())})",
                     "difference (95% CI)": _ci(median_diff_ci(d1_m[m & (near_m == c)], own))})
    R["h4_modal"] = pd.DataFrame(rows)
    keep = is_in | is_out
    R["h4_ratio_auc"] = auroc_ci(is_out[keep], (d1_m / d2nd_m)[keep])

    _figure(d1_t, d1_m, scope, group, organ, cut, plt)
    seconds = time.monotonic() - t0
    text = _report(R, started, seconds, t_load, t_cv)
    (paths.REPORTS_DIR / "origin_exploratory_ood_diagnosis.md").write_text(text)
    print(text)


def _figure(d1_t, d1_m, scope, group, organ, cut, plt) -> None:
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.6), constrained_layout=True)
    data = {"TCGA held-out": d1_t, "MET500 in scope": d1_m[scope == "in"],
            "cholangio": d1_m[group == "cholangio"], "bladder": d1_m[group == "bladder"],
            "melanoma": d1_m[group == "melanoma"], "other untrained": d1_m[scope == "other"]}
    labels = [f"{k} (n={len(v)})" for k, v in data.items()]
    bp = a1.boxplot(list(data.values())[::-1], orientation="horizontal", showfliers=False,
                    tick_labels=labels[::-1], patch_artist=True)
    colors = [PALETTE[0], PALETTE[1], PALETTE[2], PALETTE[2], PALETTE[2], PALETTE[3]][::-1]
    for patch, c in zip(bp["boxes"], colors, strict=True):
        patch.set(facecolor=c, alpha=0.6)
    a1.axvline(cut, color=GREY, ls="--", lw=1)
    a1.text(cut, 0.6, f" TCGA 95% cutoff {cut:.2f}", color=GREY, fontsize=8)
    a1.set(xlabel="Mahalanobis distance to nearest class centre (PCA-50)",
           title="H1: primaries vs metastases vs untrained")
    organs = list(frozen_inputs.ORGANS)
    pos = np.arange(len(organs))
    for k, (name, sel, c) in enumerate((("in scope", scope == "in", PALETTE[0]),
                                        ("all untrained", scope != "in", PALETTE[1]))):
        vals = [d1_m[sel & (organ == o)] for o in organs]
        b = a2.boxplot(vals, positions=pos + (k - 0.5) * 0.36, widths=0.32, showfliers=False,
                       patch_artist=True, manage_ticks=False)
        for patch in b["boxes"]:
            patch.set(facecolor=c, alpha=0.6)
        for x, v in zip(pos + (k - 0.5) * 0.36, vals, strict=True):
            a2.text(x, 1.0, f"n={len(v)}", ha="center", fontsize=7,
                    transform=a2.get_xaxis_transform(), va="bottom")
        a2.plot([], [], color=c, lw=6, alpha=0.6, label=name)
    a2.axhline(cut, color=GREY, ls="--", lw=1)
    a2.set_xticks(pos, [o.replace("_", " ") for o in organs])
    a2.set(ylabel="Distance to nearest class centre", title="H2: by biopsy organ (MET500)\n")
    a2.legend(frameon=False, fontsize=8, loc="lower right")
    fig.savefig(paths.REPORTS_DIR / "origin_exploratory_ood_diagnosis.png", dpi=150)
    plt.close(fig)


def _report(R: dict, started: datetime, seconds: float, t_load: float, t_cv: float) -> str:
    ls = R["h2_liver_score"]
    sv = R["h3_sv"]
    return f"""# EXPLORATORY: why the distance detector failed (diagnosis)

Status: exploratory, post hoc (designed after the frozen MET500 results; freeze {FROZEN_FREEZE_COMMIT[:7]} unchanged)

Generated {started:%Y-%m-%d %H:%M} UTC by `python -m tumor_evidence.exploratory.ood_diagnosis`
on te-dev ({seconds:.0f} s: load {t_load:.0f} s, TCGA 5-fold CV {t_cv:.0f} s). The four checks were
specified before the first run: they are listed in the plan file committed in `e4ea3d8`
(pushed 2026-12-02 10:55:55 EST; first run 15:56 UTC = 10:56 EST). Nothing is fit on MET500.

**Distance** = Mahalanobis distance to the nearest of the five TCGA class centres in PCA-50 of
the frozen RNA model's space (pooled Ledoit-Wolf covariance), exactly as in `ood.py`. MET500
cases are scored by the detector fit on all {R["n_tcga"]} TCGA primaries; TCGA cases by the
detector of the CV fold that held them out. CIs: 1,000 bootstrap resamples.

## H1. Primary -> metastasis shift

{_md(R["h1"])}

- In-scope metastases minus TCGA held-out primaries (median): **{_ci(R["h1_diff_in_tcga"])}**.
- Out of scope minus in scope: **{_ci(R["h1_diff_out_in"])}**; all untrained minus in scope:
  {_ci(R["h1_diff_un_in"])}.
- AUROC, TCGA held-out primaries vs MET500 in-scope metastases: distance
  **{_ci(R["h1_auc_dist"], ".3f")}**; confidence {_ci(R["h1_auc_conf"], ".3f")}.
  For comparison, out of scope vs in scope by distance: {_ci(R["h1_auc_out_in"], ".3f")}.
- Sensitivity (MET500 scored by the five CV-fold detectors, averaged, so both sides use
  detectors fit on 80% of TCGA): medians in scope {R["h1_fold"]["in"]:.2f}, out of scope
  {R["h1_fold"]["out"]:.2f}, other {R["h1_fold"]["other"]:.2f}.

## H2. Biopsy organ and normal-tissue admixture

Distance by biopsy organ (median, IQR):

{_md(R["h2_organ"])}

Untrained vs in scope within the same organ (both arms n >= {MIN_N_ORGAN}):

{_md(R["h2_within"])}

- In-scope liver minus in-scope other organs (median distance): {_ci(R["h2_liver_vs_rest"])}.
- Liver-tissue score (mean within-sample rank of {ls["n_liver_genes"]} pinned liver genes): median
  {ls["median liver score, in-scope liver biopsies"]:.3f} in in-scope liver biopsies vs
  {ls["median liver score, in-scope other organs"]:.3f} in other organs. Spearman rho with distance:
  all in scope (n={ls["n_in"]}) {_ci(ls["rho_all_in"])}; in-scope liver biopsies
  (n={ls["n_liver_in"]}) {_ci(ls["rho_liver_in"])}.

By RNA library:

{_md(R["h2_library"])}

- In scope, capture minus polyA (median distance): {_ci(R["h2_lib_diff"])}.

## H3. Which directions carry the shift

Space: the frozen model's standardised 5,000-gene space. The top-50 PCs (fit on TCGA) hold
{R["h3_var_share"]:.1%} of TCGA variance and {R["h3_dim_share"]:.1%} of the dimensions.

{_md(R["h3_share"])}

Cosine between the in-scope and out-of-scope shifts (MET500 minus TCGA, PCA-50, whitened by
the detector's covariance): **{R["h3_cos"]:.2f}** (1 = same direction).

Shift relative to class separation (same Mahalanobis units within each space):

{_md(R["h3_sep"])}

The ratio is the useful number: {sv["PCA-50 (the detector's space), TCGA all"]["ratio"]:.2f} in the
detector's PCA-50 space vs {sv["classifier logits (centred), TCGA held-out (CV fold models)"]["ratio"]:.2f} in the classifier's logit space
(held-out TCGA reference). Logit dimensions: 4 (5 centred logits), PCA: 50.

## H4. Nearest-class confusion

{_md(R["h4"])}

d1 = distance to the nearest class centre (the detector's score), d2 = to the 2nd nearest.

Nearest class by group (counts):

{_md(R["h4_ct"].reset_index())}

Untrained cases vs in-scope metastases of their modal nearest class:

{_md(R["h4_modal"])}

Descriptive only (not a candidate): AUROC of d1/d2 for out of scope vs in scope
{_ci(R["h4_ratio_auc"], ".3f")}.

![diagnosis](origin_exploratory_ood_diagnosis.png)

## Why it failed

{read_note("origin_exploratory_ood_diagnosis_why.md")}

## How to read this

- **Distance** measures how unusual a sample looks compared with the TCGA primaries the model
  was trained on, in the model's own gene space. A good untrained-cancer detector needs
  untrained cancers to be further away than in-scope metastases.
- **AUROC 0.5** means the score cannot tell the two groups apart; 1.0 means perfectly.
- **Shift share inside the top-50 PCs**: the detector only sees those 50 directions. A shift
  that falls outside them is invisible to it.
- **Shift / separation**: how far metastases move from their own class, in units of how far
  apart the classes are. Small in the classifier's logit space means the classifier is barely
  disturbed; large in PCA-50 means the distance score is.

## Limitations

- Exploratory and post hoc. These checks explain a result already seen; they are not a test.
- Small groups: bile duct 24, bladder 16, melanoma 13; organ-level comparisons are smaller.
- The liver score is the only normal-tissue admixture proxy (no pinned gene sets for lymph
  node, soft tissue or marrow), and it is a proxy, not a measured tumour purity.
- MET500 is scored by a detector fit on all TCGA, TCGA by fold detectors (fit on 80%); the
  sensitivity row in H1 checks this asymmetry.
- In-sample TCGA logits are more extreme than held-out ones; H3 reports both.
"""


if __name__ == "__main__":
    run()
