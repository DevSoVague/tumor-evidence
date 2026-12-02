"""HER2 reveal benchmark: does revealing RNA or protein after DNA improve agreement with the
clinical HER2 result, and is choosing between them better than a fixed order?

Protocol (TCGA, 5-fold stratified CV, everything fit inside the training folds):
  1. Four logistic models, one per observed set: D, D+R, D+P, D+R+P.
  2. For each held-out tumor, an assay *choice* (R or P): among its 30 nearest training tumors
     by DNA, which model had the lower inner-CV log-loss.
  3. Policies, scored on out-of-fold predictions:
       fixed:     DNA only | always RNA | always protein | everything
       adaptive:  if |P(HER2+ | DNA) - 0.5| < w, reveal a first assay (RNA-first, protein-first,
                  or chosen); if still within w, reveal the other one too. Swept over w.
  4. Balanced accuracy vs. mean assays revealed, with bootstrap CIs.
CPTAC replay: refit on all TCGA, pick w on TCGA only, apply unchanged.

Outputs: reports/her2_benchmark.md, reports/her2_frontier.csv, reports/her2_calibration.csv,
         data/processed/her2_oof.parquet
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.neighbors import NearestNeighbors
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from tumor_evidence import paths
from tumor_evidence.her2 import audit
from tumor_evidence.her2.labels import NEGATIVE, POSITIVE, tcga_strict_label

SEED = 0
N_FOLDS = 5
K_NEIGHBORS = 30
N_BOOT = 1000
BANDS = (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5)
DNA = ["z_dna", "dna_call"]
FEATURE_SETS = {
    "D": DNA,
    "DR": [*DNA, "z_rna"],
    "DP": [*DNA, "z_protein"],
    "DRP": [*DNA, "z_rna", "z_protein"],
}
ASSAY_NAME = {"R": "RNA", "P": "protein"}


# ---------------------------------------------------------------- data + models


LABEL_SETS = ("original", "strict")


def prepare(df: pd.DataFrame, cohort: str, label_set: str = "original") -> pd.DataFrame:
    """Tumors with all three assays and a definite label under `label_set`.

    z-scores are computed over every tumor with all three assays, before label filtering, so
    the model inputs are identical across label sets. 'strict' only changes TCGA labels
    (CPTAC labels are already centrally reviewed).
    """
    g = df[(df["cohort"] == cohort) & df["complete"] & df["dna_call"].notna()].copy()
    for col in ("dna", "rna", "protein"):
        g[f"z_{col}"] = audit.robust_z(g[col])
    if label_set == "strict" and cohort == "tcga":
        g["her2_status"] = [
            tcga_strict_label(*row)
            for row in zip(g["ihc_status"], g["ihc_score"], g["fish_status"], g["fish_ratio"],
                           strict=True)
        ]
    g = g[g["her2_status"].isin([POSITIVE, NEGATIVE])]
    g["y"] = (g["her2_status"] == POSITIVE).astype(int)
    return g.reset_index(drop=True)


def new_model():
    return make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=1000))


def fit_all(train: pd.DataFrame) -> dict:
    return {k: new_model().fit(train[cols], train["y"]) for k, cols in FEATURE_SETS.items()}


def predict_all(models: dict, data: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame(
        {f"p_{k}": m.predict_proba(data[FEATURE_SETS[k]])[:, 1] for k, m in models.items()},
        index=data.index,
    )


def inner_oof(train: pd.DataFrame) -> pd.DataFrame:
    """Out-of-fold D+R and D+P probabilities inside a training set (for the assay choice)."""
    out = pd.DataFrame(index=train.index, columns=["p_DR", "p_DP"], dtype=float)
    skf = StratifiedKFold(N_FOLDS, shuffle=True, random_state=SEED + 1)
    for tr, te in skf.split(train, train["y"]):
        a, b = train.iloc[tr], train.iloc[te]
        for k in ("DR", "DP"):
            m = new_model().fit(a[FEATURE_SETS[k]], a["y"])
            out.loc[b.index, f"p_{k}"] = m.predict_proba(b[FEATURE_SETS[k]])[:, 1]
    return out


def choose_assay(train: pd.DataFrame, train_oof: pd.DataFrame, query: pd.DataFrame) -> np.ndarray:
    """For each query tumor: 'R' or 'P', whichever had lower log-loss on its DNA neighbors."""
    scaler = StandardScaler().fit(train[DNA])
    nn = NearestNeighbors(n_neighbors=min(K_NEIGHBORS, len(train))).fit(scaler.transform(train[DNA]))
    _, idx = nn.kneighbors(scaler.transform(query[DNA]))
    y = train["y"].to_numpy()
    loss = {}
    for k in ("DR", "DP"):
        p = np.clip(train_oof[f"p_{k}"].to_numpy(dtype=float), 1e-6, 1 - 1e-6)
        ll = -(y * np.log(p) + (1 - y) * np.log(1 - p))
        loss[k] = ll[idx].mean(axis=1)
    return np.where(loss["DR"] <= loss["DP"], "R", "P")


def cross_validated(g: pd.DataFrame) -> pd.DataFrame:
    """Out-of-fold probabilities for all four models plus the per-tumor assay choice."""
    rows = []
    skf = StratifiedKFold(N_FOLDS, shuffle=True, random_state=SEED)
    for fold, (tr, te) in enumerate(skf.split(g, g["y"])):
        train, test = g.iloc[tr], g.iloc[te]
        probs = predict_all(fit_all(train), test)
        probs["choice"] = choose_assay(train, inner_oof(train), test)
        probs["fold"] = fold
        rows.append(probs)
    return g.join(pd.concat(rows))


# ---------------------------------------------------------------- policies + metrics


def apply_policy(o: pd.DataFrame, strategy: str, band: float | None = None):
    """Return (predicted probability, assays revealed beyond DNA) per tumor."""
    if strategy == "DNA only":
        return o["p_D"].to_numpy(), np.zeros(len(o))
    if strategy == "always RNA":
        return o["p_DR"].to_numpy(), np.ones(len(o))
    if strategy == "always protein":
        return o["p_DP"].to_numpy(), np.ones(len(o))
    if strategy == "everything":
        return o["p_DRP"].to_numpy(), np.full(len(o), 2.0)

    first = {"RNA first": "R", "protein first": "P"}.get(strategy)
    first = np.full(len(o), first) if first else o["choice"].to_numpy()
    p_d = o["p_D"].to_numpy()
    p_first = np.where(first == "R", o["p_DR"], o["p_DP"])
    reveal1 = np.abs(p_d - 0.5) < band
    reveal2 = reveal1 & (np.abs(p_first - 0.5) < band)
    p = np.where(reveal2, o["p_DRP"], np.where(reveal1, p_first, p_d))
    return p, reveal1.astype(float) + reveal2.astype(float)


def balanced_accuracy(y: np.ndarray, pred: np.ndarray) -> float:
    pos, neg = y == 1, y == 0
    if not pos.any() or not neg.any():
        return np.nan
    return 0.5 * (pred[pos].mean() + (1 - pred[neg]).mean())


def score(y: np.ndarray, p: np.ndarray, cost: np.ndarray, rng) -> dict:
    pred = (p >= 0.5).astype(int)
    boots = []
    for _ in range(N_BOOT):
        i = rng.integers(0, len(y), len(y))
        boots.append(balanced_accuracy(y[i], pred[i]))
    lo, hi = np.nanpercentile(boots, [2.5, 97.5])
    return {
        "assays": cost.mean(),
        "bal_acc": balanced_accuracy(y, pred),
        "ci_lo": lo,
        "ci_hi": hi,
        "sens": pred[y == 1].mean() if (y == 1).any() else np.nan,
        "spec": 1 - pred[y == 0].mean() if (y == 0).any() else np.nan,
        "n": len(y),
        "n_pos": int(y.sum()),
    }


STRATEGIES = ("DNA only", "always RNA", "always protein", "everything")
ADAPTIVE = ("RNA first", "protein first", "choose")


def frontier(o: pd.DataFrame, subset: pd.Series | None = None, bands=BANDS) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    mask = np.ones(len(o), bool) if subset is None else subset.to_numpy()
    y = o["y"].to_numpy()[mask]
    rows = []
    for s in STRATEGIES:
        p, c = apply_policy(o, s)
        rows.append({"strategy": s, "band": np.nan, **score(y, p[mask], c[mask], rng)})
    for s in ADAPTIVE:
        for w in bands:
            p, c = apply_policy(o, s, w)
            rows.append({"strategy": f"adaptive: {s}", "band": w, **score(y, p[mask], c[mask], rng)})
    return pd.DataFrame(rows)


def model_quality(o: pd.DataFrame) -> pd.DataFrame:
    y = o["y"].to_numpy()
    rows = []
    for k in FEATURE_SETS:
        p = o[f"p_{k}"].to_numpy()
        rows.append({"model": k, "AUC": roc_auc_score(y, p), "Brier": brier_score_loss(y, p),
                     "ECE": expected_calibration_error(y, p)})
    return pd.DataFrame(rows).set_index("model")


def expected_calibration_error(y: np.ndarray, p: np.ndarray, bins: int = 10) -> float:
    edges = np.linspace(0, 1, bins + 1)
    which = np.clip(np.digitize(p, edges) - 1, 0, bins - 1)
    total = 0.0
    for b in range(bins):
        m = which == b
        if m.any():
            total += m.mean() * abs(p[m].mean() - y[m].mean())
    return total


def reliability(o: pd.DataFrame, bins: int = 10) -> pd.DataFrame:
    """Reliability-plot data: per model and probability bin, mean predicted vs observed rate."""
    rows = []
    edges = np.linspace(0, 1, bins + 1)
    y = o["y"].to_numpy()
    for k in FEATURE_SETS:
        p = o[f"p_{k}"].to_numpy()
        which = np.clip(np.digitize(p, edges) - 1, 0, bins - 1)
        for b in range(bins):
            m = which == b
            if m.any():
                rows.append({"model": k, "bin": b, "predicted": p[m].mean(),
                             "observed": y[m].mean(), "n": int(m.sum())})
    return pd.DataFrame(rows)


def pick_band(f: pd.DataFrame) -> float:
    """Smallest band where 'choose' is within 0.01 balanced accuracy of revealing everything."""
    target = f.loc[f["strategy"] == "everything", "bal_acc"].iloc[0] - 0.01
    ok = f[(f["strategy"] == "adaptive: choose") & (f["bal_acc"] >= target)]
    return float(ok["band"].min()) if len(ok) else float(BANDS[-1])


# ---------------------------------------------------------------- run


def evaluate(df: pd.DataFrame, label_set: str) -> dict:
    """Full benchmark for one label set: TCGA CV, subsets, band choice, CPTAC replay."""
    tcga = prepare(df, "tcga", label_set)
    oof = cross_validated(tcga)
    subsets = {
        "all usable tumors": None,
        "DNA-uncertain (0.2 < P(HER2+ | DNA) < 0.8)": oof["p_D"].between(0.2, 0.8),
        "HER2+ without amplification, plus all negatives": (
            (oof["y"] == 0) | (oof["dna_call"] < audit.AMPLIFIED)
        ),
        # Which clinical test decided the (original) label. FISH is a DNA test, so DNA has a
        # built-in advantage on FISH-decided labels.
        "label decided by IHC only": oof["her2_decided_by"] == "IHC",
        "label decided by FISH only": oof["her2_decided_by"] == "FISH",
        "label decided by IHC + FISH": oof["her2_decided_by"] == "IHC+FISH",
    }
    frontiers = {name: frontier(oof, mask) for name, mask in subsets.items()}
    band = pick_band(frontiers["all usable tumors"])

    # CPTAC replay: refit on all TCGA; assay choice uses TCGA's out-of-fold predictions.
    cptac = prepare(df, "cptac2020")
    replay = cptac.join(predict_all(fit_all(tcga), cptac))
    replay["choice"] = choose_assay(tcga, oof[["p_DR", "p_DP"]], cptac)
    return {
        "label_set": label_set,
        "oof": oof,
        "frontiers": frontiers,
        "band": band,
        "replay": replay,
        "replay_frontier": frontier(replay, bands=(band,)),
    }


def run() -> None:
    df = audit.load()
    results = [evaluate(df, label_set) for label_set in LABEL_SETS]

    pd.concat(
        [r["oof"].assign(split="tcga_cv", label_set=r["label_set"]) for r in results]
        + [r["replay"].assign(split="cptac_replay", label_set=r["label_set"]) for r in results]
    ).to_parquet(paths.processed_dir() / "her2_oof.parquet", index=False)
    pd.concat(
        [f.assign(subset=k, label_set=r["label_set"])
         for r in results for k, f in r["frontiers"].items()]
    ).to_csv(paths.REPORTS_DIR / "her2_frontier.csv", index=False)
    pd.concat(
        [reliability(r["oof"]).assign(label_set=r["label_set"]) for r in results]
    ).to_csv(paths.REPORTS_DIR / "her2_calibration.csv", index=False)

    text = report(results)
    (paths.REPORTS_DIR / "her2_benchmark.md").write_text(text)
    print(text)
    print(f"(saved to {paths.REPORTS_DIR / 'her2_benchmark.md'})")


def flipped_cases(replay: pd.DataFrame, band: float) -> pd.DataFrame:
    """CPTAC tumors where the chosen reveal changed the call to match the clinic."""
    p, cost = apply_policy(replay, "choose", band)
    r = replay.assign(p_final=p, revealed=cost)
    before = (r["p_D"] >= 0.5).astype(int)
    after = (r["p_final"] >= 0.5).astype(int)
    hit = (before != r["y"]) & (after == r["y"])
    cols = ["patient_id", "her2_status", "dna_call", "z_dna", "z_rna", "z_protein", "p_D",
            "choice", "revealed", "p_final"]
    return r.loc[hit, cols].assign(choice=lambda d: d["choice"].map(ASSAY_NAME))


def _frontier_table(f: pd.DataFrame, bands_shown=(0.1, 0.2, 0.3, 0.5)) -> str:
    keep = f["band"].isna() | f["band"].isin(bands_shown)
    t = f[keep].copy()
    t["balanced acc (95% CI)"] = t.apply(
        lambda r: f"{r.bal_acc:.3f} ({r.ci_lo:.3f}–{r.ci_hi:.3f})", axis=1
    )
    t = t[["strategy", "band", "assays", "balanced acc (95% CI)", "sens", "spec", "n", "n_pos"]]
    return audit.markdown_table(t.set_index("strategy"))


def summary(results: list[dict]) -> pd.DataFrame:
    rows = []
    for r in results:
        for split, frame, f in (("TCGA CV", r["oof"], r["frontiers"]["all usable tumors"]),
                                ("CPTAC replay", r["replay"], r["replay_frontier"])):
            y = frame["y"].to_numpy()
            bal = f.set_index("strategy")["bal_acc"]
            rows.append({
                "labels": r["label_set"],
                "data": split,
                "n": len(frame),
                "HER2+": int(y.sum()),
                "AUC DNA": roc_auc_score(y, frame["z_dna"]),
                "AUC RNA": roc_auc_score(y, frame["z_rna"]),
                "AUC protein": roc_auc_score(y, frame["z_protein"]),
                "BA DNA only": bal["DNA only"],
                "BA +RNA": bal["always RNA"],
                "BA +protein": bal["always protein"],
                "BA everything": bal["everything"],
            })
    return pd.DataFrame(rows).set_index("labels")


def report(results: list[dict]) -> str:
    parts = [
        "# HER2 reveal benchmark",
        (
            "TCGA BRCA, 5-fold stratified CV (seed 0), logistic regression on within-cohort robust "
            "z-scores. `assays` = mean assays revealed beyond DNA (0–2). Decision threshold 0.5. "
            f"CIs: {N_BOOT} bootstrap resamples of tumors. Adaptive policies reveal when "
            "|P(HER2+ | DNA) − 0.5| < band, and reveal the second assay if still inside the band. "
            "Label sets: **original** = `tcga_label` (IHC/FISH status); **strict** = "
            "`tcga_strict_label` (internally consistent IHC score, IHC status, FISH status and "
            "ratio; clinical fields only). CPTAC labels are the same in both."
        ),
        "## Summary",
        "AUC = single assay alone (z-score as the score). BA = balanced accuracy.",
        audit.markdown_table(summary(results)),
    ]
    for r in results:
        oof, band, replay = r["oof"], r["band"], r["replay"]
        parts += [f"# Labels: {r['label_set']}", "## Model quality (TCGA, out-of-fold)",
                  audit.markdown_table(model_quality(oof))]
        for name, f in r["frontiers"].items():
            parts += [f"## {name}", _frontier_table(f)]
        choice_counts = oof.loc[np.abs(oof["p_D"] - 0.5) < band, "choice"].map(ASSAY_NAME)
        flipped = flipped_cases(replay, band)
        parts += [
            "## CPTAC replay (external: mass-spec protein)",
            (
                f"Models refit on all TCGA; band {band} chosen on TCGA (smallest band where "
                "'choose' is within 0.01 of revealing everything). Nothing tuned on CPTAC. "
                "On TCGA at this band, the chosen first assay was: "
                f"{choice_counts.value_counts().to_dict()}."
            ),
            _frontier_table(r["replay_frontier"], bands_shown=(band,)),
            "### CPTAC tumors where the chosen reveal fixed the call",
            audit.markdown_table(flipped.set_index("patient_id")) if len(flipped)
            else "_None at this band._",
        ]
    return "\n\n".join(parts) + "\n"
