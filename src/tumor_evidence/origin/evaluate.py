"""Evaluation toolkit for tissue of origin (days 7-9). Pure functions, no I/O.

Everything that learns from data (gene choice, scaling, model, calibration) is fit inside
training folds. MET500 is only ever passed to `predict`-style functions, never to `fit`.

    folds = patient_folds(labels, patients, n_splits=5)
    for train, test in folds:
        model = OriginModel(n_genes=2000).fit(X[train], y[train])
        proba = model.predict_proba(X[test])
    curve = risk_coverage(y, proba)
    threshold = threshold_for_coverage(proba_tcga, 0.8)   # chosen on TCGA only
    decision = defer(proba_met500, threshold)             # applied frozen to MET500
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import minimize_scalar
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

# ---------------------------------------------------------------- splits


def patient_folds(labels, patients, n_splits: int = 5, seed: int = 0):
    """Stratified folds that never put one patient on both sides."""
    labels, patients = np.asarray(labels), np.asarray(patients)
    sgkf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    return list(sgkf.split(np.zeros(len(labels)), labels, groups=patients))


# ---------------------------------------------------------------- features


def rank_within_sample(x: np.ndarray) -> np.ndarray:
    """Per-sample (row) ranks scaled to (0, 1]; ties share their average rank.

    Removes per-sample scale and pipeline offsets, keeping only each gene's relative position.
    """
    from scipy.stats import rankdata

    x = np.asarray(x, dtype=float)
    return rankdata(x, axis=1, method="average") / x.shape[1]


def top_variance_genes(x: np.ndarray, n: int) -> np.ndarray:
    """Column indices of the n highest-variance columns (fit on training rows only)."""
    var = np.nanvar(x, axis=0)
    n = min(n, x.shape[1])
    return np.sort(np.argpartition(-var, n - 1)[:n])


# ---------------------------------------------------------------- calibration


@dataclass
class TemperatureScaler:
    """Single-parameter calibration of multiclass logits (Guo et al., 2017)."""

    temperature: float = 1.0

    def fit(self, logits: np.ndarray, y: np.ndarray) -> TemperatureScaler:
        logits, y = np.asarray(logits, float), np.asarray(y)

        def nll(log_t: float) -> float:
            p = softmax(logits / np.exp(log_t))
            return -np.mean(np.log(np.clip(p[np.arange(len(y)), y], 1e-12, 1)))

        res = minimize_scalar(nll, bounds=(-3, 3), method="bounded")
        self.temperature = float(np.exp(res.x))
        return self

    def transform(self, logits: np.ndarray) -> np.ndarray:
        return softmax(np.asarray(logits, float) / self.temperature)


def softmax(z: np.ndarray) -> np.ndarray:
    z = z - z.max(axis=1, keepdims=True)
    e = np.exp(z)
    return e / e.sum(axis=1, keepdims=True)


# ---------------------------------------------------------------- model


@dataclass
class OriginModel:
    """Rank (optional) -> top-variance genes -> standardize -> multinomial logistic regression
    -> temperature scaling on an inner hold-out. Every step is fit on training rows only.

    Labels must be integer class indices 0..K-1. NaN columns (unmeasured) are not allowed:
    pass only samples with the modality measured.
    """

    n_genes: int | None = 2000
    rank: bool = True
    C: float = 0.1
    calibrate: bool = True
    calib_fraction: float = 0.2
    seed: int = 0
    genes_: np.ndarray | None = field(default=None, init=False)
    scaler_: StandardScaler | None = field(default=None, init=False)
    clf_: LogisticRegression | None = field(default=None, init=False)
    temp_: TemperatureScaler | None = field(default=None, init=False)

    def _prep(self, x: np.ndarray) -> np.ndarray:
        x = np.asarray(x, float)
        if np.isnan(x).any():
            raise ValueError("NaN in features: drop samples without this modality first")
        return rank_within_sample(x) if self.rank else x

    def fit(self, x: np.ndarray, y: np.ndarray) -> OriginModel:
        y = np.asarray(y)
        x = self._prep(x)
        rng = np.random.default_rng(self.seed)
        calib = np.zeros(len(y), bool)
        if self.calibrate:
            for k in np.unique(y):  # stratified inner hold-out for the temperature
                idx = np.flatnonzero(y == k)
                take = max(1, round(self.calib_fraction * len(idx))) if len(idx) > 1 else 0
                calib[rng.choice(idx, take, replace=False)] = True
        fit_rows = ~calib
        self.genes_ = (np.arange(x.shape[1]) if self.n_genes is None
                       else top_variance_genes(x[fit_rows], self.n_genes))
        xs = x[:, self.genes_]
        self.scaler_ = StandardScaler().fit(xs[fit_rows])
        self.clf_ = LogisticRegression(C=self.C, max_iter=5000).fit(
            self.scaler_.transform(xs[fit_rows]), y[fit_rows]
        )
        if self.calibrate and calib.any():
            self.temp_ = TemperatureScaler().fit(self._logits_from(xs[calib]), y[calib])
        return self

    def _logits_from(self, xs: np.ndarray) -> np.ndarray:
        return self.clf_.decision_function(self.scaler_.transform(xs))

    def predict_proba(self, x: np.ndarray) -> np.ndarray:
        logits = self._logits_from(self._prep(x)[:, self.genes_])
        return self.temp_.transform(logits) if self.temp_ else softmax(logits)


def combine_late(*probas: np.ndarray) -> np.ndarray:
    """Late fusion: geometric mean of calibrated class probabilities, renormalized."""
    logp = np.mean([np.log(np.clip(p, 1e-12, 1)) for p in probas], axis=0)
    return softmax(logp)


# ---------------------------------------------------------------- metrics


def top_k_accuracy(y: np.ndarray, proba: np.ndarray, k: int = 1) -> float:
    top = np.argsort(-proba, axis=1)[:, :k]
    return float(np.mean([yi in row for yi, row in zip(np.asarray(y), top, strict=True)]))


def expected_calibration_error(y: np.ndarray, proba: np.ndarray, bins: int = 10) -> float:
    """Top-label ECE: |confidence - accuracy| weighted over confidence bins."""
    conf = proba.max(axis=1)
    correct = proba.argmax(axis=1) == np.asarray(y)
    which = np.clip((conf * bins).astype(int), 0, bins - 1)
    return float(sum(abs(conf[which == b].mean() - correct[which == b].mean()) * np.mean(which == b)
                     for b in range(bins) if np.any(which == b)))


def risk_coverage(y: np.ndarray, proba: np.ndarray) -> dict[str, np.ndarray]:
    """Answer the most confident cases first; error among answered cases at each coverage."""
    conf = proba.max(axis=1)
    order = np.argsort(-conf, kind="stable")
    wrong = (proba.argmax(axis=1) != np.asarray(y))[order]
    n = np.arange(1, len(order) + 1)
    return {"coverage": n / len(order), "risk": np.cumsum(wrong) / n, "threshold": conf[order]}


def aurc(y: np.ndarray, proba: np.ndarray) -> float:
    """Area under the risk-coverage curve (lower is better)."""
    rc = risk_coverage(y, proba)
    return float(np.mean(rc["risk"]))


def threshold_for_coverage(proba: np.ndarray, coverage: float) -> float:
    """Confidence cutoff that answers `coverage` of these cases. Choose on TCGA only."""
    if not 0 < coverage <= 1:
        raise ValueError("coverage must be in (0, 1]")
    conf = np.sort(proba.max(axis=1))[::-1]
    return float(conf[max(0, int(np.ceil(coverage * len(conf))) - 1)])


def defer(proba: np.ndarray, threshold: float) -> np.ndarray:
    """True where the case is deferred to review (confidence below the frozen cutoff)."""
    return proba.max(axis=1) < threshold


def answered_metrics(y: np.ndarray, proba: np.ndarray, threshold: float) -> dict[str, float]:
    """Coverage actually achieved and accuracy among answered cases, at a frozen cutoff."""
    deferred = defer(proba, threshold)
    answered = ~deferred
    acc = (proba[answered].argmax(axis=1) == np.asarray(y)[answered]).mean() if answered.any() \
        else np.nan
    return {"coverage": float(answered.mean()), "accuracy_answered": float(acc),
            "n_answered": int(answered.sum()), "n": len(deferred)}


def out_of_scope_confident_rate(proba_oos: np.ndarray, threshold: float) -> float:
    """Fraction of out-of-scope cases the model answers (confidently assigns a known class)."""
    return float((~defer(proba_oos, threshold)).mean()) if len(proba_oos) else np.nan


# ---------------------------------------------------------------- uncertainty


def bootstrap_ci(stat, *arrays, n_boot: int = 1000, seed: int = 0, alpha: float = 0.05):
    """Percentile CI of stat(*arrays) over case resamples. Returns (estimate, lo, hi)."""
    arrays = [np.asarray(a) for a in arrays]
    n = len(arrays[0])
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        i = rng.integers(0, n, n)
        boots.append(stat(*[a[i] for a in arrays]))
    lo, hi = np.nanpercentile(boots, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return float(stat(*arrays)), float(lo), float(hi)


def paired_difference(y, proba_a, proba_b, n_boot: int = 1000, seed: int = 0):
    """Top-1 accuracy of A minus B on the same cases, with a paired bootstrap CI."""
    y = np.asarray(y)
    correct_a = proba_a.argmax(axis=1) == y
    correct_b = proba_b.argmax(axis=1) == y
    return bootstrap_ci(lambda a, b: float(a.mean() - b.mean()), correct_a, correct_b,
                        n_boot=n_boot, seed=seed)


# ---------------------------------------------------------------- summaries


def reliability_bins(y: np.ndarray, proba: np.ndarray, bins: int = 10):
    """(mean confidence, accuracy, n) per equal-width top-class confidence bin."""
    conf = proba.max(axis=1)
    correct = proba.argmax(axis=1) == np.asarray(y)
    which = np.clip((conf * bins).astype(int), 0, bins - 1)
    n = np.bincount(which, minlength=bins)
    mean_conf = np.array([conf[which == b].mean() if n[b] else np.nan for b in range(bins)])
    acc = np.array([correct[which == b].mean() if n[b] else np.nan for b in range(bins)])
    return mean_conf, acc, n


def macro_f1(y: np.ndarray, proba: np.ndarray, n_classes: int | None = None) -> float:
    from sklearn.metrics import f1_score

    labels = None if n_classes is None else list(range(n_classes))
    return float(f1_score(np.asarray(y), proba.argmax(axis=1), labels=labels, average="macro",
                          zero_division=0))


def summary(y: np.ndarray, proba: np.ndarray, n_boot: int = 1000, seed: int = 0) -> dict:
    """Top-1 / top-2 accuracy with bootstrap CIs, macro-F1, ECE (with CI), AURC, n."""
    y = np.asarray(y)
    if len(y) == 0:
        return {"n": 0}
    top2 = np.argsort(-proba, axis=1)[:, :2]
    c1 = proba.argmax(axis=1) == y
    c2 = (top2 == y[:, None]).any(axis=1)
    mean = lambda a: float(a.mean())
    return {
        "n": len(y),
        "top1": bootstrap_ci(mean, c1, n_boot=n_boot, seed=seed),
        "top2": bootstrap_ci(mean, c2, n_boot=n_boot, seed=seed),
        "macro_f1": macro_f1(y, proba, proba.shape[1]),
        "ece": bootstrap_ci(expected_calibration_error, y, proba, n_boot=n_boot, seed=seed),
        "aurc": aurc(y, proba),
    }


def fmt_ci(t, pct: bool = True) -> str:
    """(est, lo, hi) -> '81.0% (78.2%–84.1%)' or '0.810 (0.782–0.841)'."""
    est, lo, hi = t
    if np.isnan(est):
        return "-"
    if pct:
        return f"{est:.1%} ({lo:.1%}–{hi:.1%})"
    return f"{est:.3f} ({lo:.3f}–{hi:.3f})"
