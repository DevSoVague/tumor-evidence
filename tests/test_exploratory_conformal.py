import numpy as np
import pytest

from tumor_evidence.exploratory.conformal import (
    aps_all_scores,
    conformal_quantile,
    covered,
    cross_conformal,
    prediction_sets,
    true_scores,
)


def softmax(z):
    z = z - z.max(axis=1, keepdims=True)
    e = np.exp(z)
    return e / e.sum(axis=1, keepdims=True)


def exchangeable(n, seed, k=5):
    """A calibrated-ish classifier on exchangeable synthetic data: labels drawn from proba."""
    rng = np.random.default_rng(seed)
    proba = softmax(rng.normal(0, 2.0, (n, k)))
    y = np.array([rng.choice(k, p=p) for p in proba])
    return proba, y, rng


def test_quantile_level_and_small_n():
    s = np.arange(1, 11, dtype=float)  # n = 10, ceil(11 * 0.9) / 10 = 1.0 -> max
    assert conformal_quantile(s, 0.1) == 10.0
    assert conformal_quantile(s[:5], 0.1) == float("inf")  # ceil(6 * 0.9) / 5 > 1


def test_aps_scores_are_cumulative_mass():
    p = np.array([[0.5, 0.3, 0.2]])
    s = aps_all_scores(p)
    assert s[0].tolist() == pytest.approx([0.5, 0.8, 1.0])
    s_rand = aps_all_scores(p, u=np.array([0.5]))
    assert s_rand[0].tolist() == pytest.approx([0.25, 0.65, 0.9])


@pytest.mark.parametrize("method", ["lac", "aps", "aps_rand"])
def test_split_conformal_coverage_close_to_target(method):
    covs = []
    for rep in range(30):
        proba, y, rng = exchangeable(1000, rep)
        u = rng.uniform(size=len(y)) if method == "aps_rand" else None
        cal, test = np.arange(500), np.arange(500, 1000)
        q = conformal_quantile(true_scores(method, proba[cal], y[cal],
                                           None if u is None else u[cal]), 0.1)
        sets = prediction_sets(method, proba[test], q, None if u is None else u[test])
        covs.append(covered(sets, y[test]).mean())
    mean_cov = float(np.mean(covs))
    assert 0.88 <= mean_cov <= 0.93  # ~ 1 - alpha (slightly above by construction)


def test_lac_sets_threshold_and_empty_sets():
    proba = np.array([[0.6, 0.3, 0.1], [0.34, 0.33, 0.33]])
    sets = prediction_sets("lac", proba, 0.5)  # keep p >= 0.5
    assert sets.tolist() == [[True, False, False], [False, False, False]]


def test_cross_conformal_coverage_and_extra_rows():
    proba, y, rng = exchangeable(1500, 99)
    fold = rng.permutation(np.arange(len(y)) % 5)
    extra = softmax(rng.normal(0, 2.0, (50, 5)))
    sets, ex_sets, qs = cross_conformal("lac", proba, y, fold,
                                        extra=(extra, np.arange(50) % 5, None))
    assert len(qs) == 5
    assert 0.87 <= covered(sets, y).mean() <= 0.94
    assert ex_sets.shape == (50, 5)
