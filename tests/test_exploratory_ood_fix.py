import numpy as np
import pytest

from tumor_evidence.exploratory.frozen_inputs import met_folds
from tumor_evidence.exploratory.ood_diagnosis import (
    centred_logits,
    nearest_two,
    shift_vs_separation,
    subspace_share,
)
from tumor_evidence.exploratory.ood_fix import (
    ClassGaussians,
    RelativeMahalanobis,
    cross_fit_metastasis_distance,
    energy_score,
    knn_score,
    l2_normalise,
    mahalanobis_sq,
    max_logit_score,
)


def clusters(seed=0, n=150, dims=30, k=3, spread=6.0):
    rng = np.random.default_rng(seed)
    centres = rng.normal(0, spread, (k, dims))
    y = np.repeat(np.arange(k), n)
    return centres[y] + rng.normal(0, 1, (len(y), dims)), y, centres, rng


def test_mahalanobis_sq_identity_is_squared_euclidean():
    p = np.array([[0.0, 0.0], [3.0, 4.0]])
    d2 = mahalanobis_sq(p, np.array([[0.0, 0.0]]), np.eye(2))
    assert d2[:, 0] == pytest.approx([0.0, 25.0])


def test_rmd_cancels_a_shared_shift_better_than_plain_distance():
    x, y, centres, rng = clusters()
    rmd = RelativeMahalanobis.fit(x, y, n_pcs=10)
    inside = centres[0] + rng.normal(0, 1, (80, 30))
    far = rng.normal(0, 1, (80, 30)) + 40
    s_in, s_far = rmd.score(inside), rmd.score(far)
    assert np.median(s_far) > np.median(s_in)
    # RMD of a training-like point is far below its plain squared distance (background removed)
    plain = mahalanobis_sq(rmd.detector.pca.transform(inside), rmd.detector.means,
                           rmd.detector.precision).min(axis=1)
    assert np.all(s_in < plain)


def test_max_logit_and_energy_are_higher_for_flat_logits():
    confident = np.array([[10.0, 0.0, 0.0]])
    flat = np.array([[0.5, 0.4, 0.3]])
    assert max_logit_score(flat)[0] > max_logit_score(confident)[0]
    assert energy_score(flat)[0] > energy_score(confident)[0]
    # energy = -logsumexp
    z = np.array([[1.0, 2.0, 3.0]])
    assert energy_score(z)[0] == pytest.approx(-np.log(np.exp(z).sum()))
    assert energy_score(z, temperature=2.0)[0] == pytest.approx(
        -2.0 * np.log(np.exp(z / 2.0).sum()))


def test_knn_kth_distance_and_normalisation():
    ref = np.array([[1.0, 0.0], [2.0, 0.0], [0.0, 1.0], [0.0, 3.0]])
    assert np.allclose(np.linalg.norm(l2_normalise(ref), axis=1), 1)
    q = np.array([[5.0, 0.0]])
    # after normalisation two refs coincide with q (distance 0) and two are at sqrt(2)
    assert knn_score(ref, q, k=2)[0] == pytest.approx(0.0)
    assert knn_score(ref, q, k=3)[0] == pytest.approx(np.sqrt(2))
    x, _, centres, rng = clusters(seed=2)
    inside = centres[1] + rng.normal(0, 1, (40, 30))
    far = rng.normal(0, 6, (40, 30))
    assert np.median(knn_score(x, far, 10)) > np.median(knn_score(x, inside, 10))


def test_cross_fit_never_uses_untrained_and_scores_everything():
    x, y, _, rng = clusters(seed=3, dims=8)
    fold_in, fold_un = met_folds(y, np.arange(len(y)), 60, n_folds=5)
    assert set(np.unique(fold_in)) == set(range(5))
    assert np.bincount(fold_un).tolist() == [12] * 5
    un = rng.normal(0, 1, (60, 8)) + 30
    s_in, s_un = cross_fit_metastasis_distance(x, y, fold_in, un, fold_un)
    assert not np.isnan(s_in).any() and not np.isnan(s_un).any()
    assert s_un.min() > np.percentile(s_in, 99)
    # changing untrained rows must not change in-scope scores (they are never fit on)
    s_in2, _ = cross_fit_metastasis_distance(x, y, fold_in, un * 0 - 50, fold_un)
    assert np.allclose(s_in, s_in2)


def test_class_gaussians_nearest_zero_at_centre():
    x, y, _, _ = clusters(seed=4, dims=5)
    g = ClassGaussians.fit(x, y)
    assert g.nearest(g.means).max() < 1e-6


def test_diagnosis_helpers():
    d2 = np.array([[4.0, 1.0, 9.0], [0.0, 16.0, 25.0]])
    d1, d2nd, near, second = nearest_two(d2)
    assert d1.tolist() == [1.0, 0.0] and d2nd.tolist() == [2.0, 4.0]
    assert near.tolist() == [1, 0] and second.tolist() == [0, 1]
    comps = np.array([[1.0, 0.0, 0.0]])
    assert subspace_share(np.array([3.0, 4.0, 0.0]), comps) == pytest.approx(9 / 25)
    c = centred_logits(np.array([[1.0, 2.0, 3.0]]))
    assert c.shape == (1, 2) and c[0].tolist() == pytest.approx([-1.0, 0.0])
    x, y, _, _ = clusters(seed=5, dims=6)
    same = shift_vs_separation(x, y, x, y)
    assert same["shift"] == pytest.approx(0.0, abs=1e-9) and same["separation"] > 1
    moved = shift_vs_separation(x, y, x + 3.0, y)
    assert moved["ratio"] > same["ratio"]
