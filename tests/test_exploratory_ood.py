import numpy as np
import pytest

from tumor_evidence.exploratory.ood import Detector, auroc_ci, tpr_at_fpr


def clusters(seed=0, n=120, dims=30, k=3):
    rng = np.random.default_rng(seed)
    centres = rng.normal(0, 6, (k, dims))
    y = np.repeat(np.arange(k), n)
    return centres[y] + rng.normal(0, 1, (len(y), dims)), y, centres, rng


def test_detector_scores_far_samples_higher():
    x, y, centres, rng = clusters()
    det = Detector.fit(x, y, n_pcs=10)
    inside = centres[1] + rng.normal(0, 1, (60, 30))
    far = rng.normal(0, 6, (60, 30)) + 25  # a cluster nowhere near the training classes
    d_in, d_far = det.distance(inside), det.distance(far)
    assert d_far.min() > d_in.max()
    assert np.all(d_in >= 0)


def test_detector_distance_is_zero_ish_at_class_centre():
    x, y, _, _ = clusters(seed=1)
    det = Detector.fit(x, y, n_pcs=10)
    centre_like = np.vstack([x[y == c].mean(axis=0) for c in range(3)])
    assert det.distance(centre_like).max() < 1.0


def test_auroc_and_tpr_at_fpr():
    is_out = np.array([0] * 50 + [1] * 50)
    perfect = np.array([0.0] * 50 + [1.0] * 50)
    est, lo, hi = auroc_ci(is_out, perfect, n_boot=100)
    assert est == 1.0 and lo == 1.0 and hi == 1.0
    assert tpr_at_fpr(is_out, perfect, 0.2) == 1.0
    chance = np.tile([0.0, 1.0], 50)
    assert tpr_at_fpr(is_out, chance, 0.2) == pytest.approx(0.0, abs=0.5)
