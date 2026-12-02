import numpy as np
import pytest

from tumor_evidence.origin.evaluate import (
    OriginModel,
    TemperatureScaler,
    answered_metrics,
    combine_late,
    expected_calibration_error,
    out_of_scope_confident_rate,
    paired_difference,
    patient_folds,
    rank_within_sample,
    risk_coverage,
    softmax,
    threshold_for_coverage,
    top_k_accuracy,
    top_variance_genes,
)


def synthetic(n_per_class=60, n_genes=50, k=3, seed=0, shift=0.0, scale=1.0):
    """k classes, each driving 5 genes up; optional per-sample offset/scale (pipeline shift)."""
    rng = np.random.default_rng(seed)
    y = np.repeat(np.arange(k), n_per_class)
    x = rng.normal(0, 1, (len(y), n_genes))
    for c in range(k):
        x[y == c, c * 5:(c + 1) * 5] += 3
    return x * scale + shift, y


def test_patient_folds_keep_patients_together():
    labels = np.array([0, 0, 1, 1, 0, 1, 0, 1, 0, 1] * 3)
    patients = np.repeat(np.arange(15), 2)
    for train, test in patient_folds(labels, patients, n_splits=3):
        assert not set(patients[train]) & set(patients[test])


def test_rank_within_sample_removes_offset_and_scale():
    x, _ = synthetic()
    assert np.allclose(rank_within_sample(x), rank_within_sample(x * 3 + 7))
    r = rank_within_sample(np.array([[1.0, 1.0, 5.0]]))
    assert np.allclose(r, [[0.5, 0.5, 1.0]])  # ties share the average rank


def test_top_variance_genes():
    x = np.zeros((10, 4))
    x[:, 2] = np.arange(10)
    x[:, 0] = np.arange(10) * 0.1
    assert top_variance_genes(x, 2).tolist() == [0, 2]


def test_model_learns_and_survives_pipeline_shift():
    x, y = synthetic(seed=0)
    x_shifted, y2 = synthetic(seed=1, shift=5.0, scale=2.0)
    model = OriginModel(n_genes=20).fit(x, y)
    p = model.predict_proba(x_shifted)
    assert p.shape == (len(y2), 3)
    assert np.allclose(p.sum(axis=1), 1)
    assert top_k_accuracy(y2, p, 1) > 0.9  # ranks make the shift irrelevant


def test_model_rejects_unmeasured():
    x, y = synthetic()
    x[0, 0] = np.nan
    with pytest.raises(ValueError, match="NaN"):
        OriginModel().fit(x, y)


def test_temperature_scaling_softens_overconfident_logits():
    rng = np.random.default_rng(0)
    y = rng.integers(0, 3, 500)
    logits = rng.normal(0, 1, (500, 3))
    logits[np.arange(500), y] += 1.0
    overconfident = logits * 10
    t = TemperatureScaler().fit(overconfident, y)
    assert t.temperature > 3
    assert expected_calibration_error(y, t.transform(overconfident)) < \
        expected_calibration_error(y, softmax(overconfident))


def test_top_k_and_late_fusion():
    p = np.array([[0.6, 0.3, 0.1], [0.2, 0.3, 0.5]])
    y = np.array([1, 2])
    assert top_k_accuracy(y, p, 1) == 0.5
    assert top_k_accuracy(y, p, 2) == 1.0
    fused = combine_late(p, p)
    assert np.allclose(fused, p)


def test_risk_coverage_and_threshold():
    proba = np.array([[0.9, 0.1], [0.8, 0.2], [0.6, 0.4], [0.55, 0.45]])
    y = np.array([0, 0, 1, 0])  # third case wrong
    rc = risk_coverage(y, proba)
    assert rc["coverage"].tolist() == [0.25, 0.5, 0.75, 1.0]
    assert np.allclose(rc["risk"], [0, 0, 1 / 3, 1 / 4])
    t = threshold_for_coverage(proba, 0.5)
    assert t == 0.8
    m = answered_metrics(y, proba, t)
    assert (m["coverage"], m["accuracy_answered"], m["n_answered"]) == (0.5, 1.0, 2)
    assert out_of_scope_confident_rate(np.array([[0.95, 0.05], [0.5, 0.5]]), t) == 0.5


def test_paired_difference():
    y = np.array([0, 1, 0, 1] * 25)
    good = np.eye(2)[y]
    bad = np.eye(2)[1 - y]
    est, lo, hi = paired_difference(y, good, bad, n_boot=200)
    assert est == 1.0 and lo == 1.0 and hi == 1.0


def test_summary_and_reliability_bins():
    from tumor_evidence.origin.evaluate import fmt_ci, macro_f1, reliability_bins, summary

    x, y = synthetic(seed=0)
    p = OriginModel(n_genes=20).fit(x, y).predict_proba(synthetic(seed=2)[0])
    s = summary(y, p, n_boot=50)
    assert s["n"] == len(y)
    est, lo, hi = s["top1"]
    assert lo <= est <= hi and est > 0.9
    assert s["top2"][0] >= est
    assert 0 <= s["ece"][0] <= 1 and 0 <= s["aurc"] <= 1
    assert macro_f1(y, p, 3) > 0.9
    conf, _acc, n = reliability_bins(y, p)
    assert n.sum() == len(y) and len(conf) == 10
    assert fmt_ci((0.5, 0.4, 0.6)) == "50.0% (40.0%–60.0%)"
    assert summary(np.array([], int), np.zeros((0, 3))) == {"n": 0}
