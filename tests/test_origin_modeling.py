import numpy as np
import pandas as pd
import pytest

from tumor_evidence.origin import sources
from tumor_evidence.origin.evaluate import OriginModel, rank_within_sample
from tumor_evidence.origin.liver import liver_specific
from tumor_evidence.origin.modeling import (
    CLASSES,
    TMB_Z,
    ModalityModel,
    dna_features,
    dump_bytes,
    floor_filtered_genes,
    fuse,
    label_index,
    sha256_list,
)

F = sources.FLOOR


def meta_for(ids, cohorts):
    return pd.DataFrame({"sample_id": ids, "cohort": cohorts}, index=ids)


def test_floor_filter_drops_genes_at_floor_in_either_cohort():
    ids = [f"t{i}" for i in range(20)] + [f"m{i}" for i in range(20)]
    meta = meta_for(ids, ["tcga"] * 20 + ["met500"] * 20)
    rna = pd.DataFrame(1.0, index=ids, columns=["ok", "tcga_floor", "met_floor", "half"])
    rna.loc[[f"t{i}" for i in range(20)], "tcga_floor"] = F
    rna.loc[[f"m{i}" for i in range(20)], "met_floor"] = F
    rna.loc[[f"t{i}" for i in range(10)], "half"] = F
    assert floor_filtered_genes(rna, meta) == ["ok", "half"]


def test_dna_features_standardize_tmb_within_cohort_and_keep_missing_out():
    meta = meta_for(["a", "b", "c", "d", "e"], ["tcga", "tcga", "met500", "met500", "met500"])
    dna = pd.DataFrame({"TP53": [1, 0, 1, 1, 0], "tmb_log10": [1.0, 3.0, 10.0, 20.0, 30.0]},
                       index=["a", "b", "c", "d", "e"], dtype=float)
    out = dna_features(dna.drop(index="e"), meta, ["TP53"])
    assert list(out.columns) == ["TP53", TMB_Z]
    assert np.allclose(out.loc[["a", "b"], TMB_Z], [-1, 1])
    assert np.allclose(out.loc[["c", "d"], TMB_Z], [-1, 1])  # not pooled with TCGA
    assert "e" not in out.index


def test_fuse_falls_back_to_the_available_modality():
    k = len(CLASSES)
    pr = np.full((3, k), 1 / k)
    pr[0, 0] = pr[2, 0] = 0.6
    pr[[0, 2], 1:] = 0.1
    pd_ = np.roll(pr, 1, axis=1)
    has_r = np.array([True, False, True])
    has_d = np.array([True, True, False])
    out = fuse(pr, pd_, has_r, has_d)
    assert np.allclose(out.sum(axis=1), 1)
    assert np.allclose(out[1], pd_[1]) and np.allclose(out[2], pr[2])
    assert not np.allclose(out[0], pr[0])


def test_label_index_rejects_out_of_scope():
    assert label_index(pd.Series(["breast", "sarcoma"])).tolist() == [0, CLASSES.index("sarcoma")]
    with pytest.raises(ValueError):
        label_index(pd.Series(["melanoma"]))


def test_prerank_equals_internal_rank_and_bundle_contributions():
    rng = np.random.default_rng(0)
    y = np.repeat(np.arange(3), 40)
    x = rng.normal(0, 1, (120, 30))
    for c in range(3):
        x[y == c, c * 4:(c + 1) * 4] += 3
    a = OriginModel(n_genes=10, rank=True).fit(x, y).predict_proba(x)
    b = OriginModel(n_genes=10, rank=False).fit(rank_within_sample(x), y).predict_proba(
        rank_within_sample(x))
    assert np.allclose(a, b)
    cols = [f"g{i}" for i in range(30)]
    df = pd.DataFrame(x, columns=cols)
    bundle = ModalityModel("rna", cols, OriginModel(n_genes=10, rank=True).fit(x, y))
    assert np.allclose(bundle.predict_proba(df[cols[::-1]]), a)  # column order handled
    contrib = bundle.contributions(df, a.argmax(axis=1))
    assert contrib.shape == (120, 10)
    with pytest.raises(KeyError):
        bundle.predict_proba(df.drop(columns="g0"))
    assert dump_bytes(bundle) == dump_bytes(bundle)
    assert sha256_list(["a", "b"]) != sha256_list(["b", "a"])


def test_liver_specific_rule():
    tissue = pd.Series(["lihc"] * 10 + ["brca"] * 10 + ["prad"] * 10 + ["chol"] * 10)
    values = pd.DataFrame(0.0, index=range(40), columns=["ALB", "ACTB", "LOW", "CHOLONLY"])
    values.loc[:9, "ALB"] = 10.0
    values["ACTB"] = 8.0
    values.loc[:9, "LOW"] = 2.0
    values.loc[30:, "ALB"] = 10.0  # CHOL normal is liver too: does not count as "other"
    out = liver_specific(values, tissue)
    assert list(out.index) == ["ALB"]
    assert out.loc["ALB", "margin"] == 10.0
