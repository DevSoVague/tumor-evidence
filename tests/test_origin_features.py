"""Day-6 feature tables: rank transform, DNA missing-vs-zero, sample selection, leakage
check and the streamed TOIL subset, on tiny fake inputs."""

import gzip

import numpy as np
import pandas as pd
import pytest

from tumor_evidence.origin import features, sources
from tumor_evidence.origin.classes import IN_SCOPE, OUT_OF_SCOPE, PROPOSAL, scope_of


def test_rank_transform_per_sample_with_ties_and_nan():
    x = pd.DataFrame(
        {"g1": [1.0, -9.9658, 5.0], "g2": [3.0, -9.9658, np.nan], "g3": [2.0, 4.0, 1.0],
         "g4": [0.0, -9.9658, 2.0]},
        index=["a", "b", "c"],
    )
    r = features.rank_transform(x)
    assert r.loc["a"].tolist() == pytest.approx([0.5, 1.0, 0.75, 0.25])
    # three tied floor values share rank 2 of 4
    assert r.loc["b"].tolist() == pytest.approx([0.5, 0.5, 1.0, 0.5])
    # NaN stays NaN and the row is ranked out of its 3 observed genes
    assert np.isnan(r.loc["c", "g2"])
    assert r.loc["c", ["g1", "g3", "g4"]].tolist() == pytest.approx([1.0, 1 / 3, 2 / 3])
    assert r.dtypes.eq(np.float32).all()
    # depends only on the sample itself: adding a sample does not change other rows
    r2 = features.rank_transform(x.iloc[:1])
    assert r2.loc["a"].tolist() == pytest.approx(r.loc["a"].tolist())


def test_mutation_features_missing_is_not_zero():
    calls = pd.DataFrame(
        {
            "sample_id": ["s1", "s1", "s1", "s1", "s2", "s3"],
            "gene": ["TP53", "TP53", "KRAS", "OTHER", "KRAS", "TP53"],
            "variant_class": ["Missense_Mutation", "Nonsense_Mutation", "Silent",
                              "Frame_Shift_Del", "Splice_Region", "Missense_Mutation"],
        }
    )
    out = features.mutation_features(calls, ["s1", "s2", "s4"], ["TP53", "KRAS"])
    assert list(out.index) == ["s1", "s2", "s4"]  # s3 not measured -> no row
    assert out.loc["s1", "TP53"] == 1 and out.loc["s1", "KRAS"] == 0  # Silent ignored
    assert out.loc["s2"].drop(features.TMB).sum() == 0  # Splice_Region not a used class
    assert out.loc["s4"].drop(features.TMB).sum() == 0  # measured, no calls -> zeros
    # TMB counts every non-silent call (3 for s1, any gene), log10(1 + n)
    assert out.loc["s1", features.TMB] == pytest.approx(np.log10(4))
    assert out.loc["s4", features.TMB] == 0
    assert out["TP53"].dtype == np.int8


def test_one_per_patient_prefers_rna_and_dna():
    df = pd.DataFrame(
        {
            "sample_id": ["P1-01A", "P1-01B", "P2-01"],
            "patient_id": ["P1", "P1", "P2"],
            "has_rna": [True, True, False],
            "dna_measured": [False, True, True],
        }
    )
    kept, dup = features.one_per_patient(df)
    assert kept["sample_id"].tolist() == ["P1-01B", "P2-01"]
    assert dup.tolist() == [True, False, False]


def test_scope_split_matches_approved_classes():
    assert set(IN_SCOPE) == set(PROPOSAL.in_scope)
    assert set(OUT_OF_SCOPE) == set(PROPOSAL.out_of_scope)
    assert scope_of("breast") == "in" and scope_of("melanoma") == "out"
    assert scope_of("colorectal") == "other" and scope_of("other") == "other"


def _tcga_raw():
    return pd.DataFrame(
        {
            "study": ["brca", "brca", "brca", "luad", "blca"],
            "sample_id": ["TCGA-A-1-01", "TCGA-A-2-01", "TCGA-A-3-06", "TCGA-B-1-01", "TCGA-C-1-01"],
            "patient_id": ["TCGA-A-1", "TCGA-A-2", "TCGA-A-3", "TCGA-B-1", "TCGA-C-1"],
            "oncotree": ["IDC", "ILC", "IDC", "LUAD", "BLCA"],
            "cancer_type_detailed": ["x"] * 5,
            "sample_type": ["Primary", "Primary", "Metastasis", "Primary", "Primary"],
            "has_rna": [True, False, True, True, True],
            "has_mutations": [False, False, True, True, True],
        }
    )


def test_tcga_table_filters_and_counts():
    meta, excl = features.tcga_table(_tcga_raw())
    assert meta["sample_id"].tolist() == ["TCGA-A-1-01", "TCGA-B-1-01"]  # no BLCA, no 06
    assert meta.set_index("sample_id").loc["TCGA-B-1-01", "label"] == "lung_nsclc"
    assert (meta["scope"] == "in").all()
    b = excl.loc["breast"]
    assert b["cBioPortal samples"] == 3 and b["- not primary (type 01)"] == 1
    assert b["- neither"] == 1 and b["kept"] == 1 and b["RNA"] == 1 and b["DNA"] == 0


def test_met500_table_scope_and_dna_measured():
    pat = pd.DataFrame(
        {
            "patient_id": ["P1", "P2", "P3"],
            "dna_sample_id": ["P1", "P2", "P3"],
            "group": ["breast", "melanoma", "colorectal"],
            "oncotree": ["IDC", "SKCM", "COAD"],
            "cancer_type_detailed": ["a", "b", "c"],
            "tcga_like": [True, True, True],
            "biopsy_site": ["liver", "skin", "lung"],
            "library": ["polyA", None, "capture"],
            "run_id": ["P1-poly-X", None, "P3-capt-X"],
            "libraries_available": ["polyA+capture", None, "capture"],
            "has_rna": [True, False, True],
            "has_mutations": [True, True, True],
        }
    )
    meta, excl = features.met500_table(pat, {"P1", "P2"})
    m = meta.set_index("sample_id")
    assert m["scope"].tolist() == ["in", "out", "other"]
    assert m["label"].isna().tolist() == [False, True, True]  # only in-scope has a label
    assert m["dna_measured"].tolist() == [True, True, False]  # P3 absent from the MAF
    assert excl.loc["breast", "RNA + DNA polyA"] == 1


def test_leakage_problems_flags_metadata_names_and_values():
    meta = pd.DataFrame({"sample_id": ["S1"], "oncotree": ["ATM"], "biopsy_site": ["liver"]})
    allowed = {"ENSG00000000001.1", "TP53", "ATM", "biopsy_site", "site_x"}
    assert features.leakage_problems(["ENSG00000000001.1", "TP53"], allowed, meta) == ([], [])
    bad, coinc = features.leakage_problems(
        ["ATM", "liver", "biopsy_site", "site_x", "S1", "XYZ"], allowed, meta
    )
    # ATM is a pinned gene that happens to equal an OncoTree code: noted, not a failure
    assert coinc == ["ATM"]
    flagged = {p.split(":")[0] for p in bad}
    assert flagged == {"liver", "biopsy_site", "site_x", "S1", "XYZ"}


def test_floor_imbalance_counts_one_sided_floor_genes():
    a = pd.Series({"g1": 0.99, "g2": 0.99, "g3": 0.1, "g4": 0.97})
    b = pd.Series({"g1": 0.99, "g2": 0.2, "g3": 0.98, "g4": 0.9})
    out = features.floor_imbalance(a, b)
    assert out["a_only"] == ["g2", "g4"] and out["a_only_strong"] == ["g2"]
    assert out["b_only"] == ["g3"] and out["b_only_strong"] == ["g3"]


def test_read_toil_subset_streams_rows_and_columns(tmp_path):
    text = (
        "sample\tS1\tS2\tS3\n"
        "ENSG1.1\t1\t2\t3\n"
        "ENSG2.1\t4\t5\t6\n"
        "ENSG3.1\t7\t8\t9\n"
    )
    path = tmp_path / "toil.gz"
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    out = features.read_toil_subset(path, ["S3", "S1"], ["ENSG3.1", "ENSG1.1"], chunksize=1)
    assert out.index.tolist() == ["S3", "S1"] and out.columns.tolist() == ["ENSG3.1", "ENSG1.1"]
    assert out.loc["S3"].tolist() == [9, 3] and out.dtypes.eq(np.float32).all()
    with pytest.raises(KeyError):
        features.read_toil_subset(path, ["S9"], ["ENSG1.1"])
    with pytest.raises(KeyError):
        features.read_toil_subset(path, ["S1"], ["ENSG9.1"])


def test_call_readers_drop_duplicate_variants(tmp_path):
    mc3 = (
        "sample\tchr\tstart\tend\treference\talt\tgene\teffect\n"
        "T-1\t1\t5\t5\tC\tT\tTP53\tMissense_Mutation\n"
        "T-1\t1\t5\t5\tC\tT\tTP53\tMissense_Mutation\n"
    )
    path = tmp_path / "mc3.gz"
    with gzip.open(path, "wt") as fh:
        fh.write(mc3)
    calls = sources.read_mc3_calls(path)
    assert calls.to_dict("records") == [
        {"sample_id": "T-1", "gene": "TP53", "variant_class": "Missense_Mutation"}
    ]
    assert calls.attrs["duplicates_dropped"] == 1


def test_driver_list_is_pinned_and_unique():
    genes = features.read_driver_genes()
    assert len(genes) == 299 and "TP53" in genes and "KRAS" in genes
