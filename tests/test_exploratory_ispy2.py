import gzip

import numpy as np
import pandas as pd
import pytest

from tumor_evidence.exploratory import ispy2

RPPA_MATRIX = """!Series_title\t"I-SPY2-990 RPPA"
!Sample_title\t"111111"\t"222222"\t"333333"\t"444444"
!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"\t"GSM4"
!Sample_characteristics_ch1\t"her2: 1"\t"her2: 0"\t"her2: 1"\t"her2: 0"
!Sample_characteristics_ch1\t"hr: 0"\t"hr: 1"\t"hr: 1"\t"hr: 0"
!Sample_characteristics_ch1\t"arm (short name): N"\t"arm (short name): Control"\t"arm (short name): N"\t"arm (short name): VC"
!Sample_platform_id\t"GPL28470"\t"GPL28470"\t"GPL28470"\t"GPL28470"
!series_matrix_table_begin
"ID_REF"\t"GSM1"\t"GSM2"\t"GSM3"\t"GSM4"
"A.RAF.S299"\t0.1\t0.2\t0.3\t0.4
"ERBB2.total"\t3.0\t-0.5\t2.0\t-0.4
"ERBB2.Y1248"\t1.0\t-0.3\t0.8\t-0.2
"ERBB2.Y877"\t0.5\t\t0.4\t-0.1
!series_matrix_table_end
"""

MRNA_MATRIX = """!Sample_title\t"ISPY2_111111"\t"ISPY2_222222"\t"ISPY2_333333"\t"ISPY2_444444"
!Sample_geo_accession\t"GSM9"\t"GSM8"\t"GSM7"\t"GSM6"
!Sample_characteristics_ch1\t"patient id: 111111"\t"patient id: 222222"\t"patient id: 333333"\t"patient id: 444444"
!Sample_characteristics_ch1\t"hr: 0"\t"hr: 1"\t"hr: 1"\t"hr: 0"
!Sample_characteristics_ch1\t"her2: 1"\t"her2: 0"\t"her2: 0"\t"her2: 0"
!series_matrix_table_begin
"ID_REF"
!series_matrix_table_end
"""

# Header has no name for the gene column; 444444 was arrayed twice (platform suffixes).
GENE_LEVEL = (
    "111111\t222222\t333333\t444444-GPL16233\t444444-GPL20078\t555555\n"
    "FAM174B\t10.0\t11.0\t9.0\t9.5\t9.7\t10.1\n"
    "ERBB2\t12.0\t8.0\t11.0\t8.4\t8.6\t9.0\n"
)


def _write(path, text):
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    return path


@pytest.fixture
def files(tmp_path):
    return (_write(tmp_path / "rppa.txt.gz", RPPA_MATRIX),
            _write(tmp_path / "mrna.txt.gz", MRNA_MATRIX),
            _write(tmp_path / "genes.txt.gz", GENE_LEVEL))


def test_series_matrix_samples_and_table(files):
    samples, table = ispy2.read_series_matrix(files[0])
    assert list(samples["title"]) == ["111111", "222222", "333333", "444444"]
    assert list(samples["her2"]) == ["1", "0", "1", "0"]
    assert list(samples["arm (short name)"])[1] == "Control"
    assert table.loc["ERBB2.total", "GSM1"] == 3.0
    assert np.isnan(table.loc["ERBB2.Y877", "GSM2"])
    _, empty = ispy2.read_series_matrix(files[1])
    assert empty is None


def test_gene_rows_strip_suffix_and_average_duplicates(files):
    rna = ispy2.read_gene_rows(files[2], ["ERBB2"])
    assert rna.loc["444444", "ERBB2"] == pytest.approx(8.5)
    assert rna.loc["111111", "ERBB2"] == 12.0
    assert len(rna) == 5
    with pytest.raises(ValueError):
        ispy2.read_gene_rows(files[2], ["NOT_A_GENE"])


def test_gene_rows_accept_header_with_gene_column(tmp_path):
    path = _write(tmp_path / "g.txt.gz", "gene\tA\tB\nERBB2\t1.0\t2.0\n")
    assert ispy2.read_gene_rows(path, ["ERBB2"])["ERBB2"].to_dict() == {"A": 1.0, "B": 2.0}


def test_build_table_joins_on_patient_and_drops_label_conflicts(files):
    rppa_samples, rppa = ispy2.read_series_matrix(files[0])
    mrna_samples, _ = ispy2.read_series_matrix(files[1])
    rna = ispy2.read_gene_rows(files[2], ["ERBB2"])
    t, counts = ispy2.build_table(rppa_samples, rppa, mrna_samples, rna)
    # 333333 is HER2+ in the RPPA release but HER2- in the mRNA release -> dropped.
    assert counts["label_disagreements"] == 1
    assert counts["all_three"] == 3 and counts["her2_positive"] == 1
    assert counts["rppa_patients"] == 4 and counts["mrna_patients"] == 5
    row = t.set_index("patient_id").loc["111111"]
    assert (row["y"], row["rna"], row["protein"]) == (1, 12.0, 3.0)
    assert t.set_index("patient_id").loc["444444", "rna"] == pytest.approx(8.5)
    assert {"p_Y1248", "p_Y877", "z_rna", "z_protein"} <= set(t.columns)


def test_paired_auc_difference_sign_and_cv_shapes():
    rng = np.random.default_rng(0)
    y = np.repeat([0, 1], 60)
    good = y + rng.normal(0, 0.3, len(y))
    weak = y + rng.normal(0, 3.0, len(y))
    est, lo, hi = ispy2.paired_auc_diff(y, weak, good, n_boot=200)
    assert est > 0 and lo > 0 and lo <= est <= hi
    t = pd.DataFrame({"y": y, "z_rna": weak, "z_protein": good})
    oof = ispy2.cross_validated(t)
    assert list(oof.columns) == list(ispy2.MODELS) and oof.notna().all().all()
    rows = ispy2.model_rows(y, oof)
    assert list(rows["model"]) == list(ispy2.MODELS)


def test_changed_calls_counts_fixed_and_broken():
    from tumor_evidence.exploratory.ispy2 import changed_calls
    y = [1, 1, 0, 0, 1]
    before = [0.4, 0.6, 0.6, 0.4, 0.7]   # calls: 0 1 1 0 1
    after = [0.6, 0.4, 0.4, 0.4, 0.7]    # calls: 1 0 0 0 1
    c = changed_calls(y, before, after)
    assert c == {"n": 5, "changed": 3, "fixed": 2, "broke": 1}
    assert changed_calls(y, before, after, [True, False, False, True, True])["changed"] == 1
