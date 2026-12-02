import math

import pytest

from tumor_evidence.cbioportal import read_clinical, read_matrix_rows


def write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text)
    return path


def test_clinical_skips_metadata_and_maps_na_spellings(tmp_path):
    path = write(
        tmp_path,
        "clin.txt",
        "#Patient Identifier\tHER2\n#desc\tdesc\n#STRING\tSTRING\n#1\t1\n"
        "PATIENT_ID\tIHC_HER2\nP1\tPositive\nP2\t[Not Available]\nP3\tNA\n",
    )
    df = read_clinical(path)
    assert list(df.columns) == ["PATIENT_ID", "IHC_HER2"]
    assert df["IHC_HER2"].tolist()[0] == "Positive"
    assert df["IHC_HER2"].isna().tolist() == [False, True, True]


def test_matrix_symbol_match_skips_entrez_column(tmp_path):
    path = write(
        tmp_path,
        "rna.txt",
        "Hugo_Symbol\tEntrez_Gene_Id\tS1\tS2\nGRB7\t2886\t1\t2\nERBB2\t2064\t5.5\tNA\n",
    )
    df = read_matrix_rows(path, ["ERBB2"])
    assert list(df.index) == ["S1", "S2"]
    assert df.loc["S1", "ERBB2"] == 5.5
    assert math.isnan(df.loc["S2", "ERBB2"])


def test_matrix_exact_match_picks_the_right_antibody(tmp_path):
    path = write(
        tmp_path,
        "rppa.txt",
        "Composite.Element.REF\tS1\nERBB2|HER2\t3.2\nERBB2|HER2_pY1248\t3.0\n",
    )
    assert read_matrix_rows(path, ["ERBB2|HER2"], match="exact").iloc[0, 0] == 3.2
    with pytest.raises(ValueError, match="more than one row"):
        read_matrix_rows(path, ["ERBB2"], match="symbol")


def test_matrix_missing_key_raises(tmp_path):
    path = write(tmp_path, "m.txt", "Hugo_Symbol\tS1\nGRB7\t1\n")
    with pytest.raises(KeyError):
        read_matrix_rows(path, ["ERBB2"])
