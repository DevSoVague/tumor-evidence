"""End-to-end build on a tiny fake study whose files order their sample columns differently,
as the real cBioPortal files do."""

from tumor_evidence.her2.build import Assay, Cohort, _tcga_labels, build_cohort

META = "#a\tb\n#a\tb\n#STRING\tSTRING\n#1\t1\n"


def test_build_cohort_joins_on_sample_id_not_position(tmp_path):
    files = {
        "cn.txt": "Hugo_Symbol\tT-1-01\tT-2-01\tT-3-06\nERBB2\t2.5\t0.1\t9\n",
        "call.txt": "Hugo_Symbol\tT-2-01\tT-1-01\nERBB2\t0\t2\n",
        "rna.txt": "Hugo_Symbol\tEntrez_Gene_Id\tT-2-01\tT-1-01\nERBB2\t2064\t7\t1023\n",
        "rppa.txt": "Composite.Element.REF\tT-1-01\nERBB2|HER2\t3.1\nERBB2|HER2_pY1248\t2.9\n",
        "data_clinical_sample.txt": META
        + "PATIENT_ID\tSAMPLE_ID\nT-1\tT-1-01\nT-2\tT-2-01\nT-3\tT-3-06\n",
        "data_clinical_patient.txt": META
        + "PATIENT_ID\tIHC_HER2\tHER2_IHC_SCORE\tHER2_FISH_STATUS\tHER2_CENT17_RATIO\n"
        + "T-1\tPositive\t3\t[Not Available]\t[Not Available]\n"
        + "T-2\tEquivocal\t2\tNegative\t1.1\n",
    }
    for name, text in files.items():
        (tmp_path / name).write_text(text)

    cohort = Cohort(
        name="fake",
        study="fake",
        dna=Assay("cn.txt", "ERBB2", ""),
        dna_call=Assay("call.txt", "ERBB2", ""),
        rna=Assay("rna.txt", "ERBB2", "", log2p1=True),
        protein=Assay("rppa.txt", "ERBB2|HER2", "", match="exact"),
        primary_tumors_only=True,
        labels=_tcga_labels,
    )
    df = build_cohort(cohort, tmp_path).set_index("patient_id")

    assert list(df.index) == ["T-1", "T-2"]  # metastasis T-3-06 dropped
    assert df.loc["T-1", "dna_call"] == 2
    assert df.loc["T-1", "rna"] == 10  # log2(1023 + 1)
    assert df.loc["T-1", "protein"] == 3.1  # total HER2, not the phospho antibody
    assert bool(df.loc["T-1", "complete"]) is True
    assert bool(df.loc["T-2", "complete"]) is False  # no RPPA
    assert df.loc["T-1", "her2_status"] == "positive"
    assert (df.loc["T-2", "her2_status"], df.loc["T-2", "her2_decided_by"]) == ("negative", "FISH")
