"""Tissue-of-origin parsing: MET500 run annotation, library choice, Xena matrices, MAF/MC3
counts, group assignment and the MET500 patient table, on tiny fake files."""

import gzip
import json

import pandas as pd
import pytest

from tumor_evidence import fetch
from tumor_evidence.origin import sources
from tumor_evidence.origin.audit import gene_overlap, met500_patients, modality_table
from tumor_evidence.origin.classes import assign_group, is_tcga_like

META = (
    "Sample_id\tsample_type\tsample_source\tdataset\ttissue\tcohort\trun.id\tidx\ttest\ttc"
    "\tbiopsy_tissue\n"
    "P1-capt-SI_1-X\ttumor\tP1\tmctp\tbreast\tBRCA\tP1-capt-SI_1-X\t1\tFALSE\t0.9\tliver\n"
    "P1-poly-SI_2-X\ttumor\tP1\tmctp\tbreast\tBRCA\tP1-poly-SI_2-X\t2\tFALSE\t0.9\tliver\n"
    "P2-capt-SI_3-X\ttumor\tP2\tmctp\t\tMISC\tP2-capt-SI_3-X\t3\tTRUE\tNA\tlymph_node\n"
)
CBIO_META = "#a\tb\n#a\tb\n#STRING\tSTRING\n#1\t1\n"


def write(tmp_path, name, text, *, gz=False):
    path = tmp_path / name
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return path


def test_library_and_patient_from_run_id():
    assert sources.library_from_run("MO_1001-poly-SI_5663-C19FAACXX") == "polyA"
    assert sources.library_from_run("ES_5001-capt-SI_5013-C0LAMACXX") == "capture"
    assert sources.patient_from_run("MO_1001-poly-SI_5663-C19FAACXX") == "MO_1001"
    with pytest.raises(ValueError):
        sources.library_from_run("MO_1001-total-SI_1")


def test_read_met500_runs(tmp_path):
    runs = sources.read_met500_runs(write(tmp_path, "meta.txt", META))
    assert runs["library"].tolist() == ["capture", "polyA", "capture"]
    assert runs["patient_id"].tolist() == ["P1", "P1", "P2"]
    assert runs["xena_test"].tolist() == [False, False, True]
    assert runs["xena_tissue"].isna().tolist() == [False, False, True]
    assert pd.isna(runs.loc[2, "tumor_content"])


def test_read_met500_runs_rejects_patient_mismatch(tmp_path):
    bad = META.replace("\tP2\tmctp", "\tP9\tmctp")
    with pytest.raises(ValueError, match="sample_source"):
        sources.read_met500_runs(write(tmp_path, "meta.txt", bad))


def test_choose_runs_prefers_polya_one_per_patient(tmp_path):
    runs = sources.read_met500_runs(write(tmp_path, "meta.txt", META))
    chosen = sources.choose_runs(runs).set_index("patient_id")
    assert chosen.loc["P1", "run_id"] == "P1-poly-SI_2-X"
    assert chosen.loc["P1", "libraries_available"] == "polyA+capture"
    assert chosen.loc["P1", "n_runs"] == 2
    assert chosen.loc["P2", "library"] == "capture"
    # flipping the preference flips the choice
    flipped = sources.choose_runs(runs, ("capture", "polyA")).set_index("patient_id")
    assert flipped.loc["P1", "run_id"] == "P1-capt-SI_1-X"


def test_xena_matrix_header_ids_and_unit_summary(tmp_path):
    text = "sample\tS1\tS2\nENSG01.2\t-9.9658\t1.5\nENSG02.1\t2\t3\n"
    path = write(tmp_path, "m.txt.gz", text, gz=True)
    assert sources.matrix_columns(path) == ["S1", "S2"]
    assert sources.matrix_row_ids(path) == ["ENSG01.2", "ENSG02.1"]
    summary = sources.matrix_value_summary(path, n_rows=1)
    assert summary["rows"] == 1
    assert summary["min"] == pytest.approx(-9.9658)
    assert summary["at_floor"] == pytest.approx(0.5)


def test_unversioned_ids():
    assert sources.unversioned("ENSG00000141736.13") == "ENSG00000141736"
    assert sources.unversioned("ENSG00000182378.13_PAR_Y") == "ENSG00000182378_PAR_Y"
    assert sources.unversioned("ENSG00000141736") == "ENSG00000141736"


def test_gene_overlap_counts_versions_and_symbols():
    probemap = pd.Series({"ENSG1.1": "A", "ENSG2.1": "B", "ENSG3.1": "C"})
    table = gene_overlap(["ENSG1.1", "ENSG2.2", "ENSG9.1"], ["ENSG1.1", "ENSG2.1", "ENSG3.1"], probemap)
    n = table["n"]
    assert n["shared, exact versioned Ensembl ID"] == 1
    assert n["shared, Ensembl ID without version"] == 2
    assert n["MET500 genes not in TOIL (versioned)"] == 2


def test_maf_counts_skip_comments_and_drop_duplicate_variants(tmp_path):
    maf = (
        "#version 2.4\n"
        "Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2"
        "\tTumor_Sample_Barcode\n"
        "TP53\t17\t100\tC\tT\tP1\n"
        "TP53\t17\t100\tC\tT\tP1\n"
        "KRAS\t12\t200\tG\tA\tP1\n"
        "KRAS\t12\t200\tG\tA\tP2\n"
    )
    counts = sources.read_maf_counts(write(tmp_path, "maf.txt", maf))
    assert counts.to_dict() == {"P1": 2, "P2": 1}
    assert counts.attrs["duplicates_dropped"] == 1


def test_mc3_counts(tmp_path):
    mc3 = (
        "sample\tchr\tstart\tend\treference\talt\tgene\teffect\n"
        "TCGA-A-B-01\t1\t5\t5\tC\tT\tX\tSilent\n"
        "TCGA-A-B-01\t1\t9\t9\tC\tT\tY\tMissense_Mutation\n"
    )
    counts = sources.read_mc3_counts(write(tmp_path, "mc3.gz", mc3, gz=True))
    assert counts.to_dict() == {"TCGA-A-B-01": 2}


def test_tcga_barcode_helpers():
    assert sources.tcga_patient("TCGA-3B-A9HI-01") == "TCGA-3B-A9HI"
    assert sources.tcga_sample_type_code("TCGA-3B-A9HI-06") == "06"


@pytest.mark.parametrize(
    ("cancer_type", "oncotree", "group", "tcga_like"),
    [
        ("Breast Cancer", "IDC", "breast", True),
        ("Prostate Cancer", "PRNE", "prostate", False),
        ("Non-Small Cell Lung Cancer", "LUSC", "lung_nsclc", True),
        ("Hepatobiliary Cancer", "IHCH", "cholangio", True),
        ("Hepatobiliary Cancer", "HCC", "liver_hcc", True),
        ("Soft Tissue Sarcoma", "DSRCT", "sarcoma", False),
        ("Salivary Gland Cancer", "ACYC", "other", False),
        (None, None, "other", False),
    ],
)
def test_assign_group(cancer_type, oncotree, group, tcga_like):
    assert assign_group(cancer_type, oncotree) == group
    assert is_tcga_like(group, oncotree) is tcga_like


def test_met500_patient_table(tmp_path):
    runs = sources.read_met500_runs(write(tmp_path, "meta.txt", META))
    clinical = pd.DataFrame(
        {
            "PATIENT_ID": ["P1", "P2", "P3"],
            "SAMPLE_ID": ["P1", "P2", "P3"],
            "ONCOTREE_CODE": ["IDC", "ACYC", "PRAD"],
            "CANCER_TYPE": ["Breast Cancer", "Salivary Gland Cancer", "Prostate Cancer"],
            "CANCER_TYPE_DETAILED": ["x", "y", "z"],
            "BIOPSY_SITE": ["Liver", "Lymph Node", "Bone Marrow"],
            "PRIMARY_SITE": ["Breast", "Parotid", "Prostate"],
        }
    )
    panel = pd.DataFrame({"SAMPLE_ID": ["P1", "P2", "P3"], "mutations": ["WXS", None, "WXS"]})
    pat = met500_patients(runs, clinical, panel, pd.Series({"P1": 7})).set_index("patient_id")

    assert pat.loc["P1", "library"] == "polyA" and pat.loc["P1", "n_mutations"] == 7
    assert pat.loc["P2", "group"] == "other" and not pat.loc["P2", "has_mutations"]
    # P3 has no RNA run: biopsy site falls back to the cBioPortal text
    assert not pat.loc["P3", "has_rna"] and pat.loc["P3", "biopsy_site"] == "bone_marrow"
    table = modality_table(pat.reset_index())
    assert table.loc["breast", "both libraries"] == 1
    assert table.loc["prostate", "RNA"] == 0 and table.loc["prostate", "mutations (WXS)"] == 1


def test_met500_patients_rejects_rna_without_label(tmp_path):
    runs = sources.read_met500_runs(write(tmp_path, "meta.txt", META))
    clinical = pd.DataFrame(
        {c: ["P1"] for c in ["PATIENT_ID", "SAMPLE_ID", "ONCOTREE_CODE", "CANCER_TYPE",
                             "CANCER_TYPE_DETAILED", "BIOPSY_SITE", "PRIMARY_SITE"]}
    )
    panel = pd.DataFrame({"SAMPLE_ID": ["P1"], "mutations": ["WXS"]})
    with pytest.raises(ValueError, match="missing from the cBioPortal labels"):
        met500_patients(runs, clinical, panel, pd.Series(dtype=int))


# ---- fetch: projects and sha256-pinned URL downloads


CONFIG = {
    "datahub_ref": "abc",
    "studies": {"s_her2": {"files": []}, "s_origin": {"project": "origin", "files": []}},
    "downloads": {"d_origin": {"project": "origin", "files": []}},
}


def test_resolve_projects_and_names():
    assert fetch.resolve(None, CONFIG) == ["s_her2"]
    assert fetch.resolve(["origin"], CONFIG) == ["s_origin", "d_origin"]
    assert fetch.resolve(["d_origin", "origin"], CONFIG) == ["d_origin", "s_origin"]
    with pytest.raises(SystemExit):
        fetch.resolve(["nope"], CONFIG)


def _fake_download(payload: bytes):
    def download(url, out, attempts=3):
        out.write_bytes(payload)

    return download


def test_fetch_urls_pins_sha256(tmp_path, monkeypatch):
    payload = b"hello"
    digest = "2cf24dba5fb0a30e26e83b2ac5b9e29e1b161e5c1fa7425e73043362938b9824"
    monkeypatch.setattr(fetch, "_download", _fake_download(payload))
    files = [{"name": "f.txt", "url": "https://x/f.txt", "sha256": digest}]
    fetch.fetch_urls(files, tmp_path, force=False)
    manifest = json.loads((tmp_path / "MANIFEST.json").read_text())
    assert manifest["f.txt"]["sha256"] == digest and manifest["f.txt"]["pinned"]

    # a second call with the file in place downloads nothing
    monkeypatch.setattr(fetch, "_download", lambda *a, **k: pytest.fail("re-downloaded"))
    fetch.fetch_urls(files, tmp_path, force=False)

    # a changed upstream file is rejected and leaves no .part behind
    monkeypatch.setattr(fetch, "_download", _fake_download(b"changed"))
    with pytest.raises(RuntimeError, match="does not match the pin"):
        fetch.fetch_urls(files, tmp_path, force=True)
    assert not (tmp_path / "f.txt.part").exists()
    assert (tmp_path / "f.txt").read_bytes() == payload
