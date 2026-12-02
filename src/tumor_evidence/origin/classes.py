"""Candidate origin groups: how MET500 labels map onto TCGA studies.

MET500 patients are labelled from the cBioPortal study (CANCER_TYPE + ONCOTREE_CODE), which
is finer and per-patient, unlike the coarse Xena `cohort` column. Each group lists the TCGA
PanCanAtlas studies that would train it and, optionally, the OncoTree codes that TCGA also
covers ("TCGA-like" subtypes; e.g. MET500 has desmoplastic small round cell tumours that no
TCGA sarcoma resembles).

This file only DESCRIBES the candidates. The class list is frozen later in
configs/frozen.yaml; PROPOSAL below is what reports/origin_audit.md recommends.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Group:
    name: str
    met500_cancer_types: tuple[str, ...]
    tcga_studies: tuple[str, ...]
    tcga_like_oncotree: frozenset[str] | None = None  # None: every subtype counts
    oncotree: frozenset[str] | None = None  # restrict the group to these MET500 codes


def _s(*codes: str) -> frozenset[str]:
    return frozenset(codes)


CHOLANGIO = _s("IHCH", "EHCH", "PHCH", "GBC", "CHOL")
HCC = _s("HCC", "FLC")

GROUPS: tuple[Group, ...] = (
    Group("breast", ("Breast Cancer",), ("brca",)),
    Group(
        "prostate",
        ("Prostate Cancer", "Prostate Cancer, NOS"),
        ("prad",),
        tcga_like_oncotree=_s("PRAD", "PROSTATE"),  # not PRNE (neuroendocrine)
    ),
    Group(
        "lung_nsclc",
        ("Non-Small Cell Lung Cancer", "Lung Cancer, NOS"),
        ("luad", "lusc"),
        tcga_like_oncotree=_s("LUAD", "LUSC", "NSCLCPD", "LUNG"),
    ),
    Group(
        "esophagogastric",
        ("Esophagogastric Cancer",),
        ("esca", "stad"),
    ),
    Group(
        "sarcoma",
        ("Soft Tissue Sarcoma", "Uterine Sarcoma"),
        ("sarc",),
        # subtypes in TCGA SARC (MFH = undifferentiated pleomorphic sarcoma)
        tcga_like_oncotree=_s("LMS", "ULMS", "DDLS", "MFH", "MFS", "SYNS", "MPNST", "DES"),
    ),
    Group("bladder", ("Bladder Cancer",), ("blca",), tcga_like_oncotree=_s("BLCA", "BLSC")),
    Group(
        "colorectal",
        ("Colorectal Cancer", "Bowel Cancer, NOS"),
        ("coadread",),
        tcga_like_oncotree=_s("COAD", "READ", "MACR", "COADREAD", "BOWEL"),
    ),
    Group("cholangio", ("Hepatobiliary Cancer",), ("chol",), oncotree=CHOLANGIO),
    Group("liver_hcc", ("Hepatobiliary Cancer",), ("lihc",), oncotree=HCC),
    Group("melanoma", ("Melanoma",), ("skcm",), tcga_like_oncotree=_s("SKCM")),
    Group("pancreas", ("Pancreatic Cancer",), ("paad",), tcga_like_oncotree=_s("PAAD")),
    Group(
        "ovary",
        ("Ovarian Cancer", "Ovarian/Fallopian Tube Cancer, NOS"),
        ("ov",),
        tcga_like_oncotree=_s("HGSOC", "SOC", "OVARY"),
    ),
    Group(
        "head_neck",
        ("Head and Neck Cancer", "Head and Neck Cancer, NOS"),
        ("hnsc",),
        tcga_like_oncotree=_s("HNSC", "OCSC", "OPHSC", "HEAD_NECK", "SNSC"),
    ),
    Group("adrenocortical", ("Adrenocortical Carcinoma",), ("acc",)),
    Group("kidney", ("Renal Cell Carcinoma",), ("kirc",), tcga_like_oncotree=_s("CCRCC")),
)
BY_NAME = {g.name: g for g in GROUPS}
OTHER = "other"


def assign_group(cancer_type: str | None, oncotree: str | None) -> str:
    """MET500 (CANCER_TYPE, ONCOTREE_CODE) -> group name, or 'other'."""
    for group in GROUPS:
        if cancer_type in group.met500_cancer_types and (
            group.oncotree is None or oncotree in group.oncotree
        ):
            return group.name
    return OTHER


def is_tcga_like(group: str, oncotree: str | None) -> bool:
    if group not in BY_NAME:
        return False
    codes = BY_NAME[group].tcga_like_oncotree
    return codes is None or oncotree in codes


# Approved by the user on 2026-12-02 (docs/README.md, decisions log). In-scope groups are the
# classes the model is trained on (TCGA primaries); out-of-scope groups are MET500-only and
# never trained; every other MET500 group is scope "other" (a secondary pooled check).
IN_SCOPE: tuple[str, ...] = ("breast", "prostate", "sarcoma", "lung_nsclc", "esophagogastric")
OUT_OF_SCOPE: tuple[str, ...] = ("cholangio", "bladder", "melanoma")


def scope_of(group: str) -> str:
    """'in', 'out' or 'other' for a group name (see IN_SCOPE / OUT_OF_SCOPE)."""
    if group in IN_SCOPE:
        return "in"
    if group in OUT_OF_SCOPE:
        return "out"
    return "other"


def tcga_study_id(short: str) -> str:
    return f"{short}_tcga_pan_can_atlas_2018"


@dataclass(frozen=True)
class Proposal:
    in_scope: tuple[str, ...]
    out_of_scope: tuple[str, ...]
    notes: tuple[str, ...]


# Rendered at the end of reports/origin_audit.md with the live counts next to each group.
# A proposal for review, NOT the frozen class list (that is configs/frozen.yaml, day 8).
PROPOSAL = Proposal(
    in_scope=("breast", "prostate", "sarcoma", "lung_nsclc", "esophagogastric"),
    out_of_scope=("cholangio", "melanoma", "bladder"),
    notes=(
        ("**Rule applied:** a class needs >= ~20 MET500 patients with RNA and a TCGA primary "
        "cohort. Five groups pass: breast, prostate, sarcoma, lung (NSCLC) and "
        "esophagogastric (exactly 20, the weakest). Cholangiocarcinoma also has 24 but TCGA "
        "CHOL has only 36 primaries and 17 of the 24 MET500 cases are liver biopsies, so it "
        "would mostly test liver contamination; it is a better out-of-scope type."),
        ("**Lung = LUAD + LUSC merged** into one NSCLC class (MET500 has 12 LUAD, 4 LUSC, 7 "
        "poorly differentiated). **Esophagogastric = TCGA ESCA + STAD**; MET500 has 12 "
        "esophageal adenocarcinomas, 5 squamous (ESCC), 3 gastric. ESCC may be confused with "
        "LUSC; report it, do not drop it."),
        ("**Subtypes TCGA lacks** stay in the class but are reported separately: 8 "
        "neuroendocrine prostate (PRNE) and 24 sarcomas of subtypes absent from TCGA SARC "
        "(SFT, DSRCT, angiosarcoma, ...). Headline accuracy on TCGA-like subtypes "
        "(prostate 83, sarcoma 25), all-subtype numbers next to it."),
        ("**Out of scope:** cholangio (24; liver-dominated, so read it together with the "
        "liver-gene ablation), melanoma (13; also sidesteps TCGA SKCM being 82% metastases) "
        "and bladder (16; a carcinoma TCGA covers well, so a harder test than melanoma). "
        "The remaining MET500 patients (colorectal 11, pancreas 13, ovary 14, head and neck "
        "14, ACC 8, kidney 8, HCC 5, other 93) are neither trained nor in the headline "
        "out-of-scope set; they can be a secondary pooled out-of-scope check."),
        ("**LIHC is not a class** (MET500 has 5 HCC anyway). Liver biopsies dominate breast "
        "(36/91), esophagogastric (12/20) and cholangio (17/24): the liver-gene ablation and "
        "the by-organ breakdown (liver, lymph node, soft tissue have usable n) matter."),
        ("**One library per patient:** polyA when available, else capture (in scope: 209 "
        "polyA, 68 capture). Report results split by library; capture is the shifted one."),
        ("**Alternatives if a class must change:** bladder (16) or colorectal (11) could "
        "replace esophagogastric, at fewer MET500 cases; melanoma (13) as a class would need "
        "TCGA SKCM primaries only (75 with RNA)."),
    ),
)
