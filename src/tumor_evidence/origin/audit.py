"""`te origin audit`: what MET500 and TCGA data exist for each candidate origin class.

Counts only. Nothing here looks at model output, and no expression value of MET500 is used
beyond a unit check on the first rows (MET500 must stay untouched until configs/frozen.yaml).

Writes
    reports/origin_audit.md                   the audit + the proposed class list
    reports/origin_met500_counts.csv          group x subtype x biopsy site x library x modality
    data/processed/origin_met500_patients.parquet   one row per MET500 patient (chosen RNA run)
    data/processed/origin_tcga_samples.parquet      one row per TCGA sample of the candidate studies
"""

from __future__ import annotations

import json
from datetime import UTC, datetime

import pandas as pd

from tumor_evidence import paths
from tumor_evidence.cbioportal import read_clinical
from tumor_evidence.fetch import load_config
from tumor_evidence.her2.audit import markdown_table
from tumor_evidence.origin import sources
from tumor_evidence.origin.classes import (
    BY_NAME,
    GROUPS,
    OTHER,
    PROPOSAL,
    assign_group,
    is_tcga_like,
    tcga_study_id,
)

MET500_STUDY = "metastatic_solid_tumors_mich_2017"
MET500_XENA = "met500_xena"
TOIL = "tcga_toil_xena"
MC3 = "tcga_mc3_xena"
MET500_MATRIX = "M.mx.log2.txt.gz"
MET500_META = "M.meta.plus.txt"
TOIL_MATRIX = "tcga_RSEM_gene_fpkm.gz"
PROBEMAP = "gencode.v23.annotation.gene.probemap"
MC3_FILE = "mc3.v0.2.8.PUBLIC.xena.gz"
MIN_RNA = 20  # plan: each in-scope class needs >= ~20 MET500 samples with RNA
SITES = ("liver", "lymph_node", "soft_tissue", "lung", "bone_marrow", "skin", "brain")


def _raw(source: str, name: str):
    path = paths.raw_dir(source) / name
    if not path.exists():
        raise SystemExit(f"{path} not found. Run `te fetch origin` (on Brev: ~1 GB).")
    return path


# ---------------------------------------------------------------- MET500


def met500_patients(runs: pd.DataFrame, clinical: pd.DataFrame, panel: pd.DataFrame,
                    mutation_counts: pd.Series) -> pd.DataFrame:
    """One row per MET500 patient: label, biopsy site, chosen RNA run, mutation profiling."""
    clin = clinical.rename(
        columns={
            "PATIENT_ID": "patient_id",
            "ONCOTREE_CODE": "oncotree",
            "CANCER_TYPE": "cancer_type",
            "CANCER_TYPE_DETAILED": "cancer_type_detailed",
            "BIOPSY_SITE": "biopsy_site_detail",
            "PRIMARY_SITE": "primary_site",
        }
    )
    if clin["patient_id"].duplicated().any():
        raise ValueError("MET500 clinical table has more than one sample per patient")
    keep = ["patient_id", "SAMPLE_ID", "oncotree", "cancer_type", "cancer_type_detailed",
            "biopsy_site_detail", "primary_site"]
    df = clin[keep].rename(columns={"SAMPLE_ID": "dna_sample_id"})

    chosen = sources.choose_runs(runs)
    extra = sorted(set(chosen["patient_id"]) - set(df["patient_id"]))
    if extra:
        raise ValueError(f"MET500 RNA patients missing from the cBioPortal labels: {extra[:5]}")
    df = df.merge(chosen, on="patient_id", how="left")
    df["has_rna"] = df["run_id"].notna()
    df["n_runs"] = df["n_runs"].fillna(0).astype(int)
    # Harmonised biopsy site from Xena when there is RNA; otherwise cBioPortal's free text.
    df["biopsy_site"] = df["biopsy_site"].fillna(
        df["biopsy_site_detail"].str.lower().str.replace(" ", "_")
    )

    wxs = panel.set_index("SAMPLE_ID")["mutations"].eq("WXS")
    df["has_mutations"] = df["dna_sample_id"].map(wxs).fillna(False).astype(bool)
    df["n_mutations"] = df["dna_sample_id"].map(mutation_counts).fillna(0).astype(int)
    df["group"] = [assign_group(c, o) for c, o in zip(df["cancer_type"], df["oncotree"], strict=True)]
    df["tcga_like"] = [is_tcga_like(g, o) for g, o in zip(df["group"], df["oncotree"], strict=True)]
    return df


def modality_table(pat: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for group, g in _by_group(pat):
        rna = g["has_rna"]
        rows.append(
            {
                "group": group,
                "TCGA": _tcga_label(group),
                "patients": len(g),
                "RNA": int(rna.sum()),
                "RNA, TCGA-like subtype": int((rna & g["tcga_like"]).sum()),
                "polyA run": int(g["libraries_available"].str.contains("polyA", na=False).sum()),
                "capture run": int(g["libraries_available"].str.contains("capture", na=False).sum()),
                "both libraries": int((g["libraries_available"] == "polyA+capture").sum()),
                "mutations (WXS)": int(g["has_mutations"].sum()),
                "RNA + mutations": int((rna & g["has_mutations"]).sum()),
            }
        )
    return pd.DataFrame(rows).set_index("group")


def site_table(pat: pd.DataFrame) -> pd.DataFrame:
    """Patients with RNA: group x biopsy site (rare sites pooled as 'other')."""
    g = pat[pat["has_rna"]]
    site = g["biopsy_site"].where(g["biopsy_site"].isin(SITES), "other")
    table = pd.crosstab(g["group"], site)
    table = table.reindex(columns=[c for c in (*SITES, "other") if c in table.columns])
    table["total"] = table.sum(axis=1)
    return table.reindex(_group_order(table.index))


def library_table(pat: pd.DataFrame) -> pd.DataFrame:
    g = pat[pat["has_rna"]]
    table = pd.crosstab(g["group"], g["libraries_available"])
    chosen = pd.crosstab(g["group"], g["library"]).add_prefix("chosen: ")
    table = table.join(chosen).fillna(0).astype(int)
    return table.reindex(_group_order(table.index))


def subtype_table(pat: pd.DataFrame) -> pd.DataFrame:
    """OncoTree codes of MET500 patients with RNA, per candidate group."""
    g = pat[pat["has_rna"]]
    rows = []
    for group, sub in _by_group(g):
        counts = sub["oncotree"].fillna("NA").value_counts()
        like = sub["tcga_like"]
        rows.append(
            {
                "group": group,
                "RNA": len(sub),
                "TCGA-like": int(like.sum()),
                "OncoTree codes (n)": _codes(counts),
            }
        )
    return pd.DataFrame(rows).set_index("group")


def long_counts(pat: pd.DataFrame) -> pd.DataFrame:
    df = pat.assign(
        library=pat["library"].fillna("no RNA"),
        modality=pat["has_rna"].map({True: "RNA", False: "-"})
        + pat["has_mutations"].map({True: "+mut", False: ""}),
    )
    keys = ["group", "oncotree", "tcga_like", "biopsy_site", "library", "modality"]
    return df.groupby(keys, dropna=False).size().rename("patients").reset_index()


# ---------------------------------------------------------------- TCGA


def tcga_samples(studies: list[str], toil_columns: set[str], mc3_counts: pd.Series) -> pd.DataFrame:
    frames = []
    for short in studies:
        raw = paths.raw_dir(tcga_study_id(short))
        clin = read_clinical(raw / "data_clinical_sample.txt")
        panel = read_clinical(raw / "data_gene_panel_matrix.txt").set_index("SAMPLE_ID")
        frame = pd.DataFrame(
            {
                "study": short,
                "sample_id": clin["SAMPLE_ID"],
                "patient_id": clin["PATIENT_ID"],
                "oncotree": clin["ONCOTREE_CODE"],
                "cancer_type_detailed": clin["CANCER_TYPE_DETAILED"],
                "sample_type": clin["SAMPLE_TYPE"],
            }
        )
        frame["has_rna"] = frame["sample_id"].isin(toil_columns)
        frame["wxs"] = frame["sample_id"].map(panel["mutations"].eq("WXS")).fillna(False).astype(bool)
        # The public MC3 file leaves out samples that failed its open-access filters (e.g. most
        # TCGA OV exomes), so "has mutations" means: exome-sequenced AND present in MC3.
        frame["in_mc3"] = frame["sample_id"].isin(mc3_counts.index)
        frame["has_mutations"] = frame["wxs"] & frame["in_mc3"]
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def tcga_table(tcga: pd.DataFrame, toil_columns: set[str]) -> pd.DataFrame:
    # TOIL tumour columns per patient (all sample types except normals 10-14), any study
    toil_tumour = pd.Series(sorted(toil_columns))
    toil_tumour = toil_tumour[toil_tumour.str.startswith("TCGA-")]
    toil_tumour = toil_tumour[~toil_tumour.map(sources.tcga_sample_type_code).str.startswith("1")]
    per_patient = toil_tumour.map(sources.tcga_patient).value_counts()

    rows = []
    for study, g in tcga.groupby("study", sort=True):
        prim = g[g["sample_type"] == "Primary"]
        ok = prim["has_rna"] & prim["has_mutations"]
        patients = prim["patient_id"].unique()
        rows.append(
            {
                "study": study.upper(),
                "samples": len(g),
                "metastasis": int((g["sample_type"] == "Metastasis").sum()),
                "primary": len(prim),
                "primary + RNA": int(prim["has_rna"].sum()),
                "primary + MC3": int(prim["has_mutations"].sum()),
                "primary + RNA + MC3": int(ok.sum()),
                "WXS, absent from public MC3": int((prim["wxs"] & ~prim["in_mc3"]).sum()),
                "patients >1 TOIL tumour column": int((per_patient.reindex(patients) > 1).sum()),
                "subtypes, primary + RNA (n)": _codes(prim.loc[prim["has_rna"], "oncotree"].value_counts()),
            }
        )
    return pd.DataFrame(rows).set_index("study")


# ---------------------------------------------------------------- genes


def gene_overlap(met_ids: list[str], toil_ids: list[str], probemap: pd.Series) -> pd.DataFrame:
    met, toil = set(met_ids), set(toil_ids)
    met_u, toil_u = {sources.unversioned(i) for i in met}, {sources.unversioned(i) for i in toil}
    sym_met = set(probemap.reindex(sorted(met)).dropna())
    sym_toil = set(probemap.reindex(sorted(toil)).dropna())
    rows = [
        ("MET500 genes (rows)", len(met_ids)),
        ("TCGA TOIL genes (rows)", len(toil_ids)),
        ("duplicate row IDs, MET500 / TOIL", f"{len(met_ids) - len(met)} / {len(toil_ids) - len(toil)}"),
        ("shared, exact versioned Ensembl ID", len(met & toil)),
        ("shared, Ensembl ID without version", len(met_u & toil_u)),
        ("MET500 genes not in TOIL (versioned)", len(met - toil)),
        ("MET500 genes with a symbol in the probe map", int(probemap.reindex(sorted(met)).notna().sum())),
        ("shared gene symbols", len(sym_met & sym_toil)),
    ]
    return pd.DataFrame(rows, columns=["gene set", "n"]).set_index("gene set")


# ---------------------------------------------------------------- report helpers


def _by_group(df: pd.DataFrame):
    for name in _group_order(df["group"].unique()):
        yield name, df[df["group"] == name]


def _group_order(names) -> list[str]:
    names = set(names)
    return [g.name for g in GROUPS if g.name in names] + ([OTHER] if OTHER in names else [])


def _tcga_label(group: str) -> str:
    return "+".join(s.upper() for s in BY_NAME[group].tcga_studies) if group in BY_NAME else "-"


def _codes(counts: pd.Series, top: int = 8) -> str:
    parts = [f"{k} {v}" for k, v in counts.head(top).items()]
    if len(counts) > top:
        parts.append(f"+{int(counts.iloc[top:].sum())} other")
    return ", ".join(parts)


def sources_table(config: dict) -> pd.DataFrame:
    rows = []
    ref = config["datahub_ref"]
    studies = config["studies"]
    for name, spec in studies.items():
        if spec.get("project") != "origin" or not name.startswith("metastatic"):
            continue
        rows.append((name, f"cBioPortal datahub @ {spec.get('ref', ref)[:10]}", ", ".join(spec["files"])))
    pancan = [n for n, s in studies.items() if s.get("project") == "origin" and "pan_can" in n]
    rows.append(
        (f"{len(pancan)} x *_tcga_pan_can_atlas_2018", f"cBioPortal datahub @ {ref[:10]}",
         ", ".join(studies[pancan[0]]["files"]))
    )
    for name, spec in config.get("downloads", {}).items():
        for f in spec["files"]:
            pin = (f.get("sha256") or "not pinned")[:12]
            rows.append((name, f["url"], f"sha256 {pin}…"))
    return pd.DataFrame(rows, columns=["source", "where", "files / pin"]).set_index("source")


def proposal_section(pat: pd.DataFrame, tcga: pd.DataFrame) -> str:
    rna = pat[pat["has_rna"]]
    prim = tcga[(tcga["sample_type"] == "Primary") & tcga["has_rna"]]

    def met_n(group: str) -> str:
        g = rna[rna["group"] == group]
        sites = g["biopsy_site"].value_counts()
        top = ", ".join(f"{k} {v}" for k, v in sites.head(3).items())
        return f"{len(g)} ({int(g['tcga_like'].sum())} TCGA-like; {top})"

    def tcga_n(group: str) -> str:
        studies = BY_NAME[group].tcga_studies
        both = prim[prim["has_mutations"]]
        return " + ".join(
            f"{s.upper()} {int((prim['study'] == s).sum())} ({int((both['study'] == s).sum())})"
            for s in studies
        )

    lines = [
        ("| role | group | MET500 patients with RNA (TCGA-like subtype; top biopsy sites) | "
        "TCGA primaries with RNA (+ MC3) |"),
        "|---|---|---|---|",
    ]
    for role, groups in (("in scope", PROPOSAL.in_scope), ("out of scope", PROPOSAL.out_of_scope)):
        for group in groups:
            lines.append(f"| {role} | {group} | {met_n(group)} | {tcga_n(group)} |")
    n_in = int(rna["group"].isin(PROPOSAL.in_scope).sum())
    n_out = int(rna["group"].isin(PROPOSAL.out_of_scope).sum())
    lines += ["", f"MET500 patients with RNA: {n_in} in scope, {n_out} out of scope.", ""]
    lines += [f"- {note}" for note in PROPOSAL.notes]
    return "\n".join(lines)


def build() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    met_raw = paths.raw_dir(MET500_STUDY)
    runs = sources.read_met500_runs(_raw(MET500_XENA, MET500_META))
    met_cols = sources.matrix_columns(_raw(MET500_XENA, MET500_MATRIX))
    maf = sources.read_maf_counts(_raw(MET500_STUDY, "data_mutations.txt"))
    pat = met500_patients(
        runs,
        read_clinical(met_raw / "data_clinical_sample.txt"),
        read_clinical(_raw(MET500_STUDY, "data_gene_panel_matrix.txt")),
        maf,
    )

    print("  reading TOIL gene IDs (streams the 720 MB matrix once)...")
    toil_cols = set(sources.matrix_columns(_raw(TOIL, TOIL_MATRIX)))
    toil_ids = sources.matrix_row_ids(_raw(TOIL, TOIL_MATRIX))
    met_ids = sources.matrix_row_ids(_raw(MET500_XENA, MET500_MATRIX))
    mc3 = sources.read_mc3_counts(_raw(MC3, MC3_FILE))
    studies = sorted({s for g in GROUPS for s in g.tcga_studies})
    tcga = tcga_samples(studies, toil_cols, mc3)

    facts = {
        "runs": len(runs),
        "run_patients": runs["patient_id"].nunique(),
        "runs_missing_from_matrix": sorted(set(runs["run_id"]) - set(met_cols)),
        "matrix_columns_without_annotation": sorted(set(met_cols) - set(runs["run_id"])),
        "xena_test_runs": int(runs["xena_test"].sum()),
        "xena_test_patients": runs.loc[runs["xena_test"], "patient_id"].nunique(),
        "run_counts": runs.groupby("patient_id").size().value_counts().sort_index().to_dict(),
        "same_library_repeats": int(runs.groupby(["patient_id", "library"]).size().gt(1).sum()),
        "maf_duplicates_dropped": maf.attrs["duplicates_dropped"],
        "mc3_duplicates_dropped": mc3.attrs["duplicates_dropped"],
        "toil_columns": len(toil_cols),
        "toil_tcga_columns": sum(c.startswith("TCGA-") for c in toil_cols),
        "unit_met500": sources.matrix_value_summary(_raw(MET500_XENA, MET500_MATRIX)),
        "unit_toil": sources.matrix_value_summary(_raw(TOIL, TOIL_MATRIX)),
        "genes": gene_overlap(met_ids, toil_ids, sources.read_probemap(_raw(TOIL, PROBEMAP))),
        "toil_cols": toil_cols,
    }
    return pat, tcga, facts


def report(pat: pd.DataFrame, tcga: pd.DataFrame, facts: dict, config: dict) -> str:
    stamp = datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC")
    rna = pat["has_rna"]
    mut = pat["has_mutations"]
    unit_rows = pd.DataFrame(
        [{"matrix": k, **{c: round(v, 4) if isinstance(v, float) else v for c, v in facts[f"unit_{k}"].items()}}
         for k in ("met500", "toil")]
    ).set_index("matrix")
    dup_tcga = tcga[tcga["sample_type"] == "Primary"].groupby("patient_id").size().gt(1).sum()
    skcm = tcga[tcga["study"] == "skcm"]
    skcm_all, skcm_met = len(skcm), int((skcm["sample_type"] == "Metastasis").sum())
    skcm_prim_rna = int(((skcm["sample_type"] == "Primary") & skcm["has_rna"]).sum())

    parts = [
        "# Tissue of origin: data audit",
        (f"Generated {stamp} by `te origin audit`. Counts only: no model was trained and no "
        "MET500 expression value was used except the unit check on the first 2,000 gene rows."),
        "## Sources (all open, verified by download on Brev)",
        markdown_table(sources_table(config)),
        ("**Expression units.** MET500 (`M.mx.log2.txt.gz`) and TCGA (`tcga_RSEM_gene_fpkm.gz`) "
        "are both log2(FPKM + 0.001) rounded to 4 decimals, GENCODE v23 genes keyed by versioned "
        "Ensembl ID, GRCh38 + STAR. They differ in quantification (MET500: featureCounts, "
        "protein-coding genes only, capture FPKMs adjusted by the authors to look like polyA; "
        "TCGA: RSEM, all genes, polyA libraries), so values still must not be pooled raw; the "
        "day-6 plan (gene intersection + per-sample ranks) handles this."),
        markdown_table(unit_rows),
        ("**Mutations.** MET500: cBioPortal MAF (WXS, GRCh37, Michigan pipeline). TCGA: MC3 "
        "public v0.2.8 (GRCh37). Different callers: restrict DNA features to coding "
        "non-silent calls in genes both cover, and treat TMB as cohort-specific."),
        "## MET500 overview",
        "\n".join(
            [
                (f"- {facts['runs']} RNA runs from {facts['run_patients']} patients; "
                f"{len(pat)} patients in cBioPortal (one metastatic biopsy each), "
                f"{int(rna.sum())} with RNA, {int(mut.sum())} with WXS mutation calls, "
                f"{int((rna & mut).sum())} with both."),
                (f"- Runs per patient: {facts['run_counts']}; patient x library repeated: "
                f"{facts['same_library_repeats']}. **One run per patient is kept: polyA if the "
                "patient has one (TCGA is polyA), otherwise capture.**"),
                (f"- Runs in the annotation but not in the matrix: {len(facts['runs_missing_from_matrix'])}; "
                f"matrix columns without annotation: {len(facts['matrix_columns_without_annotation'])}."),
                (f"- Xena `test` flag: {facts['xena_test_runs']} runs / {facts['xena_test_patients']} "
                "patients, all with an empty Xena `tissue` (mostly cohort MISC). Labels come from "
                "cBioPortal instead, so they are kept."),
                (f"- Duplicate variant rows dropped: MET500 MAF {facts['maf_duplicates_dropped']}, "
                f"TCGA MC3 {facts['mc3_duplicates_dropped']}."),
            ]
        ),
        "## MET500 patients by group x modality",
        ("Groups come from cBioPortal CANCER_TYPE (+ OncoTree for hepatobiliary). "
        "*TCGA-like subtype* = an OncoTree code that the TCGA study also contains."),
        markdown_table(modality_table(pat)),
        "## MET500 patients with RNA by biopsy site",
        markdown_table(site_table(pat)),
        "## MET500 RNA library per patient",
        "Columns = libraries available; *chosen* = the run kept (polyA first).",
        markdown_table(library_table(pat)),
        "## MET500 subtypes (patients with RNA)",
        markdown_table(subtype_table(pat)),
        ("The full group x OncoTree x biopsy site x library x modality table is in "
        "`reports/origin_met500_counts.csv`."),
        "## TCGA PanCanAtlas candidate studies",
        (f"RNA = sample barcode present in TOIL ({facts['toil_tcga_columns']} TCGA columns). "
        "MC3 = exome-sequenced (cBioPortal gene panel matrix) and present in the public MC3 "
        "file. The public MC3 set drops samples that failed its open-access filters, which "
        "hits OV, BRCA and COADREAD hardest (last-but-two column). Primary = SAMPLE_TYPE Primary."),
        markdown_table(tcga_table(tcga, facts["toil_cols"])),
        (f"Patients with more than one primary sample in cBioPortal: {int(dup_tcga)}. "
        f"TCGA SKCM is mostly metastases ({skcm_met} of {skcm_all} samples); a melanoma class "
        f"trained on primaries only would have {skcm_prim_rna} samples with RNA."),
        "## Gene overlap (expression)",
        markdown_table(facts["genes"]),
        ("The MET500-only IDs are absent from the GENCODE v23 probe map used by TOIL (no symbol "
        "either), so the gene intersection drops them. The ~19,000 shared genes are the "
        "candidate RNA feature space for day 6."),
        "## Proposed classes (for review, not frozen)",
        proposal_section(pat, tcga),
    ]
    return "\n\n".join(parts) + "\n"


def run() -> None:
    config = load_config()
    pat, tcga, facts = build()
    text = report(pat, tcga, facts, config)

    out = paths.REPORTS_DIR / "origin_audit.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text)
    long_counts(pat).to_csv(paths.REPORTS_DIR / "origin_met500_counts.csv", index=False)
    processed = paths.processed_dir()
    processed.mkdir(parents=True, exist_ok=True)
    pat.to_parquet(processed / "origin_met500_patients.parquet", index=False)
    tcga.to_parquet(processed / "origin_tcga_samples.parquet", index=False)
    (processed / "origin_audit.meta.json").write_text(
        json.dumps(
            {
                "built_at": datetime.now(UTC).isoformat(timespec="seconds"),
                "met500_patients": len(pat),
                "tcga_samples": len(tcga),
                "library_preference": list(sources.LIBRARY_PREFERENCE),
            },
            indent=2,
        )
        + "\n"
    )
    print(text)
    print(f"(saved to {out})")
