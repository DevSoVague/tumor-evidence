# Tissue of origin: data audit

Generated 2026-12-02 07:16 UTC by `te origin audit`. Counts only: no model was trained and no MET500 expression value was used except the unit check on the first 2,000 gene rows.

## Sources (all open, verified by download on Brev)

| source | where | files / pin |
|---|---|---|
| metastatic_solid_tumors_mich_2017 | cBioPortal datahub @ 86690e1ed9 | data_clinical_patient.txt, data_clinical_sample.txt, data_gene_panel_matrix.txt, data_mutations.txt, data_cna_hg19.seg |
| 17 x *_tcga_pan_can_atlas_2018 | cBioPortal datahub @ 5e7f0d2ab6 | data_clinical_sample.txt, data_gene_panel_matrix.txt, data_armlevel_cna.txt |
| met500_xena | https://ucscpublic.xenahubs.net/download/MET500/geneExpression/M.mx.log2.txt.gz | sha256 43617ad3d51a… |
| met500_xena | https://ucscpublic.xenahubs.net/download/MET500/geneExpression/M.meta.plus.txt | sha256 0769b9e1deb3… |
| tcga_mc3_xena | https://pancanatlas.xenahubs.net/download/mc3.v0.2.8.PUBLIC.xena.gz | sha256 50f6301defc8… |
| tcga_toil_xena | https://toil.xenahubs.net/download/tcga_RSEM_gene_fpkm.gz | sha256 f256e9808f40… |
| tcga_toil_xena | https://toil.xenahubs.net/download/probeMap/gencode.v23.annotation.gene.probemap | sha256 6783ea58791a… |

**Expression units.** MET500 (`M.mx.log2.txt.gz`) and TCGA (`tcga_RSEM_gene_fpkm.gz`) are both log2(FPKM + 0.001) rounded to 4 decimals, GENCODE v23 genes keyed by versioned Ensembl ID, GRCh38 + STAR. They differ in quantification (MET500: featureCounts, protein-coding genes only, capture FPKMs adjusted by the authors to look like polyA; TCGA: RSEM, all genes, polyA libraries), so values still must not be pooled raw; the day-6 plan (gene intersection + per-sample ranks) handles this.

| matrix | rows | min | median | max | at_floor |
|---|---|---|---|---|---|
| met500 | 2000 | -9.97 | 1.76 | 15.91 | 0.09 |
| toil | 2000 | -9.97 | -9.97 | 17.40 | 0.54 |

**Mutations.** MET500: cBioPortal MAF (WXS, GRCh37, Michigan pipeline). TCGA: MC3 public v0.2.8 (GRCh37). Different callers: restrict DNA features to coding non-silent calls in genes both cover, and treat TMB as cohort-specific.

## MET500 overview

- 868 RNA runs from 496 patients; 500 patients in cBioPortal (one metastatic biopsy each), 496 with RNA, 500 with WXS mutation calls, 496 with both.
- Runs per patient: {1: 124, 2: 372}; patient x library repeated: 0. **One run per patient is kept: polyA if the patient has one (TCGA is polyA), otherwise capture.**
- Runs in the annotation but not in the matrix: 0; matrix columns without annotation: 0.
- Xena `test` flag: 57 runs / 33 patients, all with an empty Xena `tissue` (mostly cohort MISC). Labels come from cBioPortal instead, so they are kept.
- Duplicate variant rows dropped: MET500 MAF 1, TCGA MC3 0.

## MET500 patients by group x modality

Groups come from cBioPortal CANCER_TYPE (+ OncoTree for hepatobiliary). *TCGA-like subtype* = an OncoTree code that the TCGA study also contains.

| group | TCGA | patients | RNA | RNA, TCGA-like subtype | polyA run | capture run | both libraries | mutations (WXS) | RNA + mutations |
|---|---|---|---|---|---|---|---|---|---|
| breast | BRCA | 91 | 91 | 91 | 66 | 91 | 66 | 91 | 91 |
| prostate | PRAD | 92 | 91 | 83 | 69 | 86 | 64 | 92 | 91 |
| lung_nsclc | LUAD+LUSC | 28 | 26 | 24 | 19 | 26 | 19 | 28 | 26 |
| esophagogastric | ESCA+STAD | 20 | 20 | 20 | 17 | 20 | 17 | 20 | 20 |
| sarcoma | SARC | 49 | 49 | 25 | 38 | 48 | 37 | 49 | 49 |
| bladder | BLCA | 16 | 16 | 11 | 14 | 16 | 14 | 16 | 16 |
| colorectal | COADREAD | 11 | 11 | 11 | 10 | 10 | 9 | 11 | 11 |
| cholangio | CHOL | 24 | 24 | 24 | 18 | 23 | 17 | 24 | 24 |
| liver_hcc | LIHC | 5 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| melanoma | SKCM | 13 | 13 | 12 | 12 | 12 | 11 | 13 | 13 |
| pancreas | PAAD | 13 | 13 | 8 | 11 | 11 | 9 | 13 | 13 |
| ovary | OV | 14 | 14 | 11 | 12 | 14 | 12 | 14 | 14 |
| head_neck | HNSC | 15 | 14 | 13 | 12 | 14 | 12 | 15 | 14 |
| adrenocortical | ACC | 8 | 8 | 8 | 7 | 8 | 7 | 8 | 8 |
| kidney | KIRC | 8 | 8 | 4 | 6 | 8 | 6 | 8 | 8 |
| other | - | 93 | 93 | 0 | 68 | 92 | 67 | 93 | 93 |

## MET500 patients with RNA by biopsy site

| group | liver | lymph_node | soft_tissue | lung | bone_marrow | skin | brain | other | total |
|---|---|---|---|---|---|---|---|---|---|
| breast | 36 | 20 | 9 | 2 | 11 | 6 | 3 | 4 | 91 |
| prostate | 15 | 36 | 8 | 1 | 26 | 1 | 1 | 3 | 91 |
| lung_nsclc | 3 | 12 | 4 | 5 | 0 | 0 | 1 | 1 | 26 |
| esophagogastric | 12 | 3 | 4 | 0 | 0 | 0 | 0 | 1 | 20 |
| sarcoma | 8 | 2 | 24 | 9 | 1 | 4 | 0 | 1 | 49 |
| bladder | 5 | 5 | 3 | 0 | 1 | 1 | 0 | 1 | 16 |
| colorectal | 3 | 2 | 4 | 1 | 0 | 0 | 0 | 1 | 11 |
| cholangio | 17 | 2 | 2 | 1 | 0 | 1 | 1 | 0 | 24 |
| liver_hcc | 2 | 0 | 3 | 0 | 0 | 0 | 0 | 0 | 5 |
| melanoma | 0 | 3 | 1 | 1 | 0 | 6 | 0 | 2 | 13 |
| pancreas | 6 | 2 | 1 | 3 | 1 | 0 | 0 | 0 | 13 |
| ovary | 2 | 4 | 4 | 2 | 1 | 0 | 0 | 1 | 14 |
| head_neck | 1 | 1 | 5 | 5 | 0 | 0 | 0 | 2 | 14 |
| adrenocortical | 3 | 1 | 2 | 1 | 0 | 0 | 0 | 1 | 8 |
| kidney | 2 | 2 | 0 | 1 | 2 | 0 | 1 | 0 | 8 |
| other | 19 | 18 | 21 | 14 | 2 | 4 | 8 | 7 | 93 |

## MET500 RNA library per patient

Columns = libraries available; *chosen* = the run kept (polyA first).

| group | capture | polyA | polyA+capture | chosen: capture | chosen: polyA |
|---|---|---|---|---|---|
| breast | 25 | 0 | 66 | 25 | 66 |
| prostate | 22 | 5 | 64 | 22 | 69 |
| lung_nsclc | 7 | 0 | 19 | 7 | 19 |
| esophagogastric | 3 | 0 | 17 | 3 | 17 |
| sarcoma | 11 | 1 | 37 | 11 | 38 |
| bladder | 2 | 0 | 14 | 2 | 14 |
| colorectal | 1 | 1 | 9 | 1 | 10 |
| cholangio | 6 | 1 | 17 | 6 | 18 |
| liver_hcc | 0 | 0 | 5 | 0 | 5 |
| melanoma | 1 | 1 | 11 | 1 | 12 |
| pancreas | 2 | 2 | 9 | 2 | 11 |
| ovary | 2 | 0 | 12 | 2 | 12 |
| head_neck | 2 | 0 | 12 | 2 | 12 |
| adrenocortical | 1 | 0 | 7 | 1 | 7 |
| kidney | 2 | 0 | 6 | 2 | 6 |
| other | 25 | 1 | 67 | 25 | 68 |

## MET500 subtypes (patients with RNA)

| group | RNA | TCGA-like | OncoTree codes (n) |
|---|---|---|---|
| breast | 91 | 91 | IDC 71, ILC 15, MBC 2, HEAD_NECK 1, IBC 1, BRCNOS 1 |
| prostate | 91 | 83 | PRAD 82, PRNE 8, PROSTATE 1 |
| lung_nsclc | 26 | 24 | LUAD 12, NSCLCPD 7, LUSC 4, ALUCA 1, CCLC 1, LUNG 1 |
| esophagogastric | 20 | 20 | ESCA 12, ESCC 5, STAD 2, SSRCC 1 |
| sarcoma | 49 | 25 | ULMS 8, MFH 5, LMS 5, SFT 4, DSRCT 4, DDLS 3, SYNS 3, ANGS 3, +14 other |
| bladder | 16 | 11 | BLCA 9, BLSC 2, SCBC 2, UCU 2, UA 1 |
| colorectal | 11 | 11 | COAD 9, READ 1, BOWEL 1 |
| cholangio | 24 | 24 | EHCH 12, IHCH 12 |
| liver_hcc | 5 | 5 | FLC 3, HCC 2 |
| melanoma | 13 | 12 | SKCM 12, HNMUCM 1 |
| pancreas | 13 | 8 | PAAD 8, PANET 4, SPN 1 |
| ovary | 14 | 11 | SOC 7, HGSOC 3, CCOV 2, LGSOC 1, OVARY 1 |
| head_neck | 14 | 13 | OCSC 6, HEAD_NECK 5, OPHSC 1, HNNE 1, SNSC 1 |
| adrenocortical | 8 | 8 | ACC 8 |
| kidney | 8 | 4 | CCRCC 4, RCC 2, CHRCC 1, CDRCC 1 |
| other | 93 | 0 | ACYC 8, ADNOS 7, EMCHS 5, GIST 5, PDC 5, GBM 5, PSCC 4, SCCNOS 4, +50 other |

The full group x OncoTree x biopsy site x library x modality table is in `reports/origin_met500_counts.csv`.

## TCGA PanCanAtlas candidate studies

RNA = sample barcode present in TOIL (10535 TCGA columns). MC3 = exome-sequenced (cBioPortal gene panel matrix) and present in the public MC3 file. The public MC3 set drops samples that failed its open-access filters, which hits OV, BRCA and COADREAD hardest (last-but-two column). Primary = SAMPLE_TYPE Primary.

| study | samples | metastasis | primary | primary + RNA | primary + MC3 | primary + RNA + MC3 | WXS, absent from public MC3 | patients >1 TOIL tumour column | subtypes, primary + RNA (n) |
|---|---|---|---|---|---|---|---|---|---|
| ACC | 92 | 0 | 92 | 76 | 91 | 76 | 0 | 0 | ACC 76 |
| BLCA | 411 | 0 | 411 | 406 | 409 | 404 | 1 | 0 | BLCA 406 |
| BRCA | 1084 | 0 | 1084 | 1078 | 785 | 779 | 281 | 7 | IDC 776, ILC 201, BRCNOS 75, IMMC 17, MBC 8, BRCA 1 |
| CHOL | 36 | 0 | 36 | 36 | 36 | 36 | 0 | 0 | IHCH 30, PHCH 4, CHOL 2 |
| COADREAD | 594 | 0 | 594 | 366 | 367 | 346 | 167 | 2 | COAD 241, READ 87, MACR 38 |
| ESCA | 182 | 0 | 182 | 178 | 182 | 178 | 0 | 1 | ESCC 91, ESCA 87 |
| HNSC | 523 | 0 | 523 | 513 | 502 | 492 | 13 | 2 | HNSC 513 |
| KIRC | 512 | 0 | 512 | 507 | 355 | 352 | 47 | 1 | CCRCC 507 |
| LIHC | 372 | 0 | 372 | 364 | 358 | 351 | 8 | 2 | HCC 361, FLC 3 |
| LUAD | 566 | 0 | 566 | 508 | 508 | 502 | 58 | 2 | LUAD 508 |
| LUSC | 487 | 0 | 487 | 481 | 464 | 458 | 20 | 0 | LUSC 481 |
| OV | 585 | 0 | 583 | 415 | 64 | 19 | 457 | 4 | SOC 415 |
| PAAD | 184 | 0 | 184 | 177 | 176 | 169 | 3 | 1 | PAAD 177 |
| PRAD | 494 | 0 | 494 | 491 | 491 | 488 | 3 | 1 | PRAD 491 |
| SARC | 255 | 0 | 255 | 252 | 234 | 231 | 21 | 4 | LMS 99, DDLS 57, MFH 50, MFS 25, SYNS 10, MPNST 9, DES 2 |
| SKCM | 448 | 367 | 81 | 75 | 77 | 75 | 0 | 2 | SKCM 75 |
| STAD | 440 | 0 | 440 | 411 | 436 | 407 | 0 | 0 | STAD 156, TSTAD 76, ISTAD 72, DSTAD 68, MSTAD 20, SSRCC 12, PSTAD 7 |

Patients with more than one primary sample in cBioPortal: 0. TCGA SKCM is mostly metastases (367 of 448 samples); a melanoma class trained on primaries only would have 75 samples with RNA.

## Gene overlap (expression)

| gene set | n |
|---|---|
| MET500 genes (rows) | 20979 |
| TCGA TOIL genes (rows) | 60498 |
| duplicate row IDs, MET500 / TOIL | 0 / 0 |
| shared, exact versioned Ensembl ID | 19063 |
| shared, Ensembl ID without version | 19063 |
| MET500 genes not in TOIL (versioned) | 1916 |
| MET500 genes with a symbol in the probe map | 19063 |
| shared gene symbols | 19036 |

The MET500-only IDs are absent from the GENCODE v23 probe map used by TOIL (no symbol either), so the gene intersection drops them. The ~19,000 shared genes are the candidate RNA feature space for day 6.

## Proposed classes (for review, not frozen)

| role | group | MET500 patients with RNA (TCGA-like subtype; top biopsy sites) | TCGA primaries with RNA (+ MC3) |
|---|---|---|---|
| in scope | breast | 91 (91 TCGA-like; liver 36, lymph_node 20, bone_marrow 11) | BRCA 1078 (779) |
| in scope | prostate | 91 (83 TCGA-like; lymph_node 36, bone_marrow 26, liver 15) | PRAD 491 (488) |
| in scope | sarcoma | 49 (25 TCGA-like; soft_tissue 24, lung 9, liver 8) | SARC 252 (231) |
| in scope | lung_nsclc | 26 (24 TCGA-like; lymph_node 12, lung 5, soft_tissue 4) | LUAD 508 (502) + LUSC 481 (458) |
| in scope | esophagogastric | 20 (20 TCGA-like; liver 12, soft_tissue 4, lymph_node 3) | ESCA 178 (178) + STAD 411 (407) |
| out of scope | cholangio | 24 (24 TCGA-like; liver 17, soft_tissue 2, lymph_node 2) | CHOL 36 (36) |
| out of scope | melanoma | 13 (12 TCGA-like; skin 6, lymph_node 3, lung 1) | SKCM 75 (75) |
| out of scope | bladder | 16 (11 TCGA-like; lymph_node 5, liver 5, soft_tissue 3) | BLCA 406 (404) |

MET500 patients with RNA: 277 in scope, 53 out of scope.

- **Rule applied:** a class needs >= ~20 MET500 patients with RNA and a TCGA primary cohort. Five groups pass: breast, prostate, sarcoma, lung (NSCLC) and esophagogastric (exactly 20, the weakest). Cholangiocarcinoma also has 24 but TCGA CHOL has only 36 primaries and 17 of the 24 MET500 cases are liver biopsies, so it would mostly test liver contamination; it is a better out-of-scope type.
- **Lung = LUAD + LUSC merged** into one NSCLC class (MET500 has 12 LUAD, 4 LUSC, 7 poorly differentiated). **Esophagogastric = TCGA ESCA + STAD**; MET500 has 12 esophageal adenocarcinomas, 5 squamous (ESCC), 3 gastric. ESCC may be confused with LUSC; report it, do not drop it.
- **Subtypes TCGA lacks** stay in the class but are reported separately: 8 neuroendocrine prostate (PRNE) and 24 sarcomas of subtypes absent from TCGA SARC (SFT, DSRCT, angiosarcoma, ...). Headline accuracy on TCGA-like subtypes (prostate 83, sarcoma 25), all-subtype numbers next to it.
- **Out of scope:** cholangio (24; liver-dominated, so read it together with the liver-gene ablation), melanoma (13; also sidesteps TCGA SKCM being 82% metastases) and bladder (16; a carcinoma TCGA covers well, so a harder test than melanoma). The remaining MET500 patients (colorectal 11, pancreas 13, ovary 14, head and neck 14, ACC 8, kidney 8, HCC 5, other 93) are neither trained nor in the headline out-of-scope set; they can be a secondary pooled out-of-scope check.
- **LIHC is not a class** (MET500 has 5 HCC anyway). Liver biopsies dominate breast (36/91), esophagogastric (12/20) and cholangio (17/24): the liver-gene ablation and the by-organ breakdown (liver, lymph node, soft tissue have usable n) matter.
- **One library per patient:** polyA when available, else capture (in scope: 209 polyA, 68 capture). Report results split by library; capture is the shifted one.
- **Alternatives if a class must change:** bladder (16) or colorectal (11) could replace esophagogastric, at fewer MET500 cases; melanoma (13) as a class would need TCGA SKCM primaries only (75 with RNA).
