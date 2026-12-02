# Tissue of origin: feature tables

Generated 2026-12-02 07:37 UTC by `te origin features`. No model was trained, nothing was fitted on MET500, and no MET500 label-vs-feature statistic was computed: this report has counts, a leakage check and a data-quality PCA (fit on TCGA, MET500 projected).

## Outputs (data/processed/)

| file | shape | content |
|---|---|---|
| origin_samples.parquet | 3956 rows | METADATA only: cohort, IDs, class, scope, TCGA study, OncoTree, TCGA-like subtype, biopsy site, library, run ID, has_rna, dna_measured |
| origin_rna.parquet | 3895 x 19063 | index sample_id; versioned Ensembl IDs; log2(FPKM+0.001) float32, raw (no normalisation, no gene selection) |
| origin_dna.parquet | 3600 x 300 | index sample_id; 299 driver genes int8 0/1 + `tmb_log10` (log10(1 + non-silent coding calls), cohort-specific); rows = DNA-measured only |

**Missing is not zero.** A sample with `dna_measured=False` has **no row** in origin_dna.parquet; a measured sample with no qualifying call has a row of zeros. Day 7 must join with `how="left"` and keep NaN as missing, never fill with 0. Per-sample ranks for RNA: `features.rank_transform` (rank / n genes, ties averaged; nothing fitted). Variance-based gene selection and scaling go inside the training folds.

## Exclusions: TCGA (training; in-scope studies only)

A sample is kept if it is a primary solid tumour (barcode type 01) with RNA (TOIL) or DNA (exome-sequenced and present in public MC3), one per patient (preferring RNA + DNA). The '-' columns count samples removed at or flagged by each step; 'no RNA' and 'no DNA' overlap, only 'neither' is dropped. The out-of-scope TCGA studies (CHOL, BLCA, SKCM) are not read: they are never trained.

| class | TCGA studies | cBioPortal samples | - not primary (type 01) | primary | - no RNA (not in TOIL) | - no DNA (not WXS or not in public MC3) | - neither | - duplicate patient | kept | RNA | DNA | RNA + DNA |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| breast | BRCA | 1084 | 0 | 1084 | 6 | 299 | 0 | 0 | 1084 | 1078 | 785 | 779 |
| prostate | PRAD | 494 | 0 | 494 | 3 | 3 | 0 | 0 | 494 | 491 | 491 | 488 |
| sarcoma | SARC | 255 | 0 | 255 | 3 | 21 | 0 | 0 | 255 | 252 | 234 | 231 |
| lung_nsclc | LUAD+LUSC | 1053 | 0 | 1053 | 64 | 81 | 52 | 0 | 1001 | 989 | 972 | 960 |
| esophagogastric | ESCA+STAD | 622 | 0 | 622 | 33 | 4 | 0 | 0 | 622 | 589 | 618 | 585 |

## Exclusions: MET500 (external test; all 500 patients kept)

Every MET500 patient is kept in the metadata (one biopsy each). RNA: one run per patient, polyA if available, else capture (`sources.choose_runs`). DNA: WXS-profiled and present in the cBioPortal MAF. Out-of-scope and other groups are never trained.

| group | scope | cBioPortal patients | - no RNA run | - no DNA (not WXS or not in MAF) | RNA | RNA polyA | RNA capture | DNA | RNA + DNA | RNA + DNA polyA | RNA + DNA capture | RNA, TCGA-like subtype |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| breast | in | 91 | 0 | 0 | 91 | 66 | 25 | 91 | 91 | 66 | 25 | 91 |
| prostate | in | 92 | 1 | 0 | 91 | 69 | 22 | 92 | 91 | 69 | 22 | 83 |
| sarcoma | in | 49 | 0 | 0 | 49 | 38 | 11 | 49 | 49 | 38 | 11 | 25 |
| lung_nsclc | in | 28 | 2 | 0 | 26 | 19 | 7 | 28 | 26 | 19 | 7 | 24 |
| esophagogastric | in | 20 | 0 | 0 | 20 | 17 | 3 | 20 | 20 | 17 | 3 | 20 |
| cholangio | out | 24 | 0 | 0 | 24 | 18 | 6 | 24 | 24 | 18 | 6 | 24 |
| bladder | out | 16 | 0 | 0 | 16 | 14 | 2 | 16 | 16 | 14 | 2 | 11 |
| melanoma | out | 13 | 0 | 0 | 13 | 12 | 1 | 13 | 13 | 12 | 1 | 12 |
| other (pooled: adrenocortical, colorectal, head_neck, kidney, liver_hcc, ovary, pancreas, other) | other | 167 | 1 | 0 | 166 | 131 | 35 | 167 | 166 | 131 | 35 | 60 |

## Final counts (class x cohort)

| class | scope | cohort | samples | RNA | DNA | RNA + DNA | RNA + DNA, polyA | RNA + DNA, capture |
|---|---|---|---|---|---|---|---|---|
| breast | in | tcga | 1084 | 1078 | 785 | 779 | - | - |
| breast | in | met500 | 91 | 91 | 91 | 91 | 66 | 25 |
| prostate | in | tcga | 494 | 491 | 491 | 488 | - | - |
| prostate | in | met500 | 92 | 91 | 92 | 91 | 69 | 22 |
| sarcoma | in | tcga | 255 | 252 | 234 | 231 | - | - |
| sarcoma | in | met500 | 49 | 49 | 49 | 49 | 38 | 11 |
| lung_nsclc | in | tcga | 1001 | 989 | 972 | 960 | - | - |
| lung_nsclc | in | met500 | 28 | 26 | 28 | 26 | 19 | 7 |
| esophagogastric | in | tcga | 622 | 589 | 618 | 585 | - | - |
| esophagogastric | in | met500 | 20 | 20 | 20 | 20 | 17 | 3 |
| cholangio | out | met500 | 24 | 24 | 24 | 24 | 18 | 6 |
| bladder | out | met500 | 16 | 16 | 16 | 16 | 14 | 2 |
| melanoma | out | met500 | 13 | 13 | 13 | 13 | 12 | 1 |
| other (pooled) | other | met500 | 167 | 166 | 167 | 166 | 131 | 35 |

## Genes

- RNA: TOIL 60498 rows, MET500 20979 rows; **19063 shared versioned Ensembl IDs kept**; dropped 41435 TOIL-only and 1916 MET500-only IDs.
- RNA missing values in the kept matrix: 0.
- DNA: 299 driver genes from Bailey et al. 2018 (Cell) Table S1, pinned in `configs/driver_genes_bailey2018.txt` (source URL + sha256 in its header). Chosen from TCGA MC3 by the original authors; no MET500 data was used to choose or drop genes. All are kept, including those never mutated in a cohort (below).
- Variant classes used in both cohorts: Frame_Shift_Del, Frame_Shift_Ins, In_Frame_Del, In_Frame_Ins, Missense_Mutation, Nonsense_Mutation, Nonstop_Mutation, Splice_Site, Translation_Start_Site. Duplicate variant rows dropped: {'MET500 MAF': 1, 'TCGA MC3': 0}.

| variant class | TCGA MC3 | MET500 MAF | used |
|---|---|---|---|
| Missense_Mutation | 1540290 | 66160 | yes |
| Nonsense_Mutation | 120847 | 4340 | yes |
| Frame_Shift_Del | 74267 | 6726 | yes |
| Splice_Site | 38220 | 3163 | yes |
| Frame_Shift_Ins | 21620 | 1622 | yes |
| In_Frame_Del | 8476 | 1359 | yes |
| Translation_Start_Site | 2183 | 126 | yes |
| Nonstop_Mutation | 1610 | 92 | yes |
| In_Frame_Ins | 751 | 612 | yes |
| Silent | 628530 | 137 | no |
| 3'UTR | 242913 | 195 | no |
| Intron | 87486 | 1322 | no |
| 5'UTR | 67094 | 126 | no |
| RNA | 41226 | 589 | no |
| 3'Flank | 18286 | 135 | no |
| 5'Flank | 13376 | 206 | no |
| large deletion | 160 | 0 | no |
| IGR | 0 | 54 | no |
| Splice_Region | 0 | 105 | no |

MET500's MAF has almost no Silent calls (the Michigan pipeline filtered them), and Splice_Region / 'large deletion' exist in one file only: all excluded, so both cohorts use the same nine classes. Capture kits and callers still differ, so `tmb_log10` must be standardised within each cohort.

## Leakage check

Programmatic assertions in `features.run` (the command fails if any is violated):

- PASS: every RNA feature column is a shared versioned Ensembl ID (`^ENSG(\d{11}|R\d{10})\.\d+$`); every DNA column is a pinned driver gene or `tmb_log10`.
- PASS: no feature column name equals a metadata column name or any metadata value (sample / patient / run IDs, OncoTree codes, diagnosis text, biopsy sites, libraries, studies, cohort names) or contains a metadata word (sample, patient, cohort, study, oncotree, biopsy, site, library, diagnos, cancer_type, label, scope, run_id).
- NOTE: feature names that coincide with a metadata value (allowed, since the column is a pinned feature whose values come from the assay): `ATM` (metadata column oncotree; 1 sample(s)).
- PASS: sample_id is the parquet index of both feature tables, not a column; all feature dtypes are numeric; metadata is only in origin_samples.parquet.
- PASS: the RNA rows are exactly the samples with `has_rna`, the DNA rows exactly those with `dna_measured`.

### Pipeline-artifact candidates (counted, not dropped)

- RNA genes at the log2(0.001) floor in > 95% of **TCGA** samples but not of MET500: **354** (MET500 floor share < 50%: 12). Examples: SPO11, DEFB127, OR1I1, MT4, LGALS13, NPVF, SPACA1, IFNA6, TAS2R7, ATXN3L, ANKRD60, CST8, +342 more.
- RNA genes at the floor in > 95% of **MET500** samples but not of TCGA: **101** (TCGA floor share < 50%: 24). Examples: VCY1B, VCY, CDY2B, GDF1, GNAT2, KCNA6, CCDC103, TSPY2, HSFY2, CDY1, HSFY1, SFT2D3, +89 more. Of these, 0 are PAR_Y copies (ENSGR IDs) and most others belong to multi-copy families (USP17L, CT45/CT47, GAGE12, PRR20): reads that map to several copies are dropped by MET500's featureCounts but shared out by TCGA's RSEM. Core chrY genes (RPS4Y1, DDX3Y, KDM5D, UTY, ...) are not affected.
- RNA genes constant within TCGA: 62; within MET500: 101; in both: 33.
- Driver genes never mutated in MET500 but mutated in TCGA: 13 (ACVR1, BCL2, BCL2L11, BTG2, CBWD3, CYSLTR2, H3F3A, HLA-A, HLA-B, MUC6, PTMA, RRAS2, TMSB4X); 12 of them never appear in the MET500 MAF under any class (checked by hand for current HGNC aliases such as H3-3A: none found), so these are zero counts in 500 exomes, not symbol mismatches (HLA-A/B may be filtered by the MET500 caller). Never mutated in TCGA but in MET500: 0; in neither: 0.
- These are the genes a model could use to tell the cohorts apart for technical reasons. Day 7 decides whether to drop them (e.g. require < 95% floor in TCGA training folds) and the liver-gene ablation handles the biopsy-organ signal.

## PCA data-quality check

![PCA](origin_pca.png)

Per-sample ranks of the 19063 shared genes; the 2000 highest-variance genes, the centring and the 10-component PCA are all fit on the TCGA training samples only, and MET500 is projected. Explained TCGA variance PC1-PC4: 16.2%, 11.0%, 8.4%, 6.8%. Cohort-level shift of the MET500 projections (no labels used):

| samples | n | PC1 shift (TCGA SD) | PC2 shift (TCGA SD) | PC3 shift (TCGA SD) | PC4 shift (TCGA SD) | beyond TCGA 99th pct distance |
|---|---|---|---|---|---|---|
| TCGA (reference) | 3399 | 0 | 0 | 0 | 0 | 1% |
| MET500 capture | 112 | -0.13 | -0.13 | 0.02 | -0.92 | 1% |
| MET500 polyA | 384 | -0.06 | -0.06 | 0.03 | -0.75 | 2% |

- MET500 capture (n=112): largest mean shift on PC4 (-0.92 TCGA SD); 1% lie beyond the distance that contains 99% of TCGA samples.
- MET500 polyA (n=384): largest mean shift on PC4 (-0.75 TCGA SD); 2% lie beyond the distance that contains 99% of TCGA samples.
- Reading: a shift near 0 and a small share beyond the TCGA 99% distance mean the projected MET500 samples sit inside the TCGA cloud; a large share means a cohort or library offset that the rank transform did not remove. See the figure for the class panel; no MET500 class statistic is computed here.

## Runtime

Total 103.9 s; peak RSS 3046 MB. Steps: read mutations 6.5 s, sample tables 1.0 s, gene IDs 13.7 s, TOIL subset 64.6 s, MET500 subset 1.6 s, DNA features 0.3 s, checks 0.8 s, PCA 9.7 s, write parquet 5.7 s.
