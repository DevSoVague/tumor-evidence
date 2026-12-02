# EXPLORATORY: I-SPY 2 — does ERBB2 RNA or HER2 protein agree better with clinical HER2?

**Status: exploratory, post hoc.** Added after the HER2 benchmark was finished, as an
independent third cohort. Nothing here changes `reports/her2_benchmark.md` or any frozen
path. Generated 2026-12-02 16:23 UTC by `python -m tumor_evidence.exploratory.ispy2` (37 s).
I-SPY 2 has no copy-number data, so only RNA vs protein can be tested.

## Result in brief

- 736 patients (224 HER2+) have ERBB2 RNA, total HER2 protein and clinical HER2.
- Alone, protein − RNA AUC = +0.012 (-0.003 to +0.028): no clear difference (CI includes 0). On TCGA strict, protein lost to RNA; here it does not.
- Adding protein to RNA (cross-validated): AUC +0.012 (+0.003 to +0.021), balanced
  accuracy +0.005 (-0.007 to +0.016).
- RNA-uncertain tumors (n=119, 41
  HER2+): balanced accuracy RNA + protein − RNA = +0.020 (-0.042 to +0.085).

## Data

| source | contents used |
|---|---|
| [GSE196093](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196093) (RPPA SubSeries of [GSE196096](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196096)) | series matrix: normalized LCM-RPPA (139 endpoints) + `her2`, `hr`, `pcr`, `arm` per patient |
| [GPL28470](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL28470) | endpoint annotation: `ERBB2.total` = Dako A0485 (total HER2); `ERBB2.Y1248`, `ERBB2.Y877` = phospho |
| [GSE194040](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194040) (mRNA SubSeries) | gene-level, ComBat-adjusted Agilent 44K matrix (`ERBB2` row); series matrices for the label cross-check |

URLs, byte counts and sha256 are in `data/raw/ispy2/MANIFEST.json`.

| step | patients |
|---|---|
| with RPPA (GSE196093) | 736 |
| with mRNA (GSE194040, unique patients) | 987 |
| RPPA patients also in the mRNA matrix | 736 |
| RPPA patients with a HER2 label (0/1) | 736 |
| HER2 label differs between the RPPA and mRNA releases | 0 |
| **RNA + total protein + clinical HER2** | **736** (224 HER2+, 512 HER2−) |

HR+ 402, HR− 334. One patient (629606) has two arrays
(one per platform) in the mRNA matrix; the two values are averaged. Raw values are used for the
AUCs (log2 array signal; RPPA as released, standardized per array); robust z-scores within
I-SPY 2 feed the logistic models.

## 1. Each assay alone vs clinical HER2 (threshold-free)

| assay | n | HER2+ | AUC (95% CI) |
|---|---|---|---|
| ERBB2 RNA | 736 | 224 | 0.933 (0.908 to 0.955) |
| HER2 total protein (RPPA) | 736 | 224 | 0.945 (0.922 to 0.964) |
| **paired difference, protein − RNA** | 736 | 224 | **+0.012 (-0.003 to +0.028)** |

CIs: 1000 bootstrap resamples of patients (percentile); the paired difference resamples
the same patients for both assays.

Phospho-HER2 (recorded separately, not used in the models):

| endpoint | n | HER2+ | AUC (95% CI) |
|---|---|---|---|
| ERBB2.Y1248 (phospho) | 736 | 224 | 0.887 (0.858 to 0.915) |
| ERBB2.Y877 (phospho) | 733 | 223 | 0.715 (0.671 to 0.756) |

## 2. Reveal question: does protein add to RNA?

Logistic regression (standardize + L2, C=1; the HER2 benchmark's model), 5-fold
stratified CV over patients (seed 0), out-of-fold predictions.

### All patients

| model | n | HER2+ | out-of-fold AUC (95% CI) | balanced acc at 0.5 (95% CI) | sens | spec |
|---|---|---|---|---|---|---|
| RNA only | 736 | 224 | 0.932 (0.907 to 0.955) | 0.878 (0.847 to 0.905) | 0.78 | 0.97 |
| protein only | 736 | 224 | 0.944 (0.920 to 0.964) | 0.881 (0.854 to 0.909) | 0.77 | 0.99 |
| RNA + protein | 736 | 224 | 0.944 (0.921 to 0.964) | 0.883 (0.855 to 0.909) | 0.78 | 0.99 |

Paired, RNA + protein − RNA only: out-of-fold AUC +0.012 (+0.003 to +0.021);
balanced accuracy +0.005 (-0.007 to +0.016).

### RNA-uncertain tumors (0.2 < out-of-fold P(HER2+ | RNA) < 0.8)

| model | n | HER2+ | out-of-fold AUC (95% CI) | balanced acc at 0.5 (95% CI) | sens | spec |
|---|---|---|---|---|---|---|
| RNA only | 119 | 41 | 0.742 (0.632 to 0.837) | 0.710 (0.613 to 0.794) | 0.56 | 0.86 |
| protein only | 119 | 41 | 0.854 (0.780 to 0.914) | 0.737 (0.652 to 0.814) | 0.51 | 0.96 |
| RNA + protein | 119 | 41 | 0.852 (0.775 to 0.910) | 0.730 (0.637 to 0.809) | 0.54 | 0.92 |

Paired balanced accuracy, RNA + protein − RNA only: **+0.020 (-0.042 to +0.085)**.

This group was selected on the RNA model's own probability, so RNA's AUC inside it is held
down by construction; compare balanced accuracy (the same patients, the same 0.5 cut) rather
than the AUC column.

Calls in this group (rows: RNA-only call; columns: RNA + protein call):

| RNA only | + | - |
|---|---|---|
| RNA says + | 23 | 11 |
| RNA says - | 5 | 80 |

Of the 16 calls that changed in this group (n=119), adding protein turned **10 wrong calls into right ones** and **6 right calls into wrong ones**. Across all 736 patients: 18 calls changed, 12 fixed, 6 broken.

## 3. Comparison with the HER2 benchmark cohorts

Single assay alone vs clinical HER2 (recomputed here from data/processed/her2_tumors.parquet with the same code).

| cohort | n | HER2+ | AUC RNA | AUC protein | protein - RNA |
|---|---|---|---|---|---|
| TCGA strict | 459 | 88 | 0.934 (0.898 to 0.963) | 0.860 (0.807 to 0.910) | -0.074 (-0.119 to -0.035) |
| CPTAC 2020 | 95 | 13 | 0.957 (0.884 to 1.000) | 0.955 (0.841 to 1.000) | -0.002 (-0.080 to +0.063) |
| **I-SPY 2** | 736 | 224 | 0.933 (0.908 to 0.955) | 0.945 (0.922 to 0.964) | +0.012 (-0.003 to +0.028) |

| cohort | RNA | protein | labels | population |
|---|---|---|---|---|
| TCGA strict | RNA-seq (bulk) | RPPA (bulk) | clinical IHC/FISH, internally consistent records only | surgical primaries, all stages |
| CPTAC 2020 | RNA-seq (bulk) | mass-spec (TMT) | centrally reviewed | surgical primaries |
| I-SPY 2 | Agilent 44K arrays (bulk, ComBat across 2 platforms) | RPPA on laser-capture-microdissected tumor epithelium | trial HER2 status (1/0); IHC/FISH, see limitations | high-risk early-stage, neoadjuvant trial, pretreatment biopsies |

![I-SPY 2 ROC and RNA vs protein](her2_ispy2.png)

## Limitations

- **Exploratory and post hoc.** Chosen after the TCGA/CPTAC results; one look, no tuning.
- **How clinical HER2 was decided is not in the GEO record** (only `her2: 1/0`). Wolf et al.
  2022 (Cancer Cell, PMID 35623341) define HER2+ as "IHC 3+ or FISH+ as currently defined in
  the trial"; the I-SPY 2 neratinib report (Park et al., NEJM 2016) says HER2 was assessed by
  IHC, FISH **and TargetPrint**, an Agilent-microarray ERBB2 mRNA assay. If TargetPrint ever
  decided a label, the RNA measure here (also Agilent arrays) has a built-in advantage. We
  could not tell from public records whether it did, or whether testing was local or central.
- **Platforms differ from TCGA/CPTAC:** expression arrays (two Agilent designs merged by ComBat)
  instead of RNA-seq; RPPA on **laser-capture-microdissected tumor epithelium**, while RNA is
  from the bulk biopsy. Microdissection may help protein (less stroma), so this is not a
  like-for-like tissue comparison.
- RPPA was standardized per array after resampling to a fixed receptor-subtype mix (HR/HER2),
  so the normalization used the HER2 labels' prevalence (not individual labels).
- **Population:** high-risk, early-stage tumors in a neoadjuvant trial (HR+/HER2− tumors
  with low MammaPrint risk were not eligible); HER2+ is 30% here vs 19% in TCGA
  strict. Prevalence changes balanced accuracy's meaning less than AUC's, but the case mix
  differs.
- **Missing data:** RPPA exists only for 8 of 10 arms (no ganitumab or ganetespib arms), so
  251 patients with arrays are not scored. No equivocal HER2
  category, IHC score or FISH ratio is released, so a TCGA-style "strict" label is impossible.
- Bootstrap CIs ignore the CV fitting variance; the RNA-uncertain group is small.
