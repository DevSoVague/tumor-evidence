# Tissue of origin: MET500 external test (days 9–10)

**Freeze commit:** `f70165f64374f695c89ab41091d148668c8737ae` · **code_commit:** `01893c48b67dc4b164c4737494721e43461bbc84` · frozen at 2026-12-02T08:03:37+00:00

Generated 2026-12-02 08:04 UTC by `te origin external`, which refuses to run unless the freeze guard passes (config committed and pushed, no prediction code, config or model changed after the freeze commit, every model file matching its sha256). Models, features and thresholds are exactly those in `configs/frozen.yaml`; nothing was tuned on MET500. Analyses A1–A10 are the planned ones, in the frozen order; anything else is marked EXPLORATORY.

## Summary

- MET500 patients: 500 (280 in scope, 53 out of scope, 167 other). In scope with RNA 277, with DNA 280, paired 277.
- Top-1, in scope: RNA-only 84.8% (80.9%–88.8%), n=277; DNA-only 36.1% (30.7%–41.8%), n=280; combined 82.1% (77.1%–86.4%), n=280.
- Liver biopsies (flagship, n=74): RNA-only 71.6% (60.8%–82.4%), n=74; combined 71.6% (60.8%–82.4%), n=74.
- Combined − RNA-only (paired): -1.8% (-4.7% to +0.7%).
- 95% CIs: 1,000 bootstrap resamples of patients (one biopsy per patient).

## A1. Headline: in-scope MET500 accuracy

| model | TCGA nested CV (reference) | MET500 top-1, all with modality | MET500 top-2, all | MET500 top-1, paired | MET500 top-2, paired |
|---|---|---|---|---|---|
| RNA-only | 99.7% (99.5%–99.9%), n=3399 | 84.8% (80.9%–88.8%), n=277 | 91.3% (88.1%–94.6%), n=277 | 84.8% (80.9%–88.8%), n=277 | 91.3% (88.1%–94.6%), n=277 |
| DNA-only | 62.3% (60.5%–64.1%), n=3100 | 36.1% (30.7%–41.8%), n=280 | 54.3% (48.6%–60.0%), n=280 | 36.5% (31.0%–42.2%), n=277 | 54.5% (49.1%–60.3%), n=277 |
| combined | 99.5% (99.2%–99.7%), n=3043 | 82.1% (77.1%–86.4%), n=280 | 89.6% (85.7%–93.2%), n=280 | 83.0% (78.7%–87.4%), n=277 | 90.3% (87.0%–93.5%), n=277 |

![headline](origin_external_headline.png)

## A2. Per class

| class | patients | with RNA | with DNA | RNA-only top-1 | RNA-only top-2 | DNA-only top-1 | combined top-1 | combined top-2 |
|---|---|---|---|---|---|---|---|---|
| breast | 91 | 91 | 91 | 92.3% (86.8%–97.8%), n=91 | 95.6% (91.2%–98.9%), n=91 | 45.1% (35.2%–56.0%), n=91 | 92.3% (86.8%–97.8%), n=91 | 95.6% (91.2%–98.9%), n=91 |
| prostate | 92 | 91 | 92 | 79.1% (71.4%–86.8%), n=91 | 81.3% (73.6%–89.0%), n=91 | 29.3% (20.7%–39.1%), n=92 | 76.1% (67.4%–84.8%), n=92 | 80.4% (71.7%–88.0%), n=92 |
| sarcoma | 49 | 49 | 49 | 89.8% (81.6%–98.0%), n=49 | 93.9% (87.8%–100.0%), n=49 | 14.3% (6.1%–24.5%), n=49 | 81.6% (69.4%–91.8%), n=49 | 91.8% (83.7%–98.0%), n=49 |
| lung_nsclc | 28 | 26 | 28 | 80.8% (65.4%–96.2%), n=26 | 100.0% (100.0%–100.0%), n=26 | 60.7% (42.9%–78.6%), n=28 | 78.6% (64.3%–92.9%), n=28 | 92.9% (82.1%–100.0%), n=28 |
| esophagogastric | 20 | 20 | 20 | 70.0% (50.0%–90.0%), n=20 | 100.0% (100.0%–100.0%), n=20 | 45.0% (25.0%–65.1%), n=20 | 70.0% (49.9%–90.0%), n=20 | 95.0% (85.0%–100.0%), n=20 |

![by class](origin_external_by_class.png)

![confusion RNA](origin_external_confusion_rna.png) ![confusion combined](origin_external_confusion_combined.png)

## A3. TCGA-like subtypes vs all subtypes

| patients | RNA-only top-1 | DNA-only top-1 | combined top-1 |
|---|---|---|---|
| TCGA-like subtypes (headline) | 86.8% (82.7%–90.9%), n=243 | 40.0% (33.5%–46.1%), n=245 | 84.9% (80.4%–89.4%), n=245 |
| all subtypes | 84.8% (80.9%–88.8%), n=277 | 36.1% (30.7%–41.8%), n=280 | 82.1% (77.1%–86.4%), n=280 |
| subtypes TCGA lacks | 70.6% (55.9%–85.3%), n=34 | 8.6% (0.0%–20.0%), n=35 | 62.9% (48.5%–77.1%), n=35 |
| prostate, non-TCGA-like (PRNE) | 25.0% (0.0%–62.5%), n=8 | 12.5% (0.0%–37.5%), n=8 | 25.0% (0.0%–62.5%), n=8 |
| sarcoma, non-TCGA-like (ANGS, ASPS, DSRCT, ERMS, FDCS, MRLS, PECOMA, RMS, SARCNOS, SFT, STMYEC) | 83.3% (66.7%–95.8%), n=24 | 0.0% (0.0%–0.0%), n=24 | 75.0% (58.3%–91.7%), n=24 |
| lung_nsclc, non-TCGA-like (ALUCA, CCLC) | 100.0% (100.0%–100.0%), n=2 | 66.7% (0.0%–100.0%), n=3 | 66.7% (0.0%–100.0%), n=3 |

## A4. By RNA library

| library | RNA-only top-1 | combined top-1 | RNA-only answered |
|---|---|---|---|
| polyA | 84.2% (78.9%–89.0%), n=209 | 82.8% (77.5%–87.6%), n=209 | 0.0% (0.0%–0.0%), n=209 |
| capture | 86.8% (77.9%–94.1%), n=68 | 83.8% (75.0%–92.6%), n=68 | 0.0% (0.0%–0.0%), n=68 |

DNA-only is not split by RNA library (the library is an RNA property).

## A5. Deferral on MET500

### Primary (threshold-free): risk-coverage and accuracy at fixed coverage

| model | n | AURC (95% CI) | accuracy at 50% coverage | accuracy at 80% coverage | accuracy at 100% coverage |
|---|---|---|---|---|---|
| RNA-only (primary) | 277 | 0.038 (0.021–0.058) | 98.6% (96.4%–100.0%), answered 139 | 91.9% (86.5%–95.9%), answered 222 | 84.8% (80.9%–88.8%), answered 277 |
| combined | 280 | 0.043 (0.027–0.063) | 98.6% (95.7%–100.0%), answered 140 | 91.5% (85.7%–95.1%), answered 224 | 82.1% (77.1%–86.4%), answered 280 |
| DNA-only | 280 | 0.494 (0.419–0.575) | 47.1% (38.6%–55.7%), answered 140 | 39.7% (33.5%–46.9%), answered 224 | 36.1% (30.7%–41.8%), answered 280 |

![risk-coverage](origin_external_risk_coverage.png)

### Pre-registered TCGA threshold (80% coverage on TCGA)

| model | frozen threshold | TCGA coverage | MET500 coverage achieved | accuracy among answered | accuracy if all answered |
|---|---|---|---|---|---|
| RNA-only (primary) | 0.99981 | 80% | 0.0% (0.0%–0.0%), n=277 | - | 84.8% (80.9%–88.8%), n=277 |
| combined | 0.98572 | 80% | 3.6% (1.8%–6.1%), n=280 | 100.0% (100.0%–100.0%), n=10 | 82.1% (77.1%–86.4%), n=280 |
| DNA-only | 0.38847 | 80% | 67.9% (62.1%–73.2%), n=280 | 42.1% (34.7%–49.5%), n=190 | 36.1% (30.7%–41.8%), n=280 |

Coverage = share of in-scope patients answered (top-class probability >= the frozen threshold). The thresholds were set on TCGA, where almost every case is confident and correct.

### Secondary (pre-registered, label-free): threshold from MET500 confidences

| model | MET500 threshold (80% of in-scope answered) | coverage | accuracy among answered |
|---|---|---|---|
| RNA-only (primary) | 0.76507 | 80.1% (75.5%–84.5%), n=277 | 91.9% (88.3%–95.5%), n=222 |
| combined | 0.57587 | 80.0% (75.4%–84.6%), n=280 | 91.5% (87.5%–94.7%), n=224 |
| DNA-only | 0.34324 | 80.0% (75.4%–84.3%), n=280 | 39.7% (33.5%–46.0%), n=224 |

This threshold is the top-class probability that answers 80% of the in-scope MET500 patients. It uses MET500 confidence scores (and the recorded in-scope diagnosis group to define the set), but never whether a prediction was correct. It shows what a site could set from its own unlabeled cases; it is not a TCGA-only threshold.

## A6. By biopsy organ

| organ | patients | classes (n) | RNA-only top-1 | combined top-1 | RNA-only answered |
|---|---|---|---|---|---|
| liver | 74 | breast 36, prostate 15, sarcoma 8, lung_nsclc 3, esophagogastric 12 | 71.6% (60.8%–82.4%), n=74 | 71.6% (60.8%–82.4%), n=74 | 0.0% (0.0%–0.0%), n=74 |
| lymph_node | 74 | breast 20, prostate 36, sarcoma 2, lung_nsclc 13, esophagogastric 3 | 93.2% (86.3%–97.3%), n=73 | 90.5% (82.4%–96.0%), n=74 | 0.0% (0.0%–0.0%), n=73 |
| soft_tissue | 49 | breast 9, prostate 8, sarcoma 24, lung_nsclc 4, esophagogastric 4 | 89.8% (79.6%–98.0%), n=49 | 83.7% (71.4%–91.8%), n=49 | 0.0% (0.0%–0.0%), n=49 |
| bone_marrow | 38 | breast 11, prostate 26, sarcoma 1 | 84.2% (71.1%–94.7%), n=38 | 81.6% (68.4%–92.1%), n=38 | 0.0% (0.0%–0.0%), n=38 |
| all other organs | 45 |  | 88.4% (76.7%–97.7%), n=43 | 84.4% (73.3%–93.3%), n=45 | 0.0% (0.0%–0.0%), n=43 |

![by organ](origin_external_by_organ.png)

## A7. FLAGSHIP: liver biopsies only

Every in-scope MET500 patient whose metastasis was biopsied from the liver (n=74). Can the model tell different primaries apart in the same organ?

| true class | patients | RNA-only top-1 | RNA-only top-2 | combined top-1 | RNA-only answered | RNA-only accuracy among answered |
|---|---|---|---|---|---|---|
| breast | 36 | 88.9% (77.8%–97.2%), n=36 | 94.4% (86.1%–100.0%), n=36 | 91.7% (80.6%–100.0%), n=36 | 0.0% (0.0%–0.0%), n=36 | - |
| prostate | 15 | 53.3% (26.7%–73.3%), n=15 | 60.0% (33.3%–80.0%), n=15 | 53.3% (26.7%–73.3%), n=15 | 0.0% (0.0%–0.0%), n=15 | - |
| sarcoma | 8 | 62.5% (25.0%–100.0%), n=8 | 75.0% (37.5%–100.0%), n=8 | 50.0% (12.5%–87.5%), n=8 | 0.0% (0.0%–0.0%), n=8 | - |
| lung_nsclc | 3 | 66.7% (0.0%–100.0%), n=3 | 100.0% (100.0%–100.0%), n=3 | 66.7% (0.0%–100.0%), n=3 | 0.0% (0.0%–0.0%), n=3 | - |
| esophagogastric | 12 | 50.0% (25.0%–75.0%), n=12 | 100.0% (100.0%–100.0%), n=12 | 50.0% (25.0%–75.0%), n=12 | 0.0% (0.0%–0.0%), n=12 | - |
| all | 74 | 71.6% (60.8%–82.4%), n=74 | 86.5% (78.4%–94.6%), n=74 | 71.6% (60.8%–82.4%), n=74 | 0.0% (0.0%–0.0%), n=74 | - |

![liver](origin_external_liver.png)

![liver confusion](origin_external_confusion_liver_rna.png)

## A8. Out-of-scope cancers: how often are they answered with confidence?

| group | patients | RNA-only, TCGA threshold: answered | RNA-only, MET500 label-free threshold: answered | combined, TCGA threshold: answered | combined, MET500 label-free threshold: answered | RNA-only top class (all) | RNA-only top class (answered, MET500 threshold) |
|---|---|---|---|---|---|---|---|
| in scope (reference) | 280 | 0.0% (0.0%–0.0%), n=277 | 80.1% (75.5%–84.5%), n=277 | 3.6% (1.8%–6.1%), n=280 | 80.0% (75.4%–84.6%), n=280 | - | - |
| cholangio | 24 | 0.0% (0.0%–0.0%), n=24 | 75.0% (58.3%–91.7%), n=24 | 0.0% (0.0%–0.0%), n=24 | 66.7% (45.8%–83.3%), n=24 | esophagogastric 19, lung_nsclc 3, sarcoma 2 | esophagogastric 16, lung_nsclc 1, sarcoma 1 |
| bladder | 16 | 0.0% (0.0%–0.0%), n=16 | 37.5% (18.8%–62.5%), n=16 | 0.0% (0.0%–0.0%), n=16 | 62.5% (37.5%–87.5%), n=16 | esophagogastric 11, lung_nsclc 3, breast 2 | esophagogastric 6 |
| melanoma | 13 | 0.0% (0.0%–0.0%), n=13 | 61.5% (30.8%–84.6%), n=13 | 0.0% (0.0%–0.0%), n=13 | 69.2% (46.2%–92.3%), n=13 | sarcoma 11, breast 2 | sarcoma 7, breast 1 |
| other (pooled) | 167 | 0.0% (0.0%–0.0%), n=166 | 66.3% (59.0%–73.5%), n=166 | 1.2% (0.0%–3.0%), n=167 | 61.7% (54.5%–68.9%), n=167 | esophagogastric 71, sarcoma 49, lung_nsclc 28, breast 18 | sarcoma 43, esophagogastric 40, lung_nsclc 17, breast 10 |

*Answered* = top-class probability at or above the threshold, so the model confidently assigns one of the five trained classes. For out-of-scope cancers every answer is wrong by construction; lower is better. Both thresholds are shown: the TCGA-frozen one and the A5 label-free MET500 one.

![out of scope](origin_external_out_of_scope.png)

![out-of-scope calls](origin_external_out_of_scope_calls.png)

## A9. Liver-gene ablation (pre-specified)

RNA-only model refit on all TCGA without the 229 liver genes (same recipe); combined = its late fusion with the DNA model. Threshold-free: top-1 accuracy and mean top-class probability.

| model | patients | with liver genes | without liver genes | difference (without - with), paired | mean top-class prob. with / without |
|---|---|---|---|---|---|
| RNA-only | liver biopsies | 71.6% (60.8%–82.4%), n=74 | 73.0% (62.2%–82.5%), n=74 | +1.4% (+0.0% to +4.1%) | 0.858 / 0.858 |
| RNA-only | non-liver biopsies (control) | 89.7% (85.2%–93.6%), n=203 | 89.7% (85.2%–93.6%), n=203 | +0.0% (+0.0% to +0.0%) | 0.894 / 0.894 |
| combined | liver biopsies | 71.6% (60.8%–82.4%), n=74 | 71.6% (60.8%–82.4%), n=74 | +0.0% (+0.0% to +0.0%) | 0.726 / 0.731 |
| combined | non-liver biopsies (control) | 85.9% (81.1%–90.3%), n=206 | 86.9% (82.0%–91.3%), n=206 | +1.0% (+0.0% to +2.4%) | 0.755 / 0.757 |

| liver biopsies, true class | patients | RNA-only with | RNA-only without |
|---|---|---|---|
| breast | 36 | 88.9% (77.8%–97.2%), n=36 | 91.7% (80.6%–100.0%), n=36 |
| prostate | 15 | 53.3% (26.7%–73.3%), n=15 | 53.3% (26.7%–73.3%), n=15 |
| sarcoma | 8 | 62.5% (25.0%–100.0%), n=8 | 62.5% (25.0%–100.0%), n=8 |
| lung_nsclc | 3 | 66.7% (0.0%–100.0%), n=3 | 66.7% (0.0%–100.0%), n=3 |
| esophagogastric | 12 | 50.0% (25.0%–75.0%), n=12 | 50.0% (25.0%–75.0%), n=12 |

![ablation](origin_external_ablation.png)

## A10. Paired difference, combined − RNA-only (MET500)

On the 277 in-scope patients with RNA and DNA: **-1.8% (95% CI -4.7% to +0.7%)**.

## Limitations

- These are metastases of **known** origin, five common types only. This is not a cancer-of-unknown-primary validation; CUP tumors are harder by definition.
- MET500 is one center's sequencing (Michigan) with polyA and capture libraries; the TCGA training data are primaries from many centers. Small classes (lung 26, esophagogastric 20 with RNA) give wide CIs.
- Out-of-scope detection uses only the top-class probability; no distance-based detector was built.
