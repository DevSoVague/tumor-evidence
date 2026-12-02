# Tissue of origin: TCGA cross-validation (day 7)

Generated 2026-12-02 07:55 UTC by `te origin train`. **TCGA only:** no MET500 sample was used to train, select or score anything here. (The label-free floor-gene rule reads MET500 expression values, never MET500 labels.)

## Setup

- Samples: 3456 TCGA in-scope primaries, one per patient; RNA 3399, DNA 3100, **paired (RNA + DNA) 3043**.
- Classes: breast (1084), prostate (494), sarcoma (255), lung_nsclc (1001), esophagogastric (622).
- RNA input: 18489 shared genes after the floor rule (drop genes at the log2(0.001) floor in > 95% of TCGA or of MET500 samples); per-sample ranks; top-variance genes, scaling, logistic regression and temperature scaling fit inside each training fold.
- DNA input: 299 pinned driver genes (0/1) + TMB (log10, z-scored within cohort). Unmeasured DNA is missing, never 0: DNA-only is trained and scored on DNA-measured samples only.
- Combined: late fusion (geometric mean of the calibrated RNA and DNA probabilities). Early fusion not run (see the module docstring).
- Splits: 5 patient-level stratified folds (seed 0), same folds for every model. Hyperparameters by nested CV (3-fold inner, lowest log loss). All numbers below are nested out-of-fold unless marked otherwise. 95% CIs: 1,000 bootstrap resamples of patients.

## Hyperparameters

**RNA-only** (nested CV 43 s on 8 CPU workers)

| grid point | mean outer log loss | chosen by inner CV in folds | final recipe |
|---|---|---|---|
| C=0.01, 1000 genes | 0.014 | - |  |
| C=0.01, 2000 genes | 0.012 | - |  |
| C=0.01, 5000 genes | 0.010 | 4 | **yes** |
| C=0.1, 1000 genes | 0.012 | - |  |
| C=0.1, 2000 genes | 0.011 | 2 |  |
| C=0.1, 5000 genes | 0.012 | - |  |
| C=1.0, 1000 genes | 0.010 | 5 |  |
| C=1.0, 2000 genes | 0.010 | 1 |  |
| C=1.0, 5000 genes | 0.013 | 3 |  |

**DNA-only** (nested CV 2 s on 8 CPU workers)

| grid point | mean outer log loss | chosen by inner CV in folds | final recipe |
|---|---|---|---|
| C=0.01 | 1.009 | 1, 2, 3, 4, 5 | **yes** |
| C=0.1 | 1.090 | - |  |
| C=1.0 | 1.179 | - |  |

The final recipe (frozen on day 8) is the grid point with the lowest mean outer log loss.

## Headline: nested out-of-fold accuracy

| model | patients | n | top-1 (95% CI) | top-2 | macro-F1 | ECE | AURC |
|---|---|---|---|---|---|---|---|
| RNA-only | all RNA | 3399 | 99.7% (99.5%–99.9%) | 100.0% (99.9%–100.0%) | 0.995 | 0.001 (0.001–0.003) | 0.000 |
| RNA-only | paired | 3043 | 99.7% (99.5%–99.9%) | 100.0% (99.9%–100.0%) | 0.995 | 0.001 (0.001–0.003) | 0.000 |
| DNA-only | all DNA | 3100 | 62.3% (60.5%–64.1%) | 82.5% (81.1%–83.8%) | 0.559 | 0.038 (0.032–0.056) | 0.210 |
| DNA-only | paired | 3043 | 62.2% (60.6%–64.0%) | 82.5% (81.1%–83.8%) | 0.558 | 0.039 (0.033–0.057) | 0.211 |
| combined (late fusion) | paired | 3043 | 99.5% (99.2%–99.7%) | 99.9% (99.8%–100.0%) | 0.993 | 0.014 (0.012–0.016) | 0.000 |
| combined (late fusion) | all | 3456 | 99.0% (98.7%–99.3%) | 99.6% (99.4%–99.8%) | 0.987 | 0.013 (0.012–0.016) | 0.000 |

*combined, all* = late fusion where both modalities exist, otherwise the one that exists.

### Paired difference (same patients, top-1)

| comparison | n | difference (95% CI) |
|---|---|---|
| combined - RNA-only | 3043 | -0.2% (-0.4% to +0.0%) |
| DNA-only - RNA-only | 3043 | -37.4% (-39.1% to -35.7%) |
| combined - DNA-only | 3043 | +37.3% (+35.5% to +38.9%) |

**Reading:** on the 3043 paired patients the combined model is not distinguishable from RNA-only (-0.2%, 95% CI -0.4% to +0.0%).

## By class (paired patients)

| class | n | RNA-only top-1 | RNA-only top-2 | DNA-only top-1 | DNA-only top-2 | combined (late fusion) top-1 | combined (late fusion) top-2 |
|---|---|---|---|---|---|---|---|
| breast | 779 | 99.5% (99.0%–99.9%) | 100.0% | 64.8% (61.4%–67.9%) | 87.7% | 99.4% (98.7%–99.9%) | 100.0% |
| prostate | 488 | 100.0% (100.0%–100.0%) | 100.0% | 75.0% (71.3%–78.7%) | 91.6% | 99.6% (99.0%–100.0%) | 99.8% |
| sarcoma | 231 | 99.6% (98.3%–100.0%) | 100.0% | 19.5% (14.7%–24.7%) | 24.7% | 99.1% (97.8%–100.0%) | 99.6% |
| lung_nsclc | 960 | 99.7% (99.3%–100.0%) | 99.9% | 73.5% (70.7%–76.5%) | 89.0% | 99.7% (99.3%–100.0%) | 99.9% |
| esophagogastric | 585 | 99.7% (99.1%–100.0%) | 100.0% | 46.5% (42.6%–50.8%) | 80.2% | 99.5% (98.8%–100.0%) | 100.0% |

![by class](origin_tcga_by_class.png)

Confusion matrices: ![RNA](origin_tcga_confusion_rna.png) ![combined](origin_tcga_confusion_combined.png)

## Calibration

![reliability](origin_tcga_reliability.png)

## Deferral threshold (to be frozen)

| model | threshold (max prob.) | set on | coverage, final-recipe OOF | error among answered, final-recipe OOF | coverage, nested OOF | error among answered, nested OOF |
|---|---|---|---|---|---|---|
| RNA-only | 0.9998 | all RNA | 80.0% (n=3399) | 0.0% (answered 2720) | 73.0% | 0.0% |
| DNA-only | 0.3885 | all DNA | 80.0% (n=3100) | 30.6% (answered 2480) | 80.0% | 30.6% |
| combined (late fusion) | 0.9857 | paired | 80.0% (n=3043) | 0.0% (answered 2435) | 77.1% | 0.0% |

Threshold = the top-class probability that answers 80% of TCGA cases, computed on the out-of-fold probabilities of the final recipe (the model that will be frozen). The nested-OOF columns show how it carries to models whose hyperparameters were picked without the test fold.

![risk-coverage](origin_tcga_risk_coverage.png)

**Primary model for answer-or-defer (rule: combined unless RNA-only has higher paired nested top-1):** RNA-only.

## Liver-gene ablation on TCGA (planned sanity check)

Liver genes: 229 genes from `configs/origin_liver_genes.txt` (TCGA normal liver vs other TCGA normal tissues; see that file's header), 229 of them in the RNA input. Final RNA recipe refit without them, plain 5-fold OOF on all 3399 TCGA RNA samples (11 s):

- with liver genes: top-1 99.7% (99.5%–99.9%); without: 99.7% (99.5%–99.9%); difference +0.0% (95% CI +0.0% to +0.0%).
- TCGA primaries are not liver biopsies, so a small change is expected here; the planned MET500 ablation asks whether liver biopsies change.

## Runtime

Total 71 s on 8 CPU workers.
