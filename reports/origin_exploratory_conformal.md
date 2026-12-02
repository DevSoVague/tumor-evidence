# EXPLORATORY: conformal prediction sets and coverage under shift

Status: exploratory, post hoc (designed after the frozen MET500 results; freeze f70165f unchanged)

Generated 2026-12-02 16:21 UTC by `python -m tumor_evidence.exploratory.conformal`
(3 s on te-dev). Settings fixed before the run (module docstring; plan file).

**Correction (2026-12-02):** the first version of this report used a calibration cutoff one
rank too high (numpy's "higher" quantile at level k/n instead of the k-th smallest score,
k = ceil((n+1)(1-alpha))). That made sets slightly too large. Every number below uses the
corrected cutoff; the fixed-size comparison was added with the correction.

## Method

- Frozen RNA model probabilities (temperature-scaled). alpha = 0.10, target coverage 90%.
- **LAC**: score 1 - p(true class); the set keeps every class with p >= 1 - q.
- **APS** (non-randomised, primary): the set keeps classes in order of probability while the
  probability mass ranked above a class, plus its own, stays <= q. **APS randomised** is a
  sensitivity check.
- **Calibrated on TCGA**: final-recipe out-of-fold probabilities of 3,399 TCGA primaries
  (no MET500). **Calibrated on MET500 (cross-conformal)**: 5 folds over the 277 in-scope MET500
  patients (fold sizes [56, 56, 55, 55, 55]), calibrate on 4, test on the 5th; uses MET500 labels.

Calibration quantiles:

| method | q (TCGA, n=3,399) | q range over MET500 folds |
|---|---|---|
| LAC | 0.000848006 | 0.8533 to 0.9157 |
| APS | 1 | 0.9988 to 0.9989 |
| APS randomised | 0.89694 | 0.9464 to 0.9603 |

With TCGA calibration, LAC keeps a class only if its probability is >= 0.999152.

## TCGA held-out (cross-conformal over the TCGA OOF rows, 5 patient folds)

| method | n | coverage (95% CI) | mean set size | empty sets | size 1 |
|---|---|---|---|---|---|
| LAC | 3399 | 89.9% (88.9%-90.8%) | 0.90 | 10.1% | 89.9% |
| APS | 3399 | 90.0% (89.0%-91.1%) | 2.96 | 10.0% | 9.9% |
| APS randomised | 3399 | 90.0% (89.0%-91.0%) | 0.90 | 9.8% | 89.9% |

## MET500 in scope: coverage under shift

| method | calibrated on | n | coverage (95% CI) | mean set size | empty sets | size 1 |
|---|---|---|---|---|---|---|
| LAC | TCGA | 277 | 4.3% (2.2%-6.9%) | 0.04 | 95.7% | 4.3% |
| LAC | MET500 cross | 277 | 91.0% (87.7%-94.2%) | 1.32 | 0.0% | 75.5% |
| APS | TCGA | 277 | 97.8% (96.0%-99.3%) | 4.00 | 0.0% | 0.0% |
| APS | MET500 cross | 277 | 90.6% (87.0%-93.9%) | 2.45 | 6.1% | 20.9% |
| APS randomised | TCGA | 277 | 83.8% (79.4%-88.1%) | 1.25 | 6.5% | 69.3% |
| APS randomised | MET500 cross | 277 | 89.5% (85.9%-92.8%) | 1.49 | 3.6% | 59.9% |

### Compared with fixed-size lists (in scope)

Does calibration buy anything over simply returning the model's top 1, 2 or 3 origins? Same
patients, same frozen probabilities. The fixed lists use no calibration data at all; the
conformal row uses labelled metastases (cross-fitted).

| cases | list | n | coverage (95% CI) | mean set size | empty sets | size 1 |
|---|---|---|---|---|---|---|
| all in scope | always top 1 | 277 | 84.8% (80.9%-88.8%) | 1.00 | 0.0% | 100.0% |
| all in scope | always top 2 | 277 | 91.3% (88.1%-94.6%) | 2.00 | 0.0% | 0.0% |
| all in scope | always top 3 | 277 | 94.9% (92.4%-97.1%) | 3.00 | 0.0% | 0.0% |
| all in scope | LAC, calibrated on MET500 (cross) | 277 | 91.0% (87.7%-94.2%) | 1.32 | 0.0% | 75.5% |
| liver | always top 1 | 74 | 71.6% (60.8%-82.4%) | 1.00 | 0.0% | 100.0% |
| liver | always top 2 | 74 | 86.5% (78.4%-94.6%) | 2.00 | 0.0% | 0.0% |
| liver | always top 3 | 74 | 94.6% (89.2%-98.6%) | 3.00 | 0.0% | 0.0% |
| liver | LAC, calibrated on MET500 (cross) | 74 | 82.4% (74.3%-90.5%) | 1.39 | 0.0% | 63.5% |

### By biopsy organ and library (in scope)

| subgroup | method | calibrated on | n | coverage (95% CI) | mean set size | empty sets | size 1 |
|---|---|---|---|---|---|---|---|
| liver | LAC | TCGA | 74 | 4.1% (0.0%-9.5%) | 0.04 | 95.9% | 4.1% |
| lymph node | LAC | TCGA | 73 | 5.5% (1.4%-11.0%) | 0.05 | 94.5% | 5.5% |
| soft tissue | LAC | TCGA | 49 | 4.1% (0.0%-10.2%) | 0.04 | 95.9% | 4.1% |
| bone marrow | LAC | TCGA | 38 | 5.3% (0.0%-13.2%) | 0.05 | 94.7% | 5.3% |
| other organs | LAC | TCGA | 43 | 2.3% (0.0%-7.0%) | 0.02 | 97.7% | 2.3% |
| library polyA | LAC | TCGA | 209 | 5.3% (2.4%-8.6%) | 0.05 | 94.7% | 5.3% |
| library capture | LAC | TCGA | 68 | 1.5% (0.0%-4.4%) | 0.01 | 98.5% | 1.5% |
| liver | LAC | MET500 cross | 74 | 82.4% (74.3%-90.5%) | 1.39 | 0.0% | 63.5% |
| lymph node | LAC | MET500 cross | 73 | 95.9% (90.4%-100.0%) | 1.27 | 0.0% | 80.8% |
| soft tissue | LAC | MET500 cross | 49 | 93.9% (85.7%-100.0%) | 1.22 | 0.0% | 79.6% |
| bone marrow | LAC | MET500 cross | 38 | 92.1% (84.1%-100.0%) | 1.45 | 0.0% | 76.3% |
| other organs | LAC | MET500 cross | 43 | 93.0% (86.0%-100.0%) | 1.26 | 0.0% | 81.4% |
| library polyA | LAC | MET500 cross | 209 | 90.4% (86.1%-94.3%) | 1.33 | 0.0% | 73.2% |
| library capture | LAC | MET500 cross | 68 | 92.6% (85.3%-98.5%) | 1.29 | 0.0% | 82.4% |
| liver | APS | TCGA | 74 | 100.0% (100.0%-100.0%) | 4.00 | 0.0% | 0.0% |
| lymph node | APS | TCGA | 73 | 98.6% (95.9%-100.0%) | 4.00 | 0.0% | 0.0% |
| soft tissue | APS | TCGA | 49 | 95.9% (89.8%-100.0%) | 4.00 | 0.0% | 0.0% |
| bone marrow | APS | TCGA | 38 | 94.7% (86.8%-100.0%) | 4.00 | 0.0% | 0.0% |
| other organs | APS | TCGA | 43 | 97.7% (93.0%-100.0%) | 4.00 | 0.0% | 0.0% |
| library polyA | APS | TCGA | 209 | 97.6% (95.7%-99.5%) | 4.00 | 0.0% | 0.0% |
| library capture | APS | TCGA | 68 | 98.5% (95.6%-100.0%) | 4.00 | 0.0% | 0.0% |
| liver | APS | MET500 cross | 74 | 94.6% (89.2%-98.6%) | 2.69 | 4.1% | 17.6% |
| lymph node | APS | MET500 cross | 73 | 90.4% (83.6%-95.9%) | 2.26 | 8.2% | 21.9% |
| soft tissue | APS | MET500 cross | 49 | 87.8% (77.6%-95.9%) | 2.04 | 8.2% | 32.7% |
| bone marrow | APS | MET500 cross | 38 | 86.8% (76.3%-97.4%) | 3.13 | 5.3% | 5.3% |
| other organs | APS | MET500 cross | 43 | 90.7% (81.4%-97.7%) | 2.23 | 4.7% | 25.6% |
| library polyA | APS | MET500 cross | 209 | 89.5% (85.2%-93.3%) | 2.33 | 7.2% | 23.9% |
| library capture | APS | MET500 cross | 68 | 94.1% (88.2%-98.5%) | 2.81 | 2.9% | 11.8% |

## Untrained cancers: set sizes

| group | method | calibrated on | n | empty (95% CI) | mean set size | size 0 | size 1 | size 2 | size 3 | size 4 | size 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| out of scope | LAC | TCGA | 53 | 100.0% (100.0%-100.0%) | 0.00 | 100% | 0% | 0% | 0% | 0% | 0% |
|   cholangio | LAC | TCGA | 24 | 100.0% (100.0%-100.0%) | 0.00 | 100% | 0% | 0% | 0% | 0% | 0% |
|   bladder | LAC | TCGA | 16 | 100.0% (100.0%-100.0%) | 0.00 | 100% | 0% | 0% | 0% | 0% | 0% |
|   melanoma | LAC | TCGA | 13 | 100.0% (100.0%-100.0%) | 0.00 | 100% | 0% | 0% | 0% | 0% | 0% |
| other untrained | LAC | TCGA | 166 | 98.8% (97.0%-100.0%) | 0.01 | 99% | 1% | 0% | 0% | 0% | 0% |
| all untrained | LAC | TCGA | 219 | 99.1% (97.7%-100.0%) | 0.01 | 99% | 1% | 0% | 0% | 0% | 0% |
| in scope (for comparison) | LAC | TCGA | 277 | 95.7% (93.1%-97.8%) | 0.04 | 96% | 4% | 0% | 0% | 0% | 0% |
| out of scope | LAC | MET500 cross | 53 | 0.0% (0.0%-0.0%) | 1.68 | 0% | 43% | 45% | 11% | 0% | 0% |
|   cholangio | LAC | MET500 cross | 24 | 0.0% (0.0%-0.0%) | 1.42 | 0% | 58% | 42% | 0% | 0% | 0% |
|   bladder | LAC | MET500 cross | 16 | 0.0% (0.0%-0.0%) | 2.12 | 0% | 19% | 50% | 31% | 0% | 0% |
|   melanoma | LAC | MET500 cross | 13 | 0.0% (0.0%-0.0%) | 1.62 | 0% | 46% | 46% | 8% | 0% | 0% |
| other untrained | LAC | MET500 cross | 166 | 0.0% (0.0%-0.0%) | 1.59 | 0% | 53% | 36% | 10% | 1% | 0% |
| all untrained | LAC | MET500 cross | 219 | 0.0% (0.0%-0.0%) | 1.61 | 0% | 51% | 38% | 10% | 1% | 0% |
| in scope (for comparison) | LAC | MET500 cross | 277 | 0.0% (0.0%-0.0%) | 1.32 | 0% | 75% | 19% | 5% | 1% | 0% |
| out of scope | APS | TCGA | 53 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
|   cholangio | APS | TCGA | 24 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
|   bladder | APS | TCGA | 16 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
|   melanoma | APS | TCGA | 13 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
| other untrained | APS | TCGA | 166 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
| all untrained | APS | TCGA | 219 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
| in scope (for comparison) | APS | TCGA | 277 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
| out of scope | APS | MET500 cross | 53 | 0.0% (0.0%-0.0%) | 3.21 | 0% | 6% | 15% | 32% | 47% | 0% |
|   cholangio | APS | MET500 cross | 24 | 0.0% (0.0%-0.0%) | 3.12 | 0% | 12% | 8% | 33% | 46% | 0% |
|   bladder | APS | MET500 cross | 16 | 0.0% (0.0%-0.0%) | 3.25 | 0% | 0% | 25% | 25% | 50% | 0% |
|   melanoma | APS | MET500 cross | 13 | 0.0% (0.0%-0.0%) | 3.31 | 0% | 0% | 15% | 38% | 46% | 0% |
| other untrained | APS | MET500 cross | 166 | 1.8% (0.0%-4.2%) | 3.10 | 2% | 10% | 13% | 27% | 48% | 0% |
| all untrained | APS | MET500 cross | 219 | 1.4% (0.0%-3.2%) | 3.13 | 1% | 9% | 14% | 28% | 48% | 0% |
| in scope (for comparison) | APS | MET500 cross | 277 | 6.1% (3.6%-9.4%) | 2.45 | 6% | 21% | 24% | 19% | 30% | 0% |

## Empty set as a "none of these" flag

| method | calibrated on | in scope flagged (false alarm) | out of scope flagged | all untrained flagged |
|---|---|---|---|---|
| LAC | TCGA | 95.7% (93.1%-97.8%) | 100.0% (100.0%-100.0%) | 99.1% (97.7%-100.0%) |
| LAC | MET500 cross | 0.0% (0.0%-0.0%) | 0.0% (0.0%-0.0%) | 0.0% (0.0%-0.0%) |
| APS | TCGA | 0.0% (0.0%-0.0%) | 0.0% (0.0%-0.0%) | 0.0% (0.0%-0.0%) |
| APS | MET500 cross | 6.1% (3.6%-9.4%) | 0.0% (0.0%-0.0%) | 1.4% (0.0%-3.2%) |
| APS randomised | TCGA | 6.5% (3.6%-9.7%) | 1.9% (0.0%-5.7%) | 2.3% (0.5%-4.6%) |
| APS randomised | MET500 cross | 3.6% (1.4%-5.8%) | 0.0% (0.0%-0.0%) | 0.9% (0.0%-2.3%) |

![conformal](origin_exploratory_conformal.png)

## How to read this

- A **prediction set** is the list of origins the model cannot rule out. Conformal calibration
  promises that, for cases like the calibration cases, the true origin is in the set 90% of the
  time (**coverage**). Smaller sets are more useful.
- **Coverage under shift**: the promise only holds when new cases resemble the calibration
  cases. Calibrated on TCGA primaries and applied to metastases, it can fail; the MET500 rows
  show by how much.
- An **empty set** means no origin passes: a natural "none of these" answer. It is useful only
  if it happens more often for untrained cancers than for in-scope metastases.
- **Calibrated on MET500** uses labelled metastases (cross-fitted, so no case calibrates its
  own set). It answers "what would a small labelled set of metastases buy".

## Limitations

- Exploratory and post hoc; designed after the frozen MET500 results.
- TCGA calibration uses out-of-fold probabilities of fold models, while MET500 uses the final
  model fit on all TCGA (same recipe); this is standard but not exactly exchangeable.
- Conformal guarantees are marginal (on average over cases), not per organ or per class.
- Coverage CIs resample patients but do not refit the calibration quantile, so they understate
  calibration uncertainty, most for the cross-conformal variant (about 220 calibration cases
  per fold, esophagogastric 20 patients in total).
- Untrained cancers have no true class in the label set, so "coverage" does not apply to them;
  only set size and empty sets are reported.
