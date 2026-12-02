# EXPLORATORY: conformal prediction sets and coverage under shift

Status: exploratory, post hoc (designed after the frozen MET500 results; freeze f70165f unchanged)

Generated 2026-12-02 16:04 UTC by `python -m tumor_evidence.exploratory.conformal`
(2 s on te-dev). Settings were fixed before the run and listed in the plan file committed in
`e4ea3d8` (pushed 10:55:55 EST). First run 15:59 UTC; this file is from a rerun at 16:04 UTC after
a plotting-only change (legend position), and every number was identical.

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
| LAC | 0.000850448 | 0.877 to 0.9262 |
| APS | 1 | 0.9988 to 0.9989 |
| APS randomised | 0.897696 | 0.9471 to 0.9629 |

With TCGA calibration, LAC keeps a class only if its probability is >= 0.999150.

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
| LAC | MET500 cross | 277 | 91.0% (87.7%-94.2%) | 1.36 | 0.0% | 71.8% |
| APS | TCGA | 277 | 97.8% (96.0%-99.3%) | 4.00 | 0.0% | 0.0% |
| APS | MET500 cross | 277 | 91.0% (87.4%-94.2%) | 2.46 | 6.1% | 20.9% |
| APS randomised | TCGA | 277 | 83.8% (79.4%-88.1%) | 1.25 | 6.5% | 69.3% |
| APS randomised | MET500 cross | 277 | 89.9% (86.3%-93.1%) | 1.52 | 3.2% | 58.8% |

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
| liver | LAC | MET500 cross | 74 | 82.4% (74.3%-90.5%) | 1.43 | 0.0% | 60.8% |
| lymph node | LAC | MET500 cross | 73 | 95.9% (90.4%-100.0%) | 1.32 | 0.0% | 78.1% |
| soft tissue | LAC | MET500 cross | 49 | 93.9% (85.7%-100.0%) | 1.29 | 0.0% | 75.5% |
| bone marrow | LAC | MET500 cross | 38 | 92.1% (84.1%-100.0%) | 1.55 | 0.0% | 65.8% |
| other organs | LAC | MET500 cross | 43 | 93.0% (86.0%-100.0%) | 1.26 | 0.0% | 81.4% |
| library polyA | LAC | MET500 cross | 209 | 90.4% (86.1%-94.3%) | 1.36 | 0.0% | 70.8% |
| library capture | LAC | MET500 cross | 68 | 92.6% (85.3%-98.5%) | 1.38 | 0.0% | 75.0% |
| liver | APS | TCGA | 74 | 100.0% (100.0%-100.0%) | 4.00 | 0.0% | 0.0% |
| lymph node | APS | TCGA | 73 | 98.6% (95.9%-100.0%) | 4.00 | 0.0% | 0.0% |
| soft tissue | APS | TCGA | 49 | 95.9% (89.8%-100.0%) | 4.00 | 0.0% | 0.0% |
| bone marrow | APS | TCGA | 38 | 94.7% (86.8%-100.0%) | 4.00 | 0.0% | 0.0% |
| other organs | APS | TCGA | 43 | 97.7% (93.0%-100.0%) | 4.00 | 0.0% | 0.0% |
| library polyA | APS | TCGA | 209 | 97.6% (95.7%-99.5%) | 4.00 | 0.0% | 0.0% |
| library capture | APS | TCGA | 68 | 98.5% (95.6%-100.0%) | 4.00 | 0.0% | 0.0% |
| liver | APS | MET500 cross | 74 | 94.6% (89.2%-98.6%) | 2.70 | 4.1% | 17.6% |
| lymph node | APS | MET500 cross | 73 | 90.4% (83.6%-95.9%) | 2.26 | 8.2% | 21.9% |
| soft tissue | APS | MET500 cross | 49 | 87.8% (77.6%-95.9%) | 2.04 | 8.2% | 32.7% |
| bone marrow | APS | MET500 cross | 38 | 86.8% (76.3%-97.4%) | 3.13 | 5.3% | 5.3% |
| other organs | APS | MET500 cross | 43 | 93.0% (86.0%-100.0%) | 2.28 | 4.7% | 25.6% |
| library polyA | APS | MET500 cross | 209 | 89.5% (85.2%-93.3%) | 2.34 | 7.2% | 23.9% |
| library capture | APS | MET500 cross | 68 | 95.6% (89.7%-100.0%) | 2.82 | 2.9% | 11.8% |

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
| out of scope | LAC | MET500 cross | 53 | 0.0% (0.0%-0.0%) | 1.72 | 0% | 40% | 49% | 11% | 0% | 0% |
|   cholangio | LAC | MET500 cross | 24 | 0.0% (0.0%-0.0%) | 1.46 | 0% | 54% | 46% | 0% | 0% | 0% |
|   bladder | LAC | MET500 cross | 16 | 0.0% (0.0%-0.0%) | 2.19 | 0% | 12% | 56% | 31% | 0% | 0% |
|   melanoma | LAC | MET500 cross | 13 | 0.0% (0.0%-0.0%) | 1.62 | 0% | 46% | 46% | 8% | 0% | 0% |
| other untrained | LAC | MET500 cross | 166 | 0.0% (0.0%-0.0%) | 1.63 | 0% | 49% | 40% | 10% | 1% | 0% |
| all untrained | LAC | MET500 cross | 219 | 0.0% (0.0%-0.0%) | 1.65 | 0% | 47% | 42% | 10% | 1% | 0% |
| in scope (for comparison) | LAC | MET500 cross | 277 | 0.0% (0.0%-0.0%) | 1.36 | 0% | 72% | 21% | 6% | 1% | 0% |
| out of scope | APS | TCGA | 53 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
|   cholangio | APS | TCGA | 24 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
|   bladder | APS | TCGA | 16 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
|   melanoma | APS | TCGA | 13 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
| other untrained | APS | TCGA | 166 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
| all untrained | APS | TCGA | 219 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
| in scope (for comparison) | APS | TCGA | 277 | 0.0% (0.0%-0.0%) | 4.00 | 0% | 0% | 0% | 0% | 100% | 0% |
| out of scope | APS | MET500 cross | 53 | 0.0% (0.0%-0.0%) | 3.23 | 0% | 6% | 15% | 30% | 49% | 0% |
|   cholangio | APS | MET500 cross | 24 | 0.0% (0.0%-0.0%) | 3.17 | 0% | 12% | 8% | 29% | 50% | 0% |
|   bladder | APS | MET500 cross | 16 | 0.0% (0.0%-0.0%) | 3.25 | 0% | 0% | 25% | 25% | 50% | 0% |
|   melanoma | APS | MET500 cross | 13 | 0.0% (0.0%-0.0%) | 3.31 | 0% | 0% | 15% | 38% | 46% | 0% |
| other untrained | APS | MET500 cross | 166 | 1.8% (0.0%-4.2%) | 3.11 | 2% | 9% | 14% | 27% | 48% | 0% |
| all untrained | APS | MET500 cross | 219 | 1.4% (0.0%-3.2%) | 3.14 | 1% | 8% | 14% | 28% | 48% | 0% |
| in scope (for comparison) | APS | MET500 cross | 277 | 6.1% (3.6%-9.4%) | 2.46 | 6% | 21% | 23% | 20% | 30% | 0% |

## Empty set as a "none of these" flag

| method | calibrated on | in scope flagged (false alarm) | out of scope flagged | all untrained flagged |
|---|---|---|---|---|
| LAC | TCGA | 95.7% (93.1%-97.8%) | 100.0% (100.0%-100.0%) | 99.1% (97.7%-100.0%) |
| LAC | MET500 cross | 0.0% (0.0%-0.0%) | 0.0% (0.0%-0.0%) | 0.0% (0.0%-0.0%) |
| APS | TCGA | 0.0% (0.0%-0.0%) | 0.0% (0.0%-0.0%) | 0.0% (0.0%-0.0%) |
| APS | MET500 cross | 6.1% (3.6%-9.4%) | 0.0% (0.0%-0.0%) | 1.4% (0.0%-3.2%) |
| APS randomised | TCGA | 6.5% (3.6%-9.7%) | 1.9% (0.0%-5.7%) | 2.3% (0.5%-4.6%) |
| APS randomised | MET500 cross | 3.2% (1.4%-5.4%) | 0.0% (0.0%-0.0%) | 0.9% (0.0%-2.3%) |

![conformal](origin_exploratory_conformal.png)

## What the numbers say (written by hand after the run)

- **On TCGA the guarantee holds:** held-out coverage 89.9% (LAC) and 90.0% (APS), n=3,399.
  The sets are degenerate: TCGA is nearly separable, so LAC keeps a class only if
  p >= 0.99915. 90% of TCGA sets hold one class and 10% are empty.
- **Under the shift to metastases, TCGA-calibrated LAC collapses:** coverage 4.3% (2.2-6.9%)
  on 277 in-scope metastases (liver 4.1%, n=74). 95.7% of sets are empty because almost no
  metastasis reaches p >= 0.99915. Empty sets are therefore useless as a "none of these" flag
  here: they flag 95.7% of in-scope cases vs 100% of out-of-scope and 99.1% of all untrained.
- **TCGA-calibrated APS over-covers instead:** 97.8% (96.0-99.3%), but every set holds 4 of the
  5 classes, for in-scope and untrained cases alike. Its TCGA quantile is 1 - 5.9e-9, so only
  the least likely class (score exactly 1) is ever excluded. This is how the pre-specified rule
  behaves at q this close to 1, not a coding bug. The sets carry almost no information.
- **Calibrating on metastases restores coverage:** cross-conformal LAC 91.0% (87.7-94.2%), mean
  set size 1.36, 72% singletons; APS 91.0% (87.4-94.2%), mean size 2.46. Coverage is marginal,
  not per organ: liver LAC 82.4% (74.3-90.5%, n=74) is below target, while lymph node is 95.9%.
- **Untrained cases under the metastasis-calibrated LAC:** never empty (0 of 219); mean set size
  1.65 vs 1.36 in scope; 47% are singletons (in scope 72%), so a bile-duct, bladder or melanoma
  biopsy usually gets one or two trained origins with no "none of these" signal. Larger sets
  hint at unfamiliarity but do not flag it.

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
