# EXPLORATORY: four pre-specified fixes for the untrained-cancer detector

Status: exploratory, post hoc (designed after the frozen MET500 results; freeze f70165f unchanged)

Generated 2026-12-02 16:02 UTC by `python -m tumor_evidence.exploratory.ood_fix`
(121 s on te-dev). Candidates and settings were committed before this run in
`reports/origin_exploratory_ood_fix_plan.md`, plan commit `e4ea3d8` (pushed 2026-12-02
10:55:55 EST; first run started 15:57:39 UTC = 10:57:39 EST). This file is from a rerun at 16:02
UTC after one plotting-only change (legend moved off the data), which is the only change to
`ood_fix.py` since the plan commit and is not yet committed. Every number was identical between
the two runs.

## Question

The distance detector (`origin_exploratory_ood.md`) could not tell untrained cancers from
in-scope metastases (AUROC 0.54). Do any of four pre-specified fixes do better, and do they
beat the frozen model's own confidence?

## Data

MET500 patients with RNA: in scope 277, out of scope 53
(cholangio, bladder, melanoma), other untrained 166. Fit sets: TCGA 3,399 training
primaries for candidates 1-3; candidate 4 is fit on MET500 in-scope metastases, cross-fitted
over 5 folds (in-scope fold sizes [56, 56, 55, 55, 55]). MET500 labels are otherwise used only to
score.

## Results: all candidates (AUROC; 0.5 = chance, 1 = perfect)

| comparison | score | AUROC (95% CI) | caught at 20% false alarms | AUROC minus confidence |
|---|---|---|---|---|
| out of scope vs in scope (53 vs 277) | ref: confidence (1 - top p) | 0.722 (0.657-0.780) | 40% (19%-57%) | - |
| out of scope vs in scope (53 vs 277) | ref: original distance | 0.541 (0.472-0.610) | 6% (0%-15%) | -0.181 (-0.247 to -0.115) |
| out of scope vs in scope (53 vs 277) | 1 Relative Mahalanobis (PCA-50) | 0.577 (0.515-0.644) | 2% (0%-16%) | -0.145 (-0.197 to -0.094) |
| out of scope vs in scope (53 vs 277) | 2a Max-logit | 0.695 (0.630-0.754) | 30% (15%-42%) | -0.027 (-0.060 to +0.003) |
| out of scope vs in scope (53 vs 277) | 2b Energy | 0.688 (0.624-0.746) | 28% (16%-42%) | -0.034 (-0.073 to +0.003) |
| out of scope vs in scope (53 vs 277) | 3 kNN, k=10 (gene space) | 0.600 (0.511-0.681) | 34% (20%-48%) | -0.122 (-0.215 to -0.033) |
| out of scope vs in scope (53 vs 277) | 4 Metastasis-calibrated (cross-fitted) | 0.684 (0.619-0.748) | 45% (20%-60%) | -0.037 (-0.117 to +0.046) |
| all untrained vs in scope (219 vs 277) | ref: confidence (1 - top p) | 0.681 (0.634-0.729) | 35% (25%-52%) | - |
| all untrained vs in scope (219 vs 277) | ref: original distance | 0.547 (0.496-0.598) | 12% (7%-19%) | -0.134 (-0.186 to -0.084) |
| all untrained vs in scope (219 vs 277) | 1 Relative Mahalanobis (PCA-50) | 0.524 (0.474-0.573) | 5% (0%-15%) | -0.157 (-0.196 to -0.120) |
| all untrained vs in scope (219 vs 277) | 2a Max-logit | 0.664 (0.617-0.715) | 30% (21%-41%) | -0.017 (-0.038 to +0.003) |
| all untrained vs in scope (219 vs 277) | 2b Energy | 0.658 (0.611-0.709) | 33% (24%-42%) | -0.023 (-0.047 to +0.002) |
| all untrained vs in scope (219 vs 277) | 3 kNN, k=10 (gene space) | 0.590 (0.538-0.640) | 32% (24%-40%) | -0.091 (-0.148 to -0.040) |
| all untrained vs in scope (219 vs 277) | 4 Metastasis-calibrated (cross-fitted) | 0.712 (0.666-0.753) | 48% (33%-56%) | +0.031 (-0.032 to +0.091) |

"Caught at 20% false alarms" = share of untrained cases flagged when the cutoff wrongly flags
20% of in-scope metastases. "AUROC minus confidence" is a paired bootstrap difference on the
same cases; a CI that excludes 0 means the candidate is better (+) or worse (-) than
confidence.

### By untrained group (each vs all in-scope; AUROC, 95% CI)

| untrained group | n | ref: confidence (1 - top p) | ref: original distance | 1 Relative Mahalanobis (PCA-50) | 2a Max-logit | 2b Energy | 3 kNN, k=10 (gene space) | 4 Metastasis-calibrated (cross-fitted) |
|---|---|---|---|---|---|---|---|---|
| cholangio | 24 | 0.66 (0.58-0.74) | 0.54 (0.45-0.63) | 0.56 (0.48-0.65) | 0.64 (0.55-0.73) | 0.64 (0.55-0.73) | 0.67 (0.54-0.78) | 0.66 (0.57-0.75) |
| bladder | 16 | 0.81 (0.72-0.89) | 0.55 (0.44-0.67) | 0.62 (0.54-0.69) | 0.76 (0.68-0.85) | 0.75 (0.66-0.84) | 0.60 (0.46-0.75) | 0.82 (0.75-0.88) |
| melanoma | 13 | 0.72 (0.63-0.80) | 0.52 (0.41-0.63) | 0.55 (0.46-0.65) | 0.71 (0.63-0.80) | 0.71 (0.63-0.79) | 0.47 (0.35-0.61) | 0.56 (0.42-0.69) |
| other | 93 | 0.65 (0.59-0.71) | 0.55 (0.49-0.61) | 0.48 (0.42-0.54) | 0.64 (0.58-0.70) | 0.64 (0.57-0.70) | 0.56 (0.50-0.62) | 0.71 (0.65-0.76) |

![fixes](origin_exploratory_ood_fix.png)

## Most promising

**Most promising, needs a separate test: 2a Max-logit**, AUROC 0.695
(0.630-0.754) for out of scope vs in scope, vs confidence
0.722; difference -0.027 (-0.060 to +0.003).
It was picked as the highest of five scores on the same 330 cases it is evaluated on, so
its AUROC is optimistic (winner's curse). Its paired CI against confidence includes 0: not shown to beat confidence. It needs a fresh cohort before any claim.

## What the numbers say (written by hand after the run)

- **No candidate beats the frozen model's confidence.** On out of scope vs in scope, every
  paired difference is negative or has a CI that includes 0. Max-logit (-0.027, -0.060 to
  +0.003) and energy (-0.034) are close to confidence, as expected, since they come from the same
  logits.
- **The two distance repairs do not fix the distance.** Relative Mahalanobis 0.577 and kNN 0.600
  are clearly worse than confidence (paired CIs below 0). Subtracting a TCGA background does
  not cancel the primary-to-metastasis shift. A likely reason, not tested here: that background
  is also fit on primaries.
- **Calibrating on metastases helps the distance most:** 0.541 -> 0.684 (out of scope) and
  0.547 -> 0.712 (all untrained), the only score above confidence on all untrained (+0.031,
  -0.032 to +0.091, CI includes 0). It needs labelled metastases, and its gain is mostly on
  bladder (0.82) and the 'other' group (0.71), not melanoma (0.56).
- The mechanical pick (highest out-of-scope AUROC, fixed in the plan) is max-logit. Candidate 4
  is highest on all untrained. Neither is validated.
- The confidence reference here has CI 0.657-0.780; `origin_exploratory_ood.md` printed
  0.660-0.785 for the same AUROC (0.722). The rows are ordered differently, so the bootstrap draws differ.

## How to read this

- Each score ranks MET500 cases from "looks like something the model was trained on" to "looks
  unfamiliar". AUROC is the chance a random untrained case ranks as less familiar than a random
  in-scope metastasis.
- The grey references are the frozen model's confidence (the bar to beat) and the original
  distance (the failure being fixed).
- Candidate 4 is different in kind: it learns what in-scope **metastases** look like from
  labelled MET500 cases (cross-fitted, so no case scores itself). It answers "what would a
  small labelled set of metastases buy", not "does the TCGA-only model generalise".

## Limitations

- Exploratory and post hoc; candidates were chosen after seeing that the distance detector
  failed. Settings were committed before this run, and nothing was tuned on MET500.
- Picking the best of five scores on the same data is optimistic; no candidate is validated.
- Untrained groups are small (bile duct 24, bladder 16, melanoma 13) and "other" is a mix.
- Candidate 4 uses MET500 in-scope labels; its folds are small (esophagogastric has 20
  patients in total), and the bootstrap CI does not refit the folds, so it understates the
  uncertainty from the fit.
- No TCGA operating point is reported here; these are threshold-free comparisons on MET500.
