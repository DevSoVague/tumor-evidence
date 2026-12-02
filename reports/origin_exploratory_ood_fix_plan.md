# PLAN (pre-specified before running): fixes for the untrained-cancer detector

Status: exploratory, post hoc (designed after the frozen MET500 results; freeze f70165f unchanged)

Written 2026-12-02 before any of the runs below. This file and the fix code
(`src/tumor_evidence/exploratory/ood_fix.py`, `src/tumor_evidence/exploratory/frozen_inputs.py`)
are committed and pushed together BEFORE the first run. Nothing in the frozen experiment
(`src/tumor_evidence/origin/`, `configs/`, `models/`, `pyproject.toml`, `uv.lock`) changes.

## Why

The distance detector (Mahalanobis to the nearest class centre, PCA-50 of the frozen RNA
model's space; `reports/origin_exploratory_ood.md`) separated the 53 out-of-scope cases from the
277 in-scope MET500 metastases at AUROC 0.54 (0.47-0.61); the frozen model's confidence reached
0.72 (0.66-0.79). This plan fixes four candidate repairs and how they are scored, so the
comparison cannot be tuned after seeing results.

## Shared settings

- Model: frozen `models/origin/rna.joblib` (multinomial LR on per-sample ranks, 5,000 genes,
  temperature-scaled). Space: its own view (ranks -> its 5,000 genes -> its scaler).
- PCA-50: `PCA(n_components=50, random_state=0)` fit on all 3,399 TCGA training primaries in that
  space (the same `Detector` as `ood.py`).
- Higher score = less familiar = more likely untrained.

## Candidates (exactly these, all reported)

1. **Relative Mahalanobis distance** (Ren et al. 2021), PCA-50.
   `score = min_k [MD_k(x) - MD_0(x)]`; `MD_k` = squared Mahalanobis to TCGA class k (class means,
   one pooled within-class Ledoit-Wolf covariance); `MD_0` = squared Mahalanobis to one
   class-agnostic Gaussian (mean and Ledoit-Wolf covariance of all TCGA training samples).
2. **Max-logit and energy** from the frozen classifier's raw logits (before temperature; no new
   training). 2a max-logit: `-max_k logit_k`. 2b energy: `-logsumexp_k(logit_k)`, T = 1.
3. **kNN distance**: Euclidean distance to the 10th nearest TCGA training sample (k = 10) after
   L2-normalising every row, in the frozen model's **standardised 5,000-gene space** (not PCA).
4. **Calibrate on metastases, cross-fitted.** Uses MET500 in-scope labels for fitting.
   5 patient-level folds over the 277 MET500 in-scope patients (stratified by class,
   `evaluate.patient_folds`, seed 0). Each of the 219 untrained cases is assigned at random to
   one fold (balanced, seed 0). For each fold: per-class means and one pooled within-class
   Ledoit-Wolf covariance, fit in the TCGA PCA-50 coordinates on the OTHER four folds' in-scope
   metastases (true MET500 class labels); held-out in-scope patients and that fold's untrained
   cases are scored by Mahalanobis distance to the nearest class. Untrained cases never enter
   any fit. It answers "what if you had a small labelled set of metastases", not whether the
   TCGA-only model generalises.

References (not candidates): frozen confidence (1 - top probability) and the original distance.

## Evaluation (identical for every candidate)

- AUROC, out of scope (53: cholangio 24, bladder 16, melanoma 13) vs in scope (277), and all
  untrained (219 = 53 + 166 other) vs in scope; 1,000-sample bootstrap 95% CIs (cases resampled,
  seed 0).
- Share of untrained caught at 20% false alarms (cutoff flags 20% of in-scope), bootstrap CI.
- Paired bootstrap AUROC difference vs confidence.
- Per-group AUROC (cholangio, bladder, melanoma, 'other' diagnosis group) as secondary.
- **All candidates are reported.** Picking the best of five scores on the same cases is
  optimistic; the best is labelled "most promising, needs a separate test", never "validated".
  It is chosen mechanically as the highest out-of-scope vs in-scope AUROC.
- No threshold or setting is changed after this commit. If a run fails for a code bug, the
  fix and the reason are recorded in the report.

## Also fixed before running (Parts 1 and 3, same session)

**Diagnosis** (`ood_diagnosis.py`), four checks, numbers with n and CIs:
- H1 shift: distances for TCGA held-out (5-fold patient CV, classifier + detector refit per
  fold, as in `ood.py`) vs MET500 in scope vs untrained (medians, IQRs, bootstrap CIs); AUROC of
  TCGA held-out vs MET500 in scope.
- H2 organ / admixture: in-scope distance by biopsy organ (liver, lymph node, soft tissue, bone
  marrow) and by library; untrained-vs-in-scope AUROC within the same organ where both arms have
  n >= 10; Spearman of distance with a liver-tissue score (mean within-sample rank of the 229
  pinned liver genes).
- H3 directions: share of the MET500-vs-TCGA mean shift inside vs outside the top-50 PCs;
  class-conditional shift relative to between-class separation in PCA-50 vs in the classifier's
  centred logit space (TCGA in-sample and held-out logits).
- H4 nearest-class confusion: nearest vs 2nd-nearest class distance; which class is nearest;
  untrained cases vs in-scope metastases of their modal nearest class.

**Conformal** (`conformal.py`):
- Split conformal, alpha = 0.10, quantile `ceil((n+1)(1-alpha))/n` ("higher").
- Scores: LAC (1 - p_true; set = classes with 1 - p_k <= q) and APS (non-randomised primary:
  mass ranked strictly above k plus p_k; set = classes with score <= q); randomised APS
  (u ~ U(0,1), seed 0) as a sensitivity.
- Calibration: TCGA final-recipe out-of-fold probabilities (`final_rna_*` in
  `origin_tcga_oof.parquet`; 5 patient folds; no MET500). TCGA held-out check by cross-conformal
  over those rows (5 patient folds, seed 0).
- MET500 in scope: coverage (bootstrap CI), mean set size, empty-set share; by organ and by
  library. Untrained: set-size distribution and empty-set share.
- Variant: cross-conformal on MET500 in-scope folds (the same 5 folds as candidate 4); untrained
  cases get the sets of their assigned fold.
