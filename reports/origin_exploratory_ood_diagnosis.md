# EXPLORATORY: why the distance detector failed (diagnosis)

Status: exploratory, post hoc (designed after the frozen MET500 results; freeze f70165f unchanged)

Generated 2026-12-02 16:00 UTC by `python -m tumor_evidence.exploratory.ood_diagnosis`
on te-dev (67 s: load 10 s, TCGA 5-fold CV 24 s). The four checks were
specified before this run: they are listed in the plan file committed in `e4ea3d8` (pushed
10:55:55 EST). This module itself is not committed yet (left for review). Nothing is fit on
MET500. First run 15:56 UTC; this file is from a rerun at 16:00 UTC after a plotting-only change
(deprecated `vert=` argument), and every number was identical.

**Distance** = Mahalanobis distance to the nearest of the five TCGA class centres in PCA-50 of
the frozen RNA model's space (pooled Ledoit-Wolf covariance), exactly as in `ood.py`. MET500
cases are scored by the detector fit on all 3399 TCGA primaries; TCGA cases by the
detector of the CV fold that held them out. CIs: 1,000 bootstrap resamples.

## H1. Primary -> metastasis shift

| group | n | median distance (95% CI) | IQR | above TCGA 95% cutoff (8.94) |
|---|---|---|---|---|
| TCGA held-out primaries (5-fold CV) | 3399 | 6.52 (6.47 to 6.57) | 5.77-7.36 | 5% |
| MET500 in scope | 277 | 9.19 (8.89 to 9.45) | 8.06-10.87 | 55% |
| MET500 out of scope (all) | 53 | 9.47 (9.35 to 9.89) | 8.61-10.04 | 72% |
|   cholangio | 24 | 9.60 (9.33 to 9.96) | 9.19-10.05 | 79% |
|   bladder | 16 | 9.45 (8.58 to 10.20) | 8.57-10.27 | 62% |
|   melanoma | 13 | 9.36 (8.56 to 9.94) | 8.56-9.94 | 69% |
| MET500 other untrained | 166 | 9.50 (9.27 to 9.76) | 8.62-10.46 | 68% |

- In-scope metastases minus TCGA held-out primaries (median): **2.67 (2.41 to 2.95)**.
- Out of scope minus in scope: **0.28 (-0.01 to 0.73)**; all untrained minus in scope:
  0.31 (-0.01 to 0.63).
- AUROC, TCGA held-out primaries vs MET500 in-scope metastases: distance
  **0.909 (0.893 to 0.923)**; confidence 0.962 (0.955 to 0.968).
  For comparison, out of scope vs in scope by distance: 0.541 (0.472 to 0.610).
- Sensitivity (MET500 scored by the five CV-fold detectors, averaged, so both sides use
  detectors fit on 80% of TCGA): medians in scope 9.15, out of scope
  9.47, other 9.42.

## H2. Biopsy organ and normal-tissue admixture

Distance by biopsy organ (median, IQR):

| biopsy organ | in scope: n | in scope: median (IQR) | out of scope: n | out of scope: median (IQR) | other untrained: n | other untrained: median (IQR) |
|---|---|---|---|---|---|---|
| liver | 74 | 8.98 (8.04-10.48) | 22 | 9.53 (9.24-9.95) | 38 | 9.89 (9.09-11.19) |
| lymph_node | 73 | 9.23 (7.93-10.54) | 10 | 9.20 (8.40-9.82) | 30 | 9.67 (8.54-10.19) |
| soft_tissue | 49 | 9.27 (8.27-10.73) | 6 | 9.89 (9.47-10.20) | 40 | 9.26 (8.26-10.33) |
| bone_marrow | 38 | 10.90 (9.27-12.46) | 1 | 11.72 (11.72-11.72) | 6 | 10.61 (9.66-11.14) |
| other organs | 43 | 8.51 (7.61-9.60) | 14 | 9.45 (8.57-10.24) | 52 | 9.35 (8.59-10.16) |

Untrained vs in scope within the same organ (both arms n >= 10):

| organ | comparison | n untrained | n in scope | AUROC distance | AUROC confidence |
|---|---|---|---|---|---|
| liver | out of scope | 22 | 74 | 0.58 (0.47 to 0.70) | 0.61 (0.48 to 0.73) |
| liver | all untrained | 60 | 74 | 0.64 (0.54 to 0.73) | 0.60 (0.50 to 0.70) |
| lymph_node | out of scope | 10 | 73 | 0.49 (0.32 to 0.69) | 0.77 (0.66 to 0.88) |
| lymph_node | all untrained | 40 | 73 | 0.53 (0.43 to 0.64) | 0.76 (0.68 to 0.84) |
| soft_tissue | all untrained | 46 | 49 | 0.48 (0.36 to 0.59) | 0.69 (0.59 to 0.79) |
| all organs | out of scope | 53 | 277 | 0.54 (0.47 to 0.61) | 0.72 (0.66 to 0.78) |
| all organs | all untrained | 219 | 277 | 0.55 (0.50 to 0.60) | 0.68 (0.63 to 0.73) |

- In-scope liver minus in-scope other organs (median distance): -0.29 (-0.81 to 0.18).
- Liver-tissue score (mean within-sample rank of 229 pinned liver genes): median
  0.503 in in-scope liver biopsies vs
  0.230 in other organs. Spearman rho with distance:
  all in scope (n=277) 0.05 (-0.06 to 0.17); in-scope liver biopsies
  (n=74) 0.15 (-0.11 to 0.40).

By RNA library:

| library | in scope: n | in scope: median | out of scope: n | out of scope: median | other untrained: n | other untrained: median |
|---|---|---|---|---|---|---|
| polyA | 209 | 9.23 | 44 | 9.57 | 131 | 9.58 |
| capture | 68 | 9.08 | 9 | 9.41 | 35 | 9.30 |

- In scope, capture minus polyA (median distance): -0.15 (-0.67 to 0.59).

## H3. Which directions carry the shift

Space: the frozen model's standardised 5,000-gene space. The top-50 PCs (fit on TCGA) hold
66.4% of TCGA variance and 1.0% of the dimensions.

| shift vector | share inside top-50 PCs | length (SD units, 5,000-gene space) |
|---|---|---|
| MET500 in scope minus TCGA, within class (weighted by MET500 n) | 42.7% | 46.6 |
| MET500 in scope minus TCGA, pooled | 25.2% | 38.3 |
| MET500 out of scope minus TCGA, pooled | 30.6% | 42.6 |
| MET500 all untrained minus TCGA, pooled | 29.8% | 39.8 |
| MET500 out of scope minus MET500 in scope | 67.4% | 27.7 |

Cosine between the in-scope and out-of-scope shifts (MET500 minus TCGA, PCA-50, whitened by
the detector's covariance): **0.42** (1 = same direction).

Shift relative to class separation (same Mahalanobis units within each space):

| space | metastasis shift (Mahalanobis, within class) | median between-class separation | shift / separation | per class shift |
|---|---|---|---|---|
| PCA-50 (the detector's space), TCGA all | 6.79 | 15.47 | 0.44 | breast 4.5, prostate 11.0, sarcoma 4.8, lung_nsclc 4.6, esophagogastric 5.7 |
| classifier logits (centred), TCGA in-sample, frozen model | 4.58 | 12.42 | 0.37 | breast 3.7, prostate 6.8, sarcoma 2.9, lung_nsclc 3.7, esophagogastric 3.9 |
| classifier logits (centred), TCGA held-out (CV fold models) | 4.16 | 11.54 | 0.36 | breast 3.4, prostate 6.3, sarcoma 2.5, lung_nsclc 3.2, esophagogastric 3.4 |

The ratio is the useful number: 0.44 in the
detector's PCA-50 space vs 0.36 in the classifier's logit space
(held-out TCGA reference). Logit dimensions: 4 (5 centred logits), PCA: 50.

## H4. Nearest-class confusion

| group | n | median d1 | median d2 | median gap d2-d1 | median ratio d1/d2 | nearest = predicted class |
|---|---|---|---|---|---|---|
| TCGA held-out | 3399 | 6.52 | 13.35 | 6.67 | 0.49 | - |
| in scope | 277 | 9.19 | 13.46 | 4.16 | 0.68 | 91% |
| cholangio | 24 | 9.60 | 10.43 | 0.82 | 0.92 | 88% |
| bladder | 16 | 9.45 | 10.30 | 0.70 | 0.93 | 50% |
| melanoma | 13 | 9.36 | 13.25 | 3.78 | 0.71 | 92% |
| other untrained | 166 | 9.50 | 11.84 | 1.66 | 0.85 | 80% |

d1 = distance to the nearest class centre (the detector's score), d2 = to the 2nd nearest.

Nearest class by group (counts):

| group | breast | esophagogastric | lung_nsclc | prostate | sarcoma |
|---|---|---|---|---|---|
| in scope | 88 | 21 | 54 | 64 | 50 |
| cholangio | 0 | 19 | 4 | 0 | 1 |
| bladder | 0 | 5 | 11 | 0 | 0 |
| melanoma | 1 | 1 | 0 | 0 | 11 |
| other untrained | 17 | 44 | 51 | 0 | 54 |

Untrained cases vs in-scope metastases of their modal nearest class:

| untrained group | modal nearest class | share nearest to it | untrained: median distance to it | in-scope metastases of that class: median distance to own centre | difference (95% CI) |
|---|---|---|---|---|---|
| cholangio | esophagogastric | 79% | 9.59 (n=19) | 9.30 (n=20) | 0.30 (-1.20 to 1.16) |
| bladder | lung_nsclc | 69% | 9.92 (n=11) | 8.63 (n=26) | 1.30 (-0.29 to 2.17) |
| melanoma | sarcoma | 85% | 9.36 (n=11) | 8.62 (n=49) | 0.74 (-0.45 to 1.53) |
| other untrained | sarcoma | 33% | 9.24 (n=54) | 8.62 (n=49) | 0.62 (-0.27 to 1.69) |

Descriptive only (not a candidate): AUROC of d1/d2 for out of scope vs in scope
0.751 (0.689 to 0.809).

![diagnosis](origin_exploratory_ood_diagnosis.png)

## Why it failed

Written by hand after reading the tables above. It claims only what they show.

1. **Distance mostly measures "metastasis vs primary" (H1, supported).** In-scope metastases sit
   2.67 (2.41-2.95) units further from TCGA than held-out TCGA primaries do (AUROC 0.909 for
   telling the two apart), and 55% of them exceed the TCGA 95% cutoff. Untrained cancers are
   only 0.28 (-0.01 to 0.73) further than in-scope metastases. The shared shift is about ten times
   the trained-vs-untrained difference, so the distance ranks cases mostly by metastasis-ness.
2. **Untrained cancers are not "far out", they sit between classes (H4, supported).** Each
   untrained group is about as far from its nearest class as in-scope metastases are from their
   own class (cholangio -> esophagogastric +0.30, -1.20 to 1.16; bladder -> lung +1.30, -0.29 to
   2.17; melanoma -> sarcoma +0.74, -0.45 to 1.53; all CIs include 0). Bile duct and bladder differ
   in being nearly as close to a second class (d1/d2 0.92-0.93 vs 0.68 in scope). Nearest-class
   distance cannot see that, while a margin-type score can (d1/d2 AUROC 0.751 descriptively;
   confidence 0.722). Melanoma is the exception: close to sarcoma only (d1/d2 0.71).
3. **Biopsy organ, liver admixture and library do not explain it (H2, not supported).** In-scope
   liver biopsies are not further than other organs (-0.29, -0.81 to 0.18). The liver-tissue
   score does not track distance (rho 0.05, -0.06 to 0.17; within liver 0.15, -0.11 to 0.40).
   Capture and polyA do not differ (-0.15, -0.67 to 0.59). Comparing within the same organ does
   not recover a signal (lymph node 0.49, soft tissue 0.48). The exception is all untrained within
   liver, 0.64 (0.54-0.73). Bone-marrow metastases are the furthest (median 10.90, n=38), but
   this was not a pre-specified comparison.
4. **Direction analysis gives only weak support (H3).** 43% of the within-class metastasis
   shift lies inside the detector's 50 PCs (which hold 66% of TCGA variance), so the detector sees
   a large part of it. The untrained-vs-in-scope difference is mostly inside those PCs (67%),
   so it is visible, but small next to the shared shift. Relative to class separation, the
   classifier's logit space shifts only somewhat less than PCA-50 (0.36 held-out vs 0.44): the
   hypothesis that discriminative directions are much more stable is not clearly supported.
   The in-scope and out-of-scope shifts point partly the same way (whitened cosine 0.42).

**In one sentence:** the distance score failed because the primary-to-metastasis shift moves
every metastasis, trained or not, about the same amount away from TCGA, and the untrained
cancers here are not further out than that; they are ambiguous between two trained classes,
which a nearest-class distance does not measure.

## How to read this

- **Distance** measures how unusual a sample looks compared with the TCGA primaries the model
  was trained on, in the model's own gene space. A good untrained-cancer detector needs
  untrained cancers to be further away than in-scope metastases.
- **AUROC 0.5** means the score cannot tell the two groups apart; 1.0 means perfectly.
- **Shift share inside the top-50 PCs**: the detector only sees those 50 directions. A shift
  that falls outside them is invisible to it.
- **Shift / separation**: how far metastases move from their own class, in units of how far
  apart the classes are. Small in the classifier's logit space means the classifier is barely
  disturbed; large in PCA-50 means the distance score is.

## Limitations

- Exploratory and post hoc. These checks explain a result already seen; they are not a test.
- Small groups: bile duct 24, bladder 16, melanoma 13; organ-level comparisons are smaller.
- The liver score is the only normal-tissue admixture proxy (no pinned gene sets for lymph
  node, soft tissue or marrow), and it is a proxy, not a measured tumour purity.
- MET500 is scored by a detector fit on all TCGA, TCGA by fold detectors (fit on 80%); the
  sensitivity row in H1 checks this asymmetry.
- In-sample TCGA logits are more extreme than held-out ones; H3 reports both.
