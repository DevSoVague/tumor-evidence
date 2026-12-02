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
3. **Little evidence that biopsy organ, liver admixture or library explain it (H2, not
   supported).** These checks are small and indirect, so they do not rule these factors out. In-scope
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
