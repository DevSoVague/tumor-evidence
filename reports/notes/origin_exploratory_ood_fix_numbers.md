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
