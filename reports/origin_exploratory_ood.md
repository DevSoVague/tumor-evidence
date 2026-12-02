# EXPLORATORY: flagging untrained cancer types by distance

**Status: exploratory.** Designed after the frozen MET500 results (freeze `f70165f`).
It changes nothing in the frozen experiment, lives outside the frozen paths, and was not
pre-registered. Generated 2026-12-02 15:42 UTC by `python -m tumor_evidence.exploratory.ood`.

## Question

The frozen test showed the model confidently answers many cancers it was never trained on
(for example 75% of bile-duct cases). Does a distance-based score separate trained from
untrained cancers better than the model's confidence?

## Method (fixed before the first run)

- Space: the frozen RNA model's inputs, PCA to 50 components fit on 3399 TCGA primaries.
- **Distance** = Mahalanobis distance to the nearest of the five class centres (pooled
  covariance, Ledoit-Wolf). **Confidence** = 1 − the frozen model's top-class probability.
- Evaluation: 496 MET500 patients with RNA. Labels are used only to score (trained
  vs not), never to fit or choose anything.
- TCGA cutoffs let 95% of held-out TCGA samples pass (5-fold patient-level CV, detector
  and classifier refit in every fold): distance 8.94, confidence score
  0.0060.

## Can the score separate untrained from trained cancers? (AUROC; 0.5 = chance, 1 = perfect)

| not-trained group | n in scope | n not trained | AUROC confidence | flagged at 20% false alarms, confidence | AUROC distance | flagged at 20% false alarms, distance |
|---|---|---|---|---|---|---|
| out of scope (bile duct, bladder, melanoma) | 277 | 53 | 0.722 (0.660-0.785) | 40% | 0.541 (0.473-0.611) | 6% |
| all not-trained (out of scope + other) | 277 | 219 | 0.681 (0.632-0.721) | 35% | 0.547 (0.491-0.597) | 12% |
| cholangio | 277 | 24 | 0.661 (0.574-0.744) | 25% | 0.544 (0.453-0.635) | 4% |
| bladder | 277 | 16 | 0.813 (0.718-0.892) | 62% | 0.554 (0.444-0.664) | 12% |
| melanoma | 277 | 13 | 0.720 (0.635-0.796) | 38% | 0.518 (0.402-0.620) | 0% |
| 'other' diagnosis group | 277 | 93 | 0.653 (0.590-0.717) | 33% | 0.546 (0.488-0.609) | 12% |

## At the TCGA-chosen cutoff

A case is **flagged** when its score is above the cutoff chosen on TCGA.

| cases | n | flagged, confidence | flagged, distance |
|---|---|---|---|
| in scope (false alarms) | 277 | 74.4% (69.3%-79.4%) | 55.2% (49.1%-61.0%) |
| out of scope | 53 | 100.0% (100.0%-100.0%) | 71.7% (60.4%-83.0%) |
| other cancers | 166 | 94.0% (90.4%-97.6%) | 68.1% (61.4%-75.3%) |

![ood](origin_exploratory_ood.png)

## How to read this

- **AUROC** is the chance that a randomly chosen untrained case scores as less familiar than a
  randomly chosen trained one. Compare the two columns: a higher distance AUROC means distance
  is the better detector.
- **Flagged at 20% false alarms** is the share of untrained cases caught if you accept wrongly
  flagging 20% of trained ones.
- **TCGA-chosen cutoff**: in-scope MET500 cases are metastases, which differ from the primary
  tumors the cutoff was set on, so a good share of them is flagged too. That is the cost of
  using a cutoff learned on primaries.

## Limitations

- Exploratory and post hoc: the method was chosen after seeing MET500 results (although its
  settings were fixed before this run and nothing was tuned on MET500).
- "Not trained" groups are small (bile duct 24, bladder 16, melanoma 13) and heterogeneous.
  "Other" is a mix of many cancer types, some of which are close to trained types.
- A cancer that looks like a trained type (bile duct resembles esophagus/stomach) is hard for
  any distance score, however good.
- Biopsy organ and library are not controlled for here.
