# Results and limitations

Last updated: 2026-12-02. Every number below comes from a committed report in `reports/`,
named in each section. 95% confidence intervals come from 1,000 bootstrap resamples of
patients unless stated otherwise. For the plan and decisions see [README.md](README.md); for
the chronological record see [WORKLOG.md](WORKLOG.md).

The two projects share one question: given the molecular evidence in hand, can a model make a
reliable call, and when should it ask for more evidence or defer?

## 1. HER2: does a second assay change the call?

**Setup.** One row per breast tumor: ERBB2 DNA copy number, ERBB2 RNA, HER2 protein, and the
clinical HER2 result (IHC and/or FISH). Logistic models for each set of revealed assays (DNA,
DNA+RNA, DNA+protein, all three), 5-fold cross-validation on TCGA, then applied unchanged to
CPTAC. Reveal strategies are scored by balanced accuracy against the clinical result versus
the number of assays revealed. Source: `reports/her2_benchmark.md`.

| Cohort and labels | Tumors (HER2+) | AUC of each assay alone: DNA / RNA / protein | Balanced accuracy: DNA only → all three |
|---|---|---|---|
| TCGA, original labels | 762 (164) | 0.80 / 0.81 / 0.76 | 0.753 → 0.747 |
| TCGA, strict labels | 459 (88) | 0.92 / 0.93 / 0.86 | 0.854 → 0.860 |
| CPTAC 2020 (central review) | 95 (13) | 0.99 / 0.96 / 0.95 | 0.962 → 0.962 |

Findings:

- **DNA alone settles most tumors.** Extra assays matter only where DNA is uncertain. Among
  26 strict-label TCGA tumors with P(HER2+ | DNA) between 0.2 and 0.8, adding RNA moved
  balanced accuracy from 0.603 to 0.648 (CI 0.479–0.818).
- **The clinical label is the main ceiling.** The strict label keeps only tumors whose IHC
  score, IHC status, FISH status and FISH ratio agree with each other. It never changes a
  label: all 458 tumors in both sets keep theirs, and 304 are dropped. DNA scores AUC 0.92 on
  the kept tumors and 0.68 on the dropped ones, so the gain is about *which* tumors are
  scored. The filter may favor easier cases.
- **FISH-decided labels were the hardest for DNA, not the easiest:** balanced accuracy 0.71
  (n=190) vs 0.75 for IHC-decided (n=451). FISH is mostly ordered when IHC is borderline.
- **The adaptive policy picked RNA every time** at the band chosen on TCGA, so it matched
  "always RNA first".
- **On CPTAC no tumor flips** from a wrong call to a right one at 0.5. The demo cases
  (X11BR019, X09BR004, X09BR007) show probability shifts and one honest miss.

**Independent check on I-SPY 2** (`reports/her2_ispy2.md`; 736 patients, 224 HER2+; RNA
arrays and RPPA protein, no copy number):

| Cohort | n (HER2+) | AUC RNA | AUC protein | Protein − RNA (paired) |
|---|---|---|---|---|
| TCGA strict | 459 (88) | 0.934 | 0.860 | −0.074 (−0.119 to −0.035) |
| CPTAC 2020 | 95 (13) | 0.957 | 0.955 | −0.002 (−0.080 to +0.063) |
| I-SPY 2 | 736 (224) | 0.933 | 0.945 | +0.012 (−0.003 to +0.028) |

Protein's deficit on TCGA did not replicate. Adding protein to RNA on I-SPY 2 changed
balanced accuracy by +0.005 (−0.007 to +0.016). Among the 119 tumors where RNA alone was
uncertain, adding protein changed 16 calls: 10 wrong calls became right and 6 right calls
became wrong (all 736 patients: 18 changed, 12 fixed, 6 broken).

## 2. Tissue of origin for metastases

**Setup.** Five in-scope classes (breast, prostate, sarcoma, lung NSCLC,
esophagus/stomach), trained on TCGA primary tumors only. Three held-out "out of scope" types
(bile duct, bladder, melanoma). Features: per-sample ranks of 18,489 RNA genes (label-free
floor filter), 299 driver-gene mutations, and within-cohort tumor mutation burden. Model:
multinomial logistic regression with temperature scaling; RNA and DNA are combined by late
fusion. The model, features, gene lists and thresholds were frozen in commit `f70165f` before
any MET500 prediction. A guard refuses the MET500 run if anything frozen changes afterwards.
Sources: `reports/origin_tcga.md`, `reports/origin_external.md`.

| Model | TCGA, 5-fold CV (top-1) | MET500 metastases, top-1 | MET500, top-2 |
|---|---|---|---|
| RNA only | 99.7% (99.5–99.9), n=3,399 | **84.8% (80.9–88.8), n=277** | 91.3% |
| DNA only | 62.3% (60.5–64.1), n=3,100 | 36.1% (30.7–41.8), n=280 | 54.3% |
| RNA + DNA | 99.5% (99.2–99.7), n=3,043 | 82.1% (77.1–86.4), n=280 | 89.6% |

Findings:

- **Moving from primaries to metastases costs about 15 points.** DNA adds nothing: the paired
  RNA+DNA − RNA difference on MET500 is −1.8% (−4.7 to +0.7).
- **By biopsy organ (RNA only):** lymph node 93.2% (n=73), soft tissue 89.8% (n=49), bone
  marrow 84.2% (n=38), **liver 71.6% (60.8–82.4, n=74)**. In the liver: breast 88.9% (n=36),
  prostate 53.3% (n=15), esophagus/stomach 50.0% (n=12; top-2 100%).
- **Liver tissue does not explain the liver errors.** Removing 229 liver-specific genes
  (defined on TCGA normal liver before the test) changed liver accuracy by +1.4%
  (0.0 to +4.1).
- **Subtypes absent from TCGA** drop to 70.6% (n=34). Neuroendocrine prostate: 25% (n=8).
- **Deferral.** The pre-registered TCGA threshold (answer when P ≥ 0.99981) answered
  **0 of 277** metastases, as predicted before the test: TCGA is nearly separable. The
  threshold-free view is the usable result: answering the most confident 80% gives 91.9%
  (86.5–95.9, n=222), the most confident 50% gives 98.6% (n=139). A pre-registered,
  label-free MET500 threshold (0.765) answered 80.1% at 91.9%. That threshold uses MET500
  confidence scores and the recorded in-scope group, never correctness.
- **Out-of-scope cancers.** At the label-free threshold the model confidently answers 75% of
  bile duct (mostly as esophagus/stomach), 38% of bladder, 62% of melanoma (mostly as sarcoma)
  and 66% of other cancers.

## 3. Exploratory follow-ups (post hoc; the frozen experiment is unchanged)

All of this was designed after seeing the MET500 results. Methods were committed before
each first run (`7ff7b83`, `e4ea3d8`). The code lives outside the frozen paths, and the freeze
guard still passes.

**Why a distance-based "untrained cancer" detector failed** (`reports/origin_exploratory_ood.md`,
`origin_exploratory_ood_diagnosis.md`):

- It used Mahalanobis distance to the nearest class centre in the frozen model's space. AUROC
  for untrained (53) vs in-scope (277) was **0.54 (0.47–0.61)**, about chance. Plain
  confidence scored 0.72 (0.66–0.78).
- **Every metastasis shifts away from TCGA, trained or not.** Median distance: TCGA held-out
  6.52, in-scope metastases 9.19, untrained 9.47. Distance mostly measures
  "metastasis vs primary" (TCGA held-out vs MET500 in-scope AUROC 0.91).
- **Untrained cancers sit between two trained classes, not farther out.** Bile duct sits
  next to esophagus/stomach, bladder next to lung, melanoma next to sarcoma. A nearest-class
  distance cannot see that.
- There was little evidence that biopsy organ, liver admixture or RNA library explain the
  failure, but these checks were small and indirect and do not rule them out.

**Pre-registered fixes** (`reports/origin_exploratory_ood_fix.md`; out-of-scope vs in-scope
AUROC). None beat confidence (0.72):

| Score | AUROC |
|---|---|
| Max-logit | 0.70 |
| Energy | 0.69 |
| Calibrated on labelled metastases (cross-fitted) | 0.68 (0.71 on all untrained) |
| kNN distance | 0.60 |
| Relative Mahalanobis | 0.58 |

Every difference from confidence has a CI that includes 0. A ratio of nearest to
2nd-nearest class distance (AUROC 0.75) was noticed after the fact and is untested.

**Conformal prediction sets, α = 0.10** (`reports/origin_exploratory_conformal.md`):

| Calibrated on | Evaluated on | Coverage (target 90%) | Sets |
|---|---|---|---|
| TCGA (held-out folds) | TCGA held-out (3,399) | 89.9% (LAC), 90.0% (APS) | mostly one class |
| TCGA | MET500 in scope (277) | 4.3% (LAC); 97.8% (APS) | LAC: 95.7% empty; APS: 4 of 5 classes |
| MET500 in scope (cross-conformal) | MET500 in scope (277) | 91.0% (252/277, LAC); liver 82.4% (61/74) | mean 1.32 classes |
| none: always the top 2 origins | MET500 in scope (277) | 91.3% (253/277); liver 86.5% | always 2 |

Calibration learned on primaries does not hold on metastases. Calibrating on labelled
metastases restores coverage, but simply returning the model's top 2 origins covers about as
many (253 vs 252 of 277). Conformal's only gain is shorter lists (1.32 vs 2 origins), and it
needed labelled metastases to get there. In the liver it covers fewer than top-2 (82.4% vs
86.5%). The first version of this analysis used a cutoff one rank too high (sets slightly too
large; mean 1.36). It was corrected on 2026-12-02 and has a regression test. No version produced empty ("none of these") sets for untrained
cancers: 0 of 219 under cross-conformal.

## 4. Limitations

- **Known-origin metastases only.** This is not a cancer-of-unknown-primary validation; CUP
  tumors are harder by definition and need their own cohort.
- **Small classes.** Lung (n=26) and esophagus/stomach (n=20) in MET500, and the untrained
  groups (13–24 each), give wide intervals.
- **One external cohort.** MET500 is a single center's sequencing; TCGA primaries come from
  many centers. The two cohorts' RNA quantification differs (featureCounts vs RSEM); per-sample
  ranks reduce this, but it remains a source of shift.
- **HER2 reference labels.** 304 of 762 usable TCGA tumors (40%) lack a self-consistent
  clinical record: their fields contradict each other, or the score or ratio is missing. In I-SPY 2, an mRNA array assay (TargetPrint) may have contributed to some
  labels, which would favor RNA.
- **Platforms differ across HER2 cohorts:** SNP-array vs exome copy number; RSEM, FPKM and
  arrays for RNA; RPPA vs mass spectrometry, and microdissected vs bulk tissue for protein.
- **Exploratory analyses are post hoc.** They were chosen after the frozen results, and
  picking the best of several scores on the same cases is optimistic.
- **No untrained-cancer detector works yet.** Confidence alone catches about 40% of untrained
  cases at a 20% false-alarm rate.

## 5. Reproducing

`make reproduce` (or `bash scripts/reproduce.sh`) rebuilds every result from public data:
environment, downloads, HER2, tissue of origin including the frozen MET500 test, and the
exploratory analyses. It then compares each regenerated report with the committed version,
ignoring timestamps and runtimes. It never re-runs the steps that write frozen files
(`liver-genes`, `fit-final`, `write-frozen`); the frozen models in `models/origin/` are used
as committed. TCGA training does rewrite one frozen input (`reports/origin_tcga_selection.json`);
the script checks that it matches the frozen copy apart from its timestamp, then restores the
committed file before the guarded MET500 step. It takes about 15 minutes on an 8-CPU, 32 GB
machine.
