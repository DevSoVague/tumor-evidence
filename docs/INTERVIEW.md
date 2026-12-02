# Interview script

> Numbers are from `reports/her2_benchmark.md`, `reports/origin_tcga.md` and
> `reports/origin_external.md` (frozen experiment `f70165f`). Say the sample size with every
> number. If a number here and a report disagree, the report wins.

## 30 seconds

I built a benchmark for one question: **when is molecular evidence enough to make a call, and
when should a model ask for more or hand the case to a person?** I tested it on two problems.
For HER2 breast cancer, DNA settles most calls and a second test only matters for a small
uncertain group. For finding where a metastasis started, I trained on primary tumors only and
tested on 277 real metastases. RNA picks the right origin 85% of the time, and 92% when the
model answers only its most confident 80%.

## 90 seconds

Same question both times: does the next piece of evidence change the answer?

**HER2.** I replayed 762 real breast tumors one assay at a time. DNA alone settles most of
them. In the small group where DNA is uncertain (26 tumors), adding RNA moved balanced
accuracy from 0.60 to 0.65, with wide error bars. The bigger finding was about the labels: the
TCGA clinical record contradicts itself for many tumors, and dropping those 304 raised the
single-assay AUC from about 0.80 to 0.92. The ceiling was the reference label, not the model.

**Tissue of origin.** I trained on 3,456 TCGA primary tumors of five types and froze the model,
genes and cutoffs in a committed config before touching MET500, a separate set of 500
metastatic biopsies. On 277 of them RNA gets the right origin **84.8%** of the time (95% CI
80.9–88.8%), against 99.7% in cross-validation on TCGA. The organ matters: **liver biopsies
are hardest at 71.6%** (n=74). Adding DNA gave nothing.

## 5 minutes

1. **The question (20 s).** A pathology team asks the same thing in both settings: is this
   result enough, or do we need another test or a second opinion?
2. **HER2 (60 s).** DNA, RNA and protein each measure HER2 differently. I replayed tumors
   with DNA visible and RNA and protein hidden, and scored reveal strategies by agreement with
   the recorded clinical HER2 result against the number of assays used. Show X11BR019: DNA is
   amplified but the model is unsure (45% HER2-positive); protein is low; the probability drops
   to 32%; the clinic said negative. Then X09BR004: RNA alone would wrongly drop a strong
   positive from 96% to 59%, protein holds it. *The choice of test matters.*
3. **The label finding (30 s).** FISH-decided labels were actually the hardest for DNA (0.71),
   not the easiest, because FISH is ordered when IHC is borderline. Filtering to self-consistent
   records lifted AUC from 0.80 to 0.92 but only by removing 304 tumors, never by changing a
   label, so I report both.
4. **Tissue of origin setup (60 s).** Five cancer types: breast, prostate, sarcoma, lung,
   esophagus/stomach; bile duct, bladder and melanoma held out as "not trained". TCGA and
   MET500 share unit and 19,063 gene IDs; a PCA shows them mixing. A leak check confirms
   biopsy site and diagnosis never enter the model. **I froze the experiment and pushed it
   before any MET500 prediction, and the run refuses to start if prediction code changed
   afterward.**
5. **Results (90 s).** 84.8% on metastases (n=277) vs 99.7% on primaries. Answering the most
   confident 80% gives 91.9% (n=222); the most confident 50% gives 98.6% (n=139). The liver
   figure: breast in liver 89% (n=36), prostate 53% (n=15), esophagus/stomach 50% (n=12).
   Show MO_1355 (correct, confident) and MO_1536 (breast called sarcoma at 97%: a confident
   miss). Removing 229 liver genes changed liver accuracy by only +1.4%, so liver tissue is not
   the main cause.
6. **What didn't work (30 s).** The cutoff chosen on TCGA answered none of the metastases
   (TCGA is nearly separable), which I predicted in writing before the test; the threshold-free
   curve is the honest result. And confidence alone cannot tell an untrained cancer from a
   trained one: 75% of bile-duct cases still got a confident answer. A distance-based detector I tried afterwards (clearly labelled exploratory) did no better than chance, so I report it as a negative result.

## Questions to expect

| Question | Honest answer |
|---|---|
| Why does DNA add nothing? | On TCGA RNA is already near 100%, and on MET500 DNA alone is 36%. Late fusion didn't beat RNA (paired difference −1.8%, CI −4.7 to +0.7). |
| Is this clinically useful? | No claim. These are metastases of known origin, five common types. Cancer of unknown primary is harder and needs its own cohort. |
| How do you know you didn't tune on MET500? | Freeze commit `f70165f` predates the MET500 report in git history; the run's guard checks code, models and a sha256 for each model file. A fresh clone reproduces identical predictions. |
| Why not a foundation model? | The question was decision-making under uncertainty, not representation. Logistic regression on ranks reaches 99.7% on TCGA; a bigger model would not change which cases are hard. |
| Why did the untrained-cancer detector fail? | Going from primary to metastasis shifts every metastasis about as far from the training data as an untrained cancer (distance 9.2 vs 9.5, TCGA 6.5). Untrained cancers sit between two trained types, for example bile duct between esophagus/stomach classes, so a distance to the nearest class can't see them. Four fixes, pre-registered, none beat confidence. |
| What does conformal prediction show? | Calibrated on primaries, the 90% guarantee collapses on metastases (4% coverage). Calibrated on a small labelled set of metastases it comes back to 91%, with 1.32 origins per list. Always returning the top 2 covers 91.3%, so the gain is shorter lists, not more coverage. |
| What would you do next? | Flagging untrained cancer types is the open problem: I tried a distance-based detector after the test and it did no better than chance (AUROC 0.54, vs 0.72 for confidence), because metastases already sit far from primaries. Next I would calibrate on metastases or train with an explicit "none of these" class, and run an independent RNA-vs-protein check on I-SPY 2. |
| Weakest point? | Small classes: lung n=26, esophagus/stomach n=20 give wide intervals. The label-free MET500 cutoff uses MET500 confidences, never correctness. |
