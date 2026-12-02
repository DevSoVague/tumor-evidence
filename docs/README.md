# Project plan (ground truth)

> **Living document.** This is the current source of truth for what we're building, in what
> order, and what's been decided. Update it whenever a decision changes. Do not keep separate
> copies elsewhere. Last updated: **2026-12-02**.

| Doc | What it answers |
|---|---|
| **This file** | Goals, schedule, status, decisions, open questions |
| [FSD.md](FSD.md) | *Functional spec:* what each project does, from the viewer's side. Flows, screens, acceptance criteria |
| [INTERVIEW.md](INTERVIEW.md) | 30 s / 90 s / 5 min scripts and likely questions, from verified numbers |
| [TSD.md](TSD.md) | *Technical spec:* how it works. Pipeline workflow, data, label rules, models, evaluation, Brev infrastructure |
| [../README.md](../README.md) | Quickstart and commands |

## The one-line pitch

**Is the evidence enough to decide, and if not, what should happen next?** Both projects ask
this question and share one codebase:

1. **HER2: "Which test would you run next?"** A breast tumor's DNA result for HER2 is
   ambiguous. Would revealing RNA or protein resolve it? Replay real tumors one assay at a
   time and score each reveal strategy by **agreement with the clinical HER2 result vs. the
   number of assays revealed**. *(Warm-up, about 3 days.)*
2. **Tissue of origin with deferral.** Predict where a metastasis started from DNA and RNA,
   or flag it for review when the evidence is weak. Train on TCGA primaries and test on
   MET500 metastases. *(Main project.)*

Shared machinery: calibrated probabilities, a decision threshold, and a "cost curve" showing
what each extra step (one more assay, or one more deferred case) buys.

## Constraints

| Constraint | Value |
|---|---|
| Timeline | 2–3 weeks to demo-ready; a complete, honest project at the **end of week 2** |
| Budget | **$100 Brev credit**. Stop the instance after every session |
| Compute | Brev `te-dev`: GCP n2d-standard-8 (8 vCPU, 32 GiB, 128 GiB disk), CPU, ~$0.30/hr running, ~$0.03/hr stopped. Switch to the cheapest stoppable GPU (A10 / L40S) for week 2 if needed |
| Stack | Python 3.12, uv, pandas, scikit-learn, Streamlit; RAPIDS (cudf/cuml) optional on GPU |
| Data access | Open, processed data only. No dbGaP/EGA (approval wouldn't arrive in time) |
| Audience | Interview demo: one real case where the next test changed the answer, then results across all held-out cases |

## Schedule and status

Legend: ✅ done · 🔄 in progress · ⬜ not started · ✂️ cut

### Week 1: shared base + HER2

| Day | Work | Done when | Status |
|---|---|---|---|
| 1 | Repo, `te` CLI, pinned data download, HER2 table + audit, Streamlit skeleton, Brev setup | `te her2 audit` runs on Brev | ✅ (Brev 2026-12-02: tests pass (24 then; 40 now), audit identical to laptop) |
| 2 | HER2 models: one calibrated logistic regression per observed set {DNA}, {DNA+RNA}, {DNA+protein}, {all} | Calibration plots, CV AUC per set | ✅ AUC/Brier/ECE in `reports/her2_benchmark.md` (ECE ≤ 0.04); reliability plot pending |
| 3 | Reveal policies (DNA only / always RNA / always protein / all / adaptive) and cost–agreement curve | Frontier plot with bootstrap CIs, split by `her2_decided_by` | ✅ original + strict labels; frontier chart in the app |
| 4 | CPTAC replay, Streamlit reveal page, pick the interview case | Demo case chosen; page works through port-forward | ✅ page built + smoke-tested on Brev; featured cases X11BR019, X09BR004, X09BR007; viewed in a browser by the user 2026-12-02 (works; "how to read this page" explainer added) |
| 5 | Tissue of origin: download TCGA pan-cancer + MET500; audit **unique patients** per candidate type with known origin, biopsy organ, usable RNA, usable DNA, and **both from the same specimen**; show exclusions and missing library metadata; spot-check joins against source files | One table you can approve classes from (~20 paired patients per in-scope type; if only RNA has coverage, RNA becomes the primary external benchmark and DNA+RNA is reported on the paired subset) | ✅ audit done + reproduced (2026-12-02); classes approved (all 5) |

### Week 2: tissue of origin

| Day | Work | Done when | Status |
|---|---|---|---|
| 6 | Make the comparison fair: align gene IDs, units, label definitions and assay coverage; keep *unmeasured DNA* distinct from *measured, no mutation*; DNA-only / RNA-only / combined on the **same patients**; PCA colored by cohort, primary origin and library | Reproducible feature table + exclusion summary + a check that biopsy organ, diagnosis text and sample IDs never enter the model | ✅ `te origin features` on Brev (104 s): 3,956 samples, RNA 3,895 × 19,063, DNA 3,600 × (299 drivers + TMB); leakage check passes; `reports/origin_features.md` |
| 7–8 | Regularized RNA-only and DNA-only models, then combined. Split TCGA by patient; feature selection and calibration inside training folds. Deferral target picked on TCGA (e.g. answer 80% of cases), error measured on the answered cases | Held-out TCGA table: accuracy by cancer type, calibration, **paired difference combined vs. RNA-only** (the simpler model can win) | ✅ day 7 (2026-12-02): `te origin train`, 72 s; `reports/origin_tcga.md`. RNA-only 99.7% top-1 (n=3,399), DNA-only 62.3% (n=3,100), combined 99.5% (paired n=3,043); combined − RNA −0.2% (−0.4 to 0.0) |
| 8 | **Freeze**: commit the class map, features, preprocessing, model or training recipe, deferral threshold, planned analyses, out-of-scope classes and liver-gene list (`configs/frozen.yaml`). Record the commit hash in the report | Someone can reproduce the exact model behind the first MET500 predictions; later changes are labeled exploratory | ✅ **freeze commit `f70165f64374f695c89ab41091d148668c8737ae`** (code + models `01893c4`), pushed 2026-12-02 03:03 EST; `require_frozen()` passes on laptop and te-dev |
| 9–10 | MET500 external test: top-1/top-2, per-class counts, error vs. coverage, how often an out-of-scope cancer is confidently assigned a known class; apply the frozen threshold and report the coverage it **actually** achieves | Flagship figure: **for biopsies from the same organ (liver if the audit supports it), can the model tell different primaries apart?** With patient counts and uncertainty | ✅ freeze `f70165f` → `te origin external` (2026-12-02 03:05 EST); reproduced from a fresh clone 09:52 EST, predictions identical |
| | **End of week 2: complete, honest project** | | |

### Week 3: polish (optional)

| Day | Work | Status |
|---|---|---|
| 11–12 | Case-review Streamlit page; polish both pages; demo runs from a clean clone | 🔄 case-review page built, script-tested **and viewed in a browser by the user** (10:2x EST, via port-forward; chart-label fix applied); interview script written (`docs/INTERVIEW.md`); demo runs from a clean clone ✅ |
| 13 | Stretch: conformal prediction sets + coverage under shift; GPU path timing | ⬜ |
| 14–15 | Write-up (results table, limitations), rehearse the 30s / 90s / 5-min story | ⬜ |

## What we know so far (from the first audit, 2026-12-01)

| | CPTAC 2020 | TCGA BRCA |
|---|---|---|
| Usable tumors (3 assays + definite label) | 95 | 762 |
| …HER2-positive | **13** | **164** |
| DNA amplified, clinically negative | 4 | 10 |
| HER2-positive without DNA amplification | 0 | **76** |
| Labels decided by FISH (a DNA test) | n/a | 190 |

- CPTAC is too small to develop on. **Develop on TCGA, replay on CPTAC.**
- Early demo candidates: **X11BR019** and **X03BR013** (CPTAC), superseded by the three cases below. DNA is amplified and protein is
  low, and the clinic called both negative, so protein got it right.
- The 76 TCGA HER2-positive tumors without amplification are where revealing the next
  assay should matter most.

### First benchmark run (2026-12-02, Brev): TCGA clinical labels limit the result

- On TCGA, every model reaches only **AUC ~0.80**, and revealing RNA or protein adds
  **nothing** over DNA (balanced accuracy 0.753 → 0.747). On CPTAC, with centrally reviewed
  labels, single assays reach **AUC 0.96–0.99**.
- The cause is the reference label, not the code. The 76 "positive without amplification"
  TCGA tumors look like negatives on **all three** assays: median RNA z 0.18, median protein
  z −0.06. Only 11 of 76 rise above the 95th percentile of negatives on RNA or protein.
- The clinical record contradicts itself: 9 tumors labeled positive have **IHC score 1+**,
  which is negative by definition, and 29 are "FISH positive" with no research amplification.
- **Done (same day):** added a *strict* clinical label (`tcga_strict_label`: internally
  consistent IHC score + status + FISH status + ratio, clinical fields only). Results:

| TCGA labels | n (HER2+) | Single-assay AUC DNA / RNA / protein | Balanced acc: DNA only → everything |
|---|---|---|---|
| original | 762 (164) | 0.80 / 0.81 / 0.76 | 0.75 → 0.75 |
| strict | 459 (88) | 0.92 / 0.93 / 0.86 | 0.85 → 0.86 |
| *CPTAC (central review)* | *95 (13)* | *0.99 / 0.96 / 0.95* | *0.96 → 0.96* |

- **Correction (2026-12-02, verified on Brev):** the strict label **never relabels** a
  tumor. All 458 tumors in both sets keep the same label; it only **drops 304 tumors**
  whose clinical records contradict themselves. The AUC rise is about *which tumors are
  scored*: DNA AUC is 0.92 on the kept tumors even under the original labels, and **0.68 on
  the 304 dropped**. Caveat: the filter may favor easier cases.
- **By clinical test (original labels, DNA-only balanced accuracy):** IHC-decided 0.75
  (n=451), IHC+FISH 0.79 (n=121), **FISH-only 0.71 (n=190)**. FISH-decided labels are the
  *hardest* for DNA, not the easiest. FISH is mostly ordered when IHC was equivocal, i.e.
  borderline tumors. The circularity worry didn't show up in the data.
- **Reveals:** the extra assays matter only in a small DNA-uncertain group: 26 strict TCGA
  tumors, where adding RNA moves balanced accuracy from 0.60 to 0.65, with wide CIs. At the
  selected band the adaptive policy **chose RNA every time, so it matched RNA-first**.
- **Interview framing:** *"DNA settles most HER2 calls. The next test matters for a small
  group you can identify, and the biggest source of disagreement is tumors whose clinical
  record contradicts itself."* Demo cases (CPTAC, models trained on strict TCGA):
  **X11BR019** (DNA 45% → protein 32%, clinic negative), **X09BR004** (RNA would drop
  96% → 59%; protein holds 96%; clinic positive), **X09BR007** (honest miss).
- **HER2 is closed as the smaller benchmark** once the replay is checked in a browser.
  I-SPY 2 and conformal prediction stay stretch goals until tissue of origin runs from a
  clean checkout.

### Tissue-of-origin audit (2026-12-02, `reports/origin_audit.md`)

- All sources are open and pinned. MET500 RNA comes from the UCSC Xena MET500 hub, MET500 labels and
  mutations from cBioPortal (datahub `86690e1`, one commit back, because the newer MAF is
  missing from LFS), TCGA RNA from Xena TOIL, and TCGA mutations from Xena MC3 public v0.2.8.
- **MET500 and TCGA RNA share unit, rounding and gene IDs** (log2(FPKM+0.001), GENCODE v23).
  Quantification differs, so the per-sample rank plan stays. 19,063 genes are shared.
- **496 of 500 MET500 patients have RNA and DNA from the same biopsy.** One run per patient
  is kept: polyA if available, else capture.
- Public MC3 drops many TCGA exomes (BRCA 281, COADREAD 167, OV 457), which shrinks the
  DNA training sets but doesn't block anything.
- **Proposed classes:** see open questions. Liver biopsies across the 5 proposed classes
  total 74, so the liver flagship figure is supported.

### Tissue-of-origin features (day 6, 2026-12-02, `reports/origin_features.md`)

- TCGA training (in-scope primaries, one per patient): breast 1,084 (RNA 1,078, DNA 785),
  prostate 494, sarcoma 255, lung NSCLC 1,001, esophagogastric 622. MET500: all 500 patients
  kept as metadata (496 with RNA, 500 with DNA).
- **Unmeasured DNA has no row** in `origin_dna.parquet` (missing, never 0).
- Cohort artifacts counted, not yet dropped: 354 genes at the expression floor in > 95% of
  TCGA only, 101 in MET500 only (multi-copy families dropped by featureCounts). The rule is
  decided before the freeze (see decisions log).
- PCA (fit on TCGA, MET500 projected): MET500 sits inside the TCGA cloud (1–2% beyond the
  TCGA 99% distance); largest offset on PC4 (−0.75 to −0.92 TCGA SD).

### Tissue-of-origin TCGA cross-validation (day 7, 2026-12-02, `reports/origin_tcga.md`)

- 3,456 TCGA in-scope primaries (one per patient): RNA 3,399, DNA 3,100, paired 3,043.
  5 patient-level folds; hyperparameters by nested CV (3-fold inner, log loss).
- **RNA-only top-1 99.7% (95% CI 99.5–99.9%, n=3,399)**, DNA-only 62.3% (60.5–64.1%,
  n=3,100; sarcoma only 19.5%), combined (late fusion) 99.5% (99.2–99.7%, paired n=3,043).
  **Combined − RNA-only on the same 3,043 patients: −0.2% (−0.4% to 0.0%)**: DNA adds
  nothing on TCGA, and the simpler model is the primary one.
- Five TCGA primary tissues are easy for RNA; TCGA cannot tell us how the model behaves on
  metastases. The 80%-coverage thresholds are extreme (RNA 0.9998, combined 0.9857) because
  almost every TCGA case is confident and correct; **expect MET500 coverage well below 80%**
  at these thresholds (prediction recorded before the freeze).
- Liver genes (229, TCGA normal liver vs. 10 other TCGA normal tissues): removing them changes
  nothing on TCGA (99.7% → 99.7%), as expected for primaries.

### Tissue-of-origin external test (days 9–10, `reports/origin_external.md`, freeze `f70165f`)

| | TCGA nested CV | MET500 metastases |
|---|---|---|
| RNA-only top-1 | 99.7% (n=3,399) | **84.8%** (80.9–88.8%), n=277; top-2 91.3% |
| Combined (RNA + DNA) top-1 | 99.5% | 82.1% (77.1–86.4%), n=280; paired vs RNA −1.8% (−4.7 to +0.7) |
| DNA-only top-1 | 62.3% | 36.1% (30.7–41.8%), n=280 |
| **Liver biopsies, RNA-only** | – | **71.6%** (60.8–82.4%), n=74; top-2 86.5% |
| Lymph node / soft tissue / bone marrow | – | 93.2% / 89.8% / 84.2% (n=73 / 49 / 38) |

- **Moving from primaries to metastases costs ~15 points** (99.7% → 84.8%). Metastases are
  harder than TCGA cross-validation suggests.
- **Liver is the hardest organ.** Breast in liver 88.9% (n=36), but prostate 53.3% (n=15) and
  esophagogastric 50.0% (n=12; top-2 100%).
- **Removing the 229 liver genes did not help:** +1.4% (0.0 to +4.1). Liver-tissue signal is not
  the main cause of the liver errors.
- **DNA adds nothing** to RNA, on TCGA or on MET500.
- **Deferral:**
  - The pre-registered TCGA threshold (0.99981) answered **0 of 277**, as predicted before
    the freeze: TCGA is nearly separable, so its threshold doesn't transfer.
  - The threshold-free curve is the useful result. Answering the 80% most confident gives
    **91.9%** accuracy (n=222); the 50% most confident gives 98.6% (n=139).
  - The pre-registered label-free MET500 threshold (0.765) answered 80.1% at 91.9%.
  - Caveat: that threshold uses MET500 confidence scores and the recorded in-scope group to
    define the set, never correctness.
- **Out-of-scope detection by confidence alone is weak.** At the label-free threshold the model
  confidently answers 75% of bile-duct (mostly called esophagogastric, biologically close),
  38% of bladder, 62% of melanoma (called sarcoma) and 66% of other cancers. A distance-based
  detector would be the next step.
- **Subtypes TCGA lacks** (n=34) drop to 70.6%. Neuroendocrine prostate is 25% (n=8).
- **Interview framing:** *"Trained only on primaries, the model gets 85% of metastases right and
  92% when it answers its most confident 80%. The liver is where it struggles, and it's not
  because of liver tissue. Confidence alone can't tell an untrained cancer type from a trained
  one."*

### Exploratory: why the detector failed, fixes, conformal sets (`reports/origin_exploratory_{ood_diagnosis,ood_fix,conformal}.md`)

- **Why distance failed (measured):** going from primary to metastasis moves *every*
  metastasis away from TCGA. Median distance: TCGA held-out 6.52, in-scope metastases 9.19
  (+2.67, CI 2.41–2.95), untrained 9.47 (only +0.28 more, CI −0.01 to 0.73). Distance mostly
  measures metastasis-ness (TCGA vs MET500 in-scope AUROC 0.91). Untrained cancers sit
  **between** two trained classes (bile duct ↔ esophagogastric, bladder ↔ lung, melanoma ↔
  sarcoma), not farther out, so a nearest-class distance can't see them. Organ, liver
  admixture and library showed little evidence of explaining it (small, indirect checks; not ruled out).
- **Fixes (plan committed `e4ea3d8` at 10:55:55 EST, before any run):** none beats confidence
  (AUROC 0.72). Max-logit 0.70, energy 0.69, relative Mahalanobis 0.58, kNN 0.60. Calibrating
  on labelled metastases (cross-fitted) gives 0.68 out-of-scope / **0.71** all-untrained vs 0.68,
  but every CI vs confidence includes 0. "Most promising, needs a separate test": max-logit
  (pre-set rule). A post-hoc lead, not tested: the nearest/2nd-nearest distance ratio
  (AUROC 0.75 descriptively).
- **Conformal sets (α = 0.10):** on TCGA held-out, coverage is 89.9% (LAC) / 90.0% (APS) as
  designed. On metastases, **calibrated on TCGA, the guarantee breaks:** LAC coverage 4.3%
  (95.7% empty sets); APS covers 97.8% only by returning 4 of 5 classes. **Calibrated on
  metastases (cross-conformal), coverage returns to 91.0%** (LAC, mean set size 1.32 after the 2026-12-02 cutoff fix, was 1.36; always-top-2 covers 91.3% at size 2; liver
  82.4% still below target). No empty-set "none of these" signal for untrained cases (0 of 219).
- **Interview point:** a model calibrated on primaries is overconfident on metastases. A
  small labelled set of metastases restores honest uncertainty, but nothing here reliably
  flags an untrained cancer type.

### Exploratory: I-SPY 2 independent HER2 check (`reports/her2_ispy2.md`)

- GEO GSE196093 (RPPA, 736 patients) + GSE194040 (Agilent mRNA), joined to clinical HER2 1/0:
  **736 patients, 224 HER2+**. No copy number, so this tests RNA vs protein only.
- AUC alone: RNA **0.933** (0.908–0.955), total protein **0.945** (0.922–0.964); paired
  protein − RNA **+0.012** (−0.003 to +0.028). No clear winner. On TCGA strict, protein lost
  (−0.074); here it doesn't.
- Adding protein to RNA (5-fold CV): AUC +0.012 (+0.003 to +0.021), balanced accuracy +0.005
  (−0.007 to +0.016). In the RNA-uncertain group (n=119, 41 HER2+): +0.020 (−0.042 to +0.085).
- Reading: the TCGA protein deficit looks platform-specific (bulk RPPA there; RPPA on
  microdissected tumor epithelium here). Across three cohorts, a second assay helps little once
  one good assay is in hand.
- Caveats: clinical HER2 is 1/0 only (IHC 3+ or FISH+, per Wolf 2022). TargetPrint (an mRNA
  array assay) was also used in the trial, and whether it ever decided a label is unknown; if
  it did, RNA has a built-in edge. 34 of 224 HER2+ look negative on both assays (27 HR+),
  echoing TCGA's "positive but looks negative" group (ad hoc, not in the report).

### Exploratory: distance-based detector for untrained cancers (negative result, `reports/origin_exploratory_ood.md`)

- Question: does a distance score (Mahalanobis, nearest class centre, in the frozen model's own
  space) flag cancers the model was never trained on better than its confidence? Designed
  **after** the MET500 results, so exploratory; method committed before the first run (`7ff7b83`).
- **No.** Telling the 53 untrained cases (bile duct, bladder, melanoma) from the 277 in-scope
  cases: distance AUROC **0.54** (0.47–0.61), about chance; confidence AUROC **0.72** (0.66–0.79).
  Caught at 20% false alarms: 6% (distance) vs 40% (confidence).
- At a cutoff chosen on TCGA (95% of held-out TCGA passes) distance flags 55% of in-scope
  metastases and 72% of untrained cancers; confidence flags 74% and 100%. Both flag far too many
  in-scope metastases: a cutoff learned on primaries does not transfer to metastases.
- Likely reason (read from the plot, not tested): in-scope metastases already sit about as far
  from the TCGA classes as the untrained cancers do (median distance ~9.2 vs 9.4–9.6).
- Does not change the frozen result: the freeze guard still passes (`f70165f`).

## Decisions log

| Date | Decision | Why |
|---|---|---|
| 2026-12-01 | Build **both** projects with one shared pipeline; HER2 first as a warm-up | User choice; shared calibration and cost-curve code |
| 2026-12-01 | HER2 develops on **TCGA BRCA**, replays on **CPTAC 2020** | CPTAC has only 13 usable positives |
| 2026-12-01 | Use the legacy **`brca_tcga`** study, not the Pan-Cancer Atlas study | Only `brca_tcga` has the HER2 IHC and FISH fields |
| 2026-12-01 | Record **which clinical test decided** each label; report results split by it | FISH is a DNA test, so FISH-decided labels favor DNA |
| 2026-12-01 | Pin cBioPortal datahub to commit `5e7f0d2a…` | Laptop and Brev get identical inputs |
| 2026-12-01 | Run on **NVIDIA Brev**; RAPIDS optional; code identical on CPU | User requirement; GPU not needed for HER2 |
| 2026-12-02 | Brev `te-dev` = CPU n2d-standard-8, 128 GiB disk (64 not offered) | Cheapest stoppable option; disk bills while stopped |
| 2026-12-02 | Code lives on the laptop (source of truth), synced to Brev with rsync | A deleted instance never loses work |
| 2026-12-02 | GitHub repo `DevSoVague/tumor-evidence` (private, then **public** with Apache-2.0 the same day; author email rewritten to the GitHub no-reply address first); commit after each reviewed step | Instance deletion or credit run-out can't lose code |
| 2026-12-02 | On Brev, call `uv run …` directly, not `make` | The Brev VM image has no `make` installed |
| 2026-12-02 | Add **I-SPY 2 (GEO GSE196096 / GSE196093)** as an independent **RNA-vs-protein** check (no copy number) | Pretreatment RNA + protein + clinical HER2 for ~736 patients; not yet downloaded or verified by us |
| 2026-12-02 | Drop **APOLLO-BRCA-1** | Copy number is controlled access |
| 2026-12-02 | CPTAC/TCGA 2016 only if its tumors are excluded from TCGA training | Its tumors are TCGA tumors |
| 2026-12-02 | **No GPU needed for tissue of origin.** Full-size 5-fold CV (3,800 samples × 19,063 genes, rank → 2,000 genes → logistic regression + temperature scaling) takes **49 s** on the CPU instance, peak 4.5 GB | Measured on te-dev with synthetic data of the real shape; the GPU rule was > ~10 min per run |
| 2026-12-02 | Day 7–9 toolkit built ahead (`origin/evaluate.py`) and a freeze guard (`origin/freeze.py`): no MET500 prediction unless `configs/frozen.yaml` is committed **and pushed** | Puts the no-tuning-on-MET500 rule in code |
| 2026-12-02 | Exploratory distance detector tried and **not adopted** (AUROC 0.54 vs confidence 0.72); code kept in `src/tumor_evidence/exploratory/`, outside the frozen paths | Reported as a negative result; the frozen experiment is unchanged |
| 2026-12-02 | **Tissue-of-origin classes approved:** in scope breast (BRCA), prostate (PRAD), sarcoma (SARC), lung NSCLC (LUAD+LUSC), esophagogastric (ESCA+STAD); out of scope cholangio, bladder, melanoma. LIHC is not a class | Each has ≥ 20 MET500 patients with RNA + DNA; 74 in-scope liver biopsies for the flagship figure |
| 2026-12-02 | **Tissue of origin is the main project; HER2 is the smaller, finished benchmark.** Shared question: when can the model make a reliable call, and when should it ask for more evidence or defer? | Bigger data, real external test |
| 2026-12-02 | TCGA HER2 benchmark reported on **original and strict** labels; strict is the default for the demo models | Original labels cap AUC at ~0.80 |
| 2026-12-02 | Headline HER2 subgroup: the **76** TCGA positives without high-level amplification (47 IHC-decided; 49 of the 76 have neutral or lost ERBB2 DNA) | Where revealing the next assay can matter; verified on Brev |
| 2026-12-02 | **Floor-gene rule (decided before any model or MET500 prediction):** drop every RNA gene at the log2(0.001) floor in > 95% of samples in **either** cohort (TCGA in-scope training samples; all MET500 samples with RNA). The exact list goes into `configs/frozen.yaml` | Label-free and pre-specified; removes the 354 TCGA-only and 101 MET500-only floor genes (pipeline artifacts a model could use to tell cohorts apart) plus genes silent in both |
| 2026-12-02 | **TMB is z-scored within each cohort** (mean and SD over all DNA-measured samples of that cohort: TCGA in-scope training samples; all 500 MET500 patients). Uses no labels | Different capture kits and callers make raw TMB cohort-specific |
| 2026-12-02 | One rank transform everywhere: `evaluate.rank_within_sample` (inside `OriginModel`), applied after the floor filter and before fold-wise gene selection | `features.rank_transform` gives the same ranks; using one function avoids drift |
| 2026-12-02 | Freeze covers code, not only `frozen.yaml`: the MET500 command is written and tested (TCGA/synthetic only) before the freeze; the guard also refuses if anything under `src/tumor_evidence/origin`, `configs`, `models`, `pyproject.toml`, `uv.lock` changed after the freeze commit, or a model file's sha256 differs | Main-session rule update; makes the no-tuning-after-freeze claim checkable |
| 2026-12-02 | **Liver genes** = 229 genes with median log2 FPKM ≥ 3 in TCGA LIHC adjacent-normal liver (n=50) and ≥ 3 above the highest median of 10 other TCGA normal tissues (CHOL excluded: its normal is liver). Pinned in `configs/origin_liver_genes.txt` | TCGA only, data-driven, reproducible (`te origin liver-genes`); top genes are textbook hepatocyte genes (APOA2, F9, AHSG, ALB, HP) |
| 2026-12-02 | Final recipe: RNA C=0.01, 5,000 top-variance genes; DNA C=0.01, all 300 features (lowest mean outer log loss). Early fusion **not run** | RNA grid differences are tiny (log loss 0.010–0.014); late fusion was the planned design |
| 2026-12-02 | **Primary model for answer-or-defer = RNA-only** (pre-set rule: combined unless RNA-only has higher paired nested top-1). Combined and DNA-only are still reported with their own frozen thresholds | RNA 99.7% vs combined 99.5% on the same 3,043 patients |
| 2026-12-02 | Deferral thresholds from the final recipe's 5-fold out-of-fold probabilities at 80% coverage: RNA 0.99981, DNA 0.38847, combined 0.98572 | Chosen on TCGA only; frozen on day 8 |
| 2026-12-02 | **Deferral analysis pre-registered in two more forms before the freeze** (frozen.yaml `analyses` A5, A8): PRIMARY = threshold-free MET500 risk–coverage curve, AURC and accuracy at 50/80/100% coverage; the TCGA 80% threshold kept and reported (coverage it actually achieves, accuracy among answered); SECONDARY = a label-free threshold from MET500's own in-scope top-class probabilities (80% answered, no correctness labels); out-of-scope answer rate at both thresholds | TCGA is nearly separable (RNA threshold 0.9998), so its threshold is not expected to transfer; decided before any MET500 prediction |
| 2026-12-02 | Final models fit on all TCGA (`te origin fit-final`, 63 s) and **committed** under `models/origin/` (RNA 400 KB, DNA 19 KB, RNA-without-liver 398 KB) with `MANIFEST.json`; copy in `data/processed/origin_models/` on te-dev | The frozen experiment survives instance deletion; sha256 recorded in `frozen.yaml` |

## Open questions

| Question | Blocks | Default if not answered |
|---|---|---|
| ~~Push the repo to a private GitHub repo?~~ | — | Done 2026-12-02; made **public** later that day (Apache-2.0): github.com/DevSoVague/tumor-evidence |
| ~~Benchmark TCGA on a high-confidence clinical label?~~ | — | Done 2026-12-02: both reported |
| Equivocal HER2 tumors (CPTAC 8, TCGA 21): exclude, or use as a held-out "hard cases" set? | Day 3 | Exclude from scoring; show in the demo |
| HER2-low (IHC 1+/2+, FISH−) as a third class? | Nothing; stretch goal | No |
| ~~Approve tissue-of-origin classes~~ | — | Approved 2026-12-02 (all 5) |
| ~~Are MET500 expression and labels downloadable as open processed files?~~ | — | Yes, verified 2026-12-02 |
| ~~Need a GPU instance in week 2?~~ | — | No: 49 s per full CV run on CPU (2026-12-02) |

## Rules we agreed on

- Never tune anything on MET500 or on the CPTAC replay. Freeze first.
- Every number gets an *n* next to it and a bootstrap CI.
- Standardize within a cohort; never pool raw values across cohorts or platforms.
- `brev stop te-dev` at the end of every session.
