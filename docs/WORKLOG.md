# Work log

Last updated: **2026-12-02**

> A running record of what was done, what we learned, and where things are.
> **[docs/README.md](README.md) remains the ground truth for the plan** (schedule, decisions,
> open questions). If this log and the plan disagree, the plan wins; fix this log.

## Status

**HER2 (the smaller benchmark) is done.** Days 1–4 ran on the Brev CPU instance `te-dev`:
pinned data, a HER2 table and audit, a reveal benchmark on two TCGA label sets plus an
external CPTAC replay, and a Streamlit replay page with a results chart and calibration
plot. The only HER2 item left is a browser check of the page.

**Tissue of origin (the main project) is on day 6.**
- Day 5 is done: open data sources are pinned, the audit has been reproduced, and the user
  approved 5 in-scope classes and 3 out-of-scope ones.
- The day 7–9 evaluation toolkit and the freeze guard are built ahead of time.
- **No GPU is needed:** a full-size 5-fold CV takes 49 s on CPU.
- An agent is building the day-6 feature table. Its work is uncommitted until reviewed.

Code is in the private GitHub repo `DevSoVague/tumor-evidence`. A clean checkout reproduces
all HER2 results byte for byte.

## Timeline

| Date | What | Why / outcome |
|---|---|---|
| 2026-12-01 | Chose the project: two parts in one codebase. (A) HER2 "which test would you run next?" as a warm-up, (B) metastasis tissue of origin with deferral. 2–3 weeks to an interview demo | Both ask the same question: is the evidence enough to decide, and if not, what next? |
| 2026-12-01 | Checked dataset suggestions (from ChatGPT) against the real files | **CPTAC 2020**: only 13 usable HER2+, so it is the replay cohort, not the development cohort. **TCGA legacy `brca_tcga`** chosen because only it has the IHC and FISH fields. **APOLLO** dropped (copy number is controlled access). **I-SPY 2 (GSE196096)** noted as a future RNA-vs-protein check; not downloaded |
| 2026-12-01 | Built the base: `te` CLI, pinned datahub downloads with sha256 manifest, HER2 table, audit, Streamlit skeleton, Brev setup script. Verified locally | `uv.lock` includes Linux-only `cudf-cu12` 26.10.2 / `cuml-cu12` 26.10.0. pandas locked at 3.0.6 because cudf needs `>=3.0,<3.1` |
| 2026-12-01 | First audit (see below) | Develop on TCGA, replay on CPTAC. Found the 76 TCGA HER2+ tumors without DNA amplification |
| 2026-12-02 | Created Brev instance `te-dev` (GCP n2d-standard-8, 8 vCPU, 32 GiB, 128 GiB disk, CPU) | Cheapest stoppable option. 64 GiB disk was not offered. ~$0.30/hr running, ~$0.03/hr stopped, $100 credit |
| 2026-12-02 | Ran `scripts/brev_setup.sh` over ssh. Data downloaded in ~50 s; audit **identical to the laptop**; tests passed | The pinned commit works: same inputs on both machines |
| 2026-12-02 | Switched hints from `make …` to `uv run …` | The Brev VM image has no `make` |
| 2026-12-02 | Code workflow fixed: laptop is the source of truth, rsynced to `~/workspace/tumor-evidence` on `te-dev` | A deleted instance never loses work |
| 2026-12-02 | Day 2–3: `te her2 benchmark`: 4 logistic models (D, D+R, D+P, D+R+P), fixed and adaptive reveal policies, bootstrap CIs, CPTAC replay | Original TCGA labels capped AUC at ~0.80, and revealing RNA/protein added nothing |
| 2026-12-02 | Diagnosed the cap as label noise and added `tcga_strict_label` (clinical fields only) | Strict labels lift TCGA AUC to 0.92 / 0.93 / 0.86 (DNA/RNA/protein). Both label sets are now reported; strict is the default for the demo |
| 2026-12-02 | Day 4: built `app/pages/1_HER2_replay.py`; picked featured cases X11BR019, X09BR004, X09BR007 | Smoke-tested with Streamlit AppTest on Brev. **Not yet opened in a browser** |
| 2026-12-02 | Wrote this log; fixed 11 doc/code mismatches it found (test counts, calibration wording, adaptive-policy wording, README/Makefile/setup missing the benchmark, GPU vs CPU) | Docs match the code again |
| 2026-12-02 | Created private GitHub repo `DevSoVague/tumor-evidence`; rewrote history to remove Claude co-author lines (user preference) | Instance deletion or credit run-out can't lose code |
| 2026-12-02 | Verified ChatGPT's review: strict label **never relabels** (458 shared tumors, 0 flips); adaptive policy chose RNA every time | Headline corrected: the AUC rise comes from *which* tumors are scored |
| 2026-12-02 | HER2 fixes: replay keeps click order, Start over resets reveals and answer (and a crash when protein came first); IHC / FISH / IHC+FISH subsets; reliability plot | FISH-decided labels turned out the **hardest** for DNA (BA 0.71) |
| 2026-12-02 | Decision: **tissue of origin is the main project**, HER2 the smaller finished benchmark; days 5–10 refined (unique patients, paired RNA+DNA, freeze with commit hash, liver flagship figure) | From the ChatGPT review |
| 2026-12-02 | Day 5 (agent): open sources found and pinned; `te fetch origin`, `te origin audit`; audit re-run by me, identical | 496 of 500 MET500 patients have RNA + DNA from the same biopsy; 19,063 shared genes |
| 2026-12-02 | **Classes approved by the user**: in scope breast, prostate, sarcoma, lung NSCLC, esophagogastric; out of scope cholangio, bladder, melanoma | 277 in-scope MET500 patients; 74 in-scope liver biopsies |
| 2026-12-02 | Clean-checkout test: `git archive HEAD` → fresh folder on `te-dev` → setup → all HER2 reports | **Byte-identical** in 71 s; inputs' sha256 identical |
| 2026-12-02 | Built ahead: `origin/evaluate.py` (day 7–9 toolkit) and `origin/freeze.py` (no MET500 prediction unless `frozen.yaml` is committed and pushed) | Full-size CPU timing: 5-fold CV **49 s**, 4.5 GB → **no GPU needed** |
| 2026-12-02 | Day 6 started (agent): feature table, exclusion summary, leakage check, PCA | In progress, uncommitted |

## What we learned

### Data (from [reports/her2_audit.md](../reports/her2_audit.md))

| | CPTAC 2020 (replay) | TCGA BRCA (develop) |
|---|---|---|
| Tumors / with all 3 assays | 122 / 122 | 1,098 / 868 |
| Usable (3 assays + definite label) | 95 | 762 |
| …HER2-positive | **13** | **164** |
| Equivocal (excluded from scoring) | 8 | 21 |
| DNA amplified, clinically negative | 4 | 10 |
| HER2-positive without DNA amplification | 0 | **76** |
| Labels decided by FISH (a DNA test) | n/a (one "updated clinical" call) | 190 (30 positive) |

### Benchmark (from [reports/her2_benchmark.md](../reports/her2_benchmark.md))

TCGA 5-fold stratified CV, seed 0; CPTAC = models refit on all TCGA, applied unchanged.

| Labels | Data | n (HER2+) | AUC DNA / RNA / protein | Balanced acc: DNA only → everything |
|---|---|---|---|---|
| original | TCGA CV | 762 (164) | 0.80 / 0.81 / 0.76 | 0.753 → 0.747 |
| strict | TCGA CV | 459 (88) | 0.92 / 0.93 / 0.86 | 0.854 → 0.860 |
| either | CPTAC replay | 95 (13) | 0.99 / 0.96 / 0.95 | 0.962 → 0.962 |

| Finding | Number | What it means |
|---|---|---|
| Models are calibrated | Out-of-fold ECE 0.03–0.04 (original), 0.01–0.02 (strict); Brier 0.09–0.10 / 0.05 | Probabilities are usable as stated; reliability plot still to draw |
| Original TCGA labels are noisy | The 76 "positive without amplification" tumors look negative on all three assays (median RNA z 0.18, protein z −0.06); only 11 of 76 rise above the 95th percentile of negatives on RNA or protein | The ceiling is the reference label, not the code |
| The clinical record contradicts itself | 9 positives have IHC score 1+; 29 are "FISH positive" with no research amplification | Motivated the strict label |
| Extra assays help only a small group | Strict DNA-uncertain subset (0.2 < P < 0.8): n = 26 (11 HER2+); BA 0.603 → 0.648 with RNA, wide CIs (0.479–0.818) | DNA already settles most tumors |
| Some strict positives still lack DNA signal | 24 of 88 strict positives have no research amplification; 15 of those are FISH-amplified (likely a different block or region tested); only 9 show RNA or protein signal | Residual label/sampling mismatch, not fixable by more assays |
| Adaptive policy on CPTAC | Band 0.05, chosen on TCGA only; reveals ~0–0.01 assays per tumor; no CPTAC tumor flips to the correct call at threshold 0.5 | CPTAC is easy for DNA (AUC 0.99); nothing was tuned on it |

**Interview framing** (from the plan): *"The next test matters for a small, identifiable
group. Most of the remaining error is in the reference label, and here is how large that
ceiling is."*

### Corrections and additions after the first benchmark

| Finding | Number | What it means |
|---|---|---|
| The strict label only drops tumors | 458 tumors shared with the original set, **0 label flips**; 304 dropped | DNA AUC is 0.92 on the kept tumors even under original labels, **0.68 on the dropped 304**. The gain is about which tumors are scored; the filter may favor easier cases |
| FISH-decided labels are hardest for DNA | DNA-only BA: IHC 0.75 (n=451), IHC+FISH 0.79 (n=121), **FISH only 0.71 (n=190)** | FISH is mostly ordered when IHC is equivocal (borderline tumors). The feared circularity didn't show up |
| Adaptive = RNA-first here | At the TCGA-chosen band the policy chose RNA every time | "Choosing" added nothing over a fixed RNA-first order on this data |

### Tissue of origin (from [reports/origin_audit.md](../reports/origin_audit.md))

| Item | Value |
|---|---|
| MET500 | 500 patients, 496 with RNA, all 500 with WXS mutations; 372 have both polyA and capture runs; one run kept per patient (polyA first) |
| Shared genes | 19,063 (same unit log2(FPKM+0.001), GENCODE v23; quantification differs, so per-sample ranks) |
| In-scope MET500 patients with RNA | breast 91, prostate 91, sarcoma 49 (25 TCGA-like), lung NSCLC 26, esophagogastric 20 → 277 |
| Out of scope | cholangio 24, bladder 16, melanoma 13 → 53 |
| Liver biopsies (in scope) | 74 (breast 36, prostate 15, esophagogastric 12, sarcoma 8, lung 3) |
| TCGA DNA gaps | Public MC3 lacks BRCA 281, COADREAD 167, OV 457 exomes |
| Compute | 5-fold CV at full size: 49 s on CPU, 4.5 GB peak |

### Demo cases (CPTAC, models trained on strict TCGA)

| Case | Story | Clinic |
|---|---|---|
| **X11BR019** | DNA amplified (z 4.55) but protein lowest (z −1.22). P(HER2+) 45% on DNA → 32% with protein. Protein settles it | negative |
| **X09BR004** | Strongly amplified. Revealing RNA would drop P from 96% to 59%; protein holds 96%. The assay choice matters | positive |
| **X09BR007** | Every assay looks low (z_rna 0.24, z_protein −0.62): an honest miss | positive |

X03BR013 was an earlier candidate from the audit (amplified, protein low, clinic negative);
it is not one of the featured cases in the app.

## What exists now

### Commands

| Command | What it's for |
|---|---|
| `uv run te doctor` | GPU, driver, RAPIDS, acceleration status, data dir, downloaded studies |
| `uv run te fetch [source or project…]` | Pinned downloads with `MANIFEST.json` (URL, size, sha256). Default = HER2 (~450 MB); `te fetch origin` = tissue of origin (~1.3 GB, on Brev) |
| `uv run te her2 build` / `audit` / `all` | Build the one-row-per-tumor HER2 table, then write the audit |
| `uv run te her2 benchmark` | Models, reveal policies, frontier, calibration, CPTAC replay (run by `make her2` and `brev_setup.sh`) |
| `uv run te origin audit` | Tissue-of-origin counts by group × biopsy site × library × modality, TCGA coverage, gene overlap |
| `uv run streamlit run app/Home.py` | The app on port 8501 |
| `uv run pytest -q` | Tests: **74 pass** on the committed code (2026-12-02) |
| `make setup / data / her2 / app / test / lint` | Laptop shortcuts; no `make` on Brev |
| `TE_ACCEL=auto\|on\|off` or `te --accel …` | RAPIDS `cudf.pandas` + `cuml.accel` when a GPU is present |

### Artifacts

| Path | What it's for |
|---|---|
| `configs/datasets.yaml` | Pinned datahub commit `5e7f0d2a…` and the file list per study |
| `data/raw/<study>/` + `MANIFEST.json` | Downloaded inputs (not in git; on `te-dev`, re-fetch on a new box) |
| `data/processed/her2_tumors.parquet` (+ `.meta.json`) | One row per tumor: ERBB2 DNA, RNA, protein, clinical label, `her2_decided_by` |
| `data/processed/her2_oof.parquet` | Per-tumor probabilities (TCGA out-of-fold + CPTAC replay, both label sets); feeds the replay page |
| `reports/her2_audit.md` | Usable counts, DNA vs. clinical, label source, disagreement cases |
| `reports/her2_benchmark.md` | Model quality, policy tables by subset, CPTAC replay, both label sets |
| `reports/her2_calibration.csv` | Reliability-plot data per model and label set |
| `reports/origin_audit.md`, `origin_met500_counts.csv` | Day-5 tissue-of-origin audit and full count table |
| `reports/her2_frontier.csv` | Balanced accuracy vs. assays revealed, every strategy × band × subset × label set; feeds the results chart |

### Code

| Path | Role |
|---|---|
| `src/tumor_evidence/cli.py` | `te` entry point; enables acceleration before pandas loads |
| `src/tumor_evidence/accel.py` | GPU detection, optional RAPIDS zero-code-change modes |
| `src/tumor_evidence/fetch.py`, `cbioportal.py` | Pinned downloads; readers for clinical tables and matrix rows |
| `src/tumor_evidence/her2/labels.py` | `tcga_label`, `tcga_strict_label`, `cptac_label` |
| `src/tumor_evidence/her2/build.py`, `audit.py`, `benchmark.py` | Table, audit, benchmark |
| `src/tumor_evidence/origin/` | `sources.py`, `classes.py`, `audit.py` (day 5); `evaluate.py` (day 7–9 toolkit); `freeze.py` (freeze guard) |
| `scripts/brev_setup.sh` | One-shot Brev setup: uv, env (GPU extra if a GPU exists), fetch, `her2 all`, doctor |
| `tests/` | HER2: `test_labels.py`, `test_build.py`, `test_cbioportal.py`, `test_benchmark.py`; origin: `test_origin.py`, `test_origin_evaluate.py`, `test_origin_freeze.py` |

### App pages

| Page | What it shows |
|---|---|
| `app/Home.py` | Cohort counts, per-cohort assay units, disagreement tables, all tumors |
| `app/pages/1_HER2_replay.py` | **Replay tab:** pick a tumor (featured first, then most DNA-uncertain), reveal RNA/protein, watch P(HER2+) update, see the adaptive policy's advice, show the clinical answer. **Results tab:** cost–agreement frontier with bootstrap CIs per subset (incl. IHC / FISH / IHC+FISH), plus a reliability plot. Reveals keep click order; Start over resets everything. Sidebar: strict/original labels, CPTAC/TCGA tumors |

## Infrastructure and cost habits

| Task | Command (from the laptop unless noted) |
|---|---|
| Sync code to Brev | `rsync -a --exclude .venv --exclude data ./tumor-evidence/ te-dev:/home/ubuntu/workspace/tumor-evidence/` |
| First-time setup | `brev exec te-dev "cd ~/workspace/tumor-evidence && bash scripts/brev_setup.sh"` |
| SSH config refresh | `brev refresh`, then `ssh te-dev` or `brev shell te-dev` |
| Run the app (on `te-dev`) | `uv run streamlit run app/Home.py` |
| View the app | `brev port-forward te-dev -p 8501:8501`, then http://localhost:8501 |
| Start again | `brev start te-dev` |
| Push code | `git push` (private repo `DevSoVague/tumor-evidence`; no Claude attribution in commits) |
| **End of every session** | **`brev stop te-dev`** |

- Budget: $100 credit. ~$0.30/hr running, ~$0.03/hr stopped (disk still bills).
- Only `/home/ubuntu/workspace` survives a stop. Deleting the instance loses everything; the
  laptop copy is the source of truth.
- `data/` is not in git or rsync. `te fetch` rebuilds byte-identical inputs in under a minute.
- **No GPU needed for either project**: full-size tissue-of-origin CV takes 49 s on CPU.

## Known gaps / not yet done

| Gap | Detail |
|---|---|
| Browser check | Replay page passes AppTest (both reveal orders, Start over) on Brev but hasn't been viewed through `brev port-forward` (FSD A5) |
| No flip at 0.5 on CPTAC | No CPTAC tumor flips to the correct call; the demo uses X11BR019's probability drop and X09BR004's assay choice |
| Equivocal tumors | CPTAC 8, TCGA 21 excluded from scoring; not yet shown as hard cases |
| I-SPY 2, conformal prediction | Stretch only, after tissue of origin runs end to end |
| Day 6 | Feature table in progress (agent); needs review, then commit |
| Days 7–10 | Not started. Toolkit and freeze guard are ready; `frozen.yaml` not yet written |
| pandas pin | 3.0.x lives only in `uv.lock`; fine while installs use `--locked` |

## 2026-12-02 · Day 6 (tissue of origin): feature tables reviewed and committed

- **Commit:** `92882bc` (features.py, tests, driver list, classes/sources/cli, pyproject/uv.lock,
  reports/origin_features.md, reports/origin_pca.png).
- **Commands:** on te-dev, `uv run te origin features` had already been run by the day-6 agent
  (104 s, peak 3.0 GB); not re-run. Review: `uv run pytest -q` (85 pass, laptop and te-dev),
  `uv run ruff check src tests app` (clean, both), and a pandas spot-check of
  `data/processed/origin_{samples,rna,dna}.parquet` on te-dev.
- **Counts (match the report):** 3,956 samples. TCGA in-scope primaries: breast 1,084 (RNA
  1,078 / DNA 785), prostate 494 (491 / 491), sarcoma 255 (252 / 234), lung NSCLC 1,001
  (989 / 972), esophagogastric 622 (589 / 618). MET500: 500 patients, 496 with RNA, 500 with
  DNA. RNA table 3,895 rows (= has_rna), DNA table 3,600 rows (= dna_measured, every row a
  measured sample).
- **Decisions (logged in the plan before any model was trained or any MET500 prediction made):**
  floor-gene rule (drop genes at the floor in > 95% of either cohort; label-free), TMB z-scored
  within cohort, one rank function (`evaluate.rank_within_sample`), freeze guard to cover code.
- **Gaps:** none for day 6. Days 7–10 and the case-review page follow.

### Day 6 timing (added later)

Review, tests and spot-check ran about 02:28–02:40 EST; commits `92882bc` and `7fe85c4` at
02:40 EST (pushed). The feature build itself ran earlier on te-dev (07:37 UTC file times).

## 2026-12-02 · Day 7 (tissue of origin): TCGA-only cross-validation

Started: 2026-12-02 02:41 EST · Finished: 2026-12-02 02:57 EST (te-dev UTC: 07:44–07:55)

- **Commit:** `ec21c82` (02:56 EST, pushed): `origin/modeling.py` (shared recipe, label-free
  floor rule, within-cohort TMB z-score, late fusion, model bundles), `origin/liver.py`,
  `origin/train.py`, `origin/plots.py`, summary helpers in `evaluate.py`, CLI actions, tests,
  `configs/origin_liver_genes.txt`, `reports/origin_tcga*`, plan + TSD.
- **Commands and times (te-dev):**
  - 07:44:30–07:45:12 UTC (02:44 EST, 42 s): `te origin liver-genes` → 565 TCGA normal
    samples streamed, 229 liver genes (LIHC normal n=50 vs BLCA 19, BRCA 113, COADREAD 47,
    ESCA 12, HNSC 44, KIRC 70, LUAD 57, LUSC 49, PRAD 52, STAD 36).
  - 07:46:15 UTC: first `te origin train` failed in 1 s (pandas: `sample_id` both index and
    column); fixed in `modeling.load_tables`.
  - 07:47:31–07:48:45 UTC (74 s): `te origin train` completed; 07:50:32–07:51:46,
    07:52:18–07:53:30 and 07:54:01–07:55:15 UTC (72–74 s each, peak RSS 4.7 GB): re-runs
    for report formatting only (1-decimal CIs, figure labels, reliability CSV). Same numbers
    every run (deterministic).
  - `uv run pytest -q`: 92 pass (laptop and te-dev); `ruff check src tests app` clean.
- **Counts:** 3,456 TCGA in-scope primaries (one per patient): RNA 3,399, DNA 3,100, paired
  3,043. Breast 1,084, prostate 494, sarcoma 255, lung NSCLC 1,001, esophagogastric 622.
  RNA input 18,489 genes after the floor rule (574 dropped).
- **Results (nested out-of-fold, 95% bootstrap CI):** RNA-only top-1 99.7% (99.5–99.9%,
  n=3,399), top-2 100.0%, ECE 0.001; DNA-only 62.3% (60.5–64.1%, n=3,100), top-2 82.5%,
  ECE 0.038, sarcoma 19.5% (n=231); combined 99.5% (99.2–99.7%, paired n=3,043), ECE 0.014.
  Paired combined − RNA-only −0.2% (−0.4% to 0.0%); DNA − RNA −37.4% (−39.1% to −35.7%).
  Liver-gene removal on TCGA: 99.7% → 99.7% (difference 0.0%).
- **Frozen-to-be thresholds (final recipe OOF, 80% coverage):** RNA 0.99981, DNA 0.38847,
  combined 0.98572. Error among answered on TCGA: RNA 0.0% (2,720 answered), DNA 30.6%
  (2,480), combined 0.0% (2,435).
- **Decisions:** final recipe RNA C=0.01 / 5,000 genes, DNA C=0.01 (lowest mean outer log
  loss); primary model RNA-only (pre-set rule); early fusion not run; liver-gene rule as in
  the plan. Prediction logged before the freeze: MET500 coverage at these thresholds will be
  well below 80%, because TCGA is nearly separable.
- **Gaps:** TCGA is too easy to calibrate deferral for metastases (thresholds near 1). The
  `fit-final` and `external` CLI actions are declared but their modules arrive on day 8.

## 2026-12-02 · Day 8 (tissue of origin): freeze

Started: 2026-12-02 02:57 EST · Finished: 2026-12-02 03:06 EST (te-dev UTC: 08:01–08:05)

- **Commits:** `01893c4` (03:03 EST, pushed): code + models (`origin/final.py`,
  `origin/external.py`, freeze guard extension, tests, `models/origin/*`). **Freeze commit
  `f70165f64374f695c89ab41091d148668c8737ae`** (03:03 EST, pushed): `configs/frozen.yaml` only,
  `code_commit: 01893c48b67dc4b164c4737494721e43461bbc84`.
- **Order (MET500 rule):** external-test code written and tested on synthetic data only
  (`tests/test_origin_external.py`) before the freeze. No MET500 prediction, metric or
  label-vs-feature statistic exists before `f70165f`.
- **Commands and times:**
  - 08:01:44–08:02:46 UTC (62 s, peak 4.2 GB): `te origin fit-final` on te-dev. Fits RNA
    (n=3,399 TCGA, 18,489 inputs → 5,000 genes, C=0.01, T=0.911), DNA (n=3,100, 300
    features, C=0.01, T=1.013), RNA-without-liver (n=3,399, 18,260 inputs, T=0.905); each
    saved model reloaded and checked to reproduce its predictions. Copied to the laptop with
    scp; sha256 identical (rna `ac0cc8b9…`, dna `eb006317…`, rna_no_liver `f52a74f3…`).
    Copy also in `data/processed/origin_models/` on te-dev.
  - 03:03 EST: `uv run te origin write-frozen` on the laptop (code_commit = HEAD `01893c4`),
    committed alone, pushed.
  - `require_frozen()` → `f70165f…` on the laptop, and on te-dev after syncing `.git` there.
  - `uv run pytest -q`: 99 pass (laptop and te-dev); `ruff check src tests app` clean.
- **Frozen contents:** 5 in-scope classes, 3 out-of-scope; RNA floor rule + gene list sha256;
  DNA 299 drivers (list sha256) + within-cohort TMB z; model hyperparameters, temperatures and
  file hashes; deferral thresholds RNA 0.99981, DNA 0.38847, combined 0.98572 (80% TCGA
  coverage), primary model RNA-only; analyses A1–A10 in order; liver genes (229, sha256).
- **Freeze guard (extended, 8 tests):** refuses unless frozen.yaml is committed and pushed, no
  file under `src/tumor_evidence/origin`, `configs`, `models`, `pyproject.toml`, `uv.lock` is
  modified/untracked or changed between the freeze commit and HEAD, `code_commit` is an
  ancestor that differs only by `frozen.yaml`, and every `files_sha256` entry matches.
- **Decision (before the freeze, at the main session's request):** deferral analysis A5/A8
  pre-registered with a threshold-free primary (risk–coverage, AURC, accuracy at 50/80/100%
  coverage), the TCGA threshold as registered, and a secondary label-free MET500 threshold
  (80% of in-scope answered, from confidences only). Reason: TCGA is nearly separable, so the
  TCGA threshold (0.9998) is not expected to transfer.
- **Gaps:** none blocking. The app and docs may change after the freeze; prediction code may not.

## 2026-12-02 · Day 9 (tissue of origin): frozen MET500 external test run

Started: 2026-12-02 03:04 EST · Finished: 2026-12-02 03:07 EST (te-dev UTC: 08:04–08:05)

- **Correction to the day-8 entry:** day 8 finished at 03:04 EST (docs commit `54d1c12`), not 03:06.
- **Commit:** `d219874` (03:05 EST, pushed): `reports/origin_external.md` + 11 figures. The
  report header prints freeze commit `f70165f64374f695c89ab41091d148668c8737ae` and
  code_commit `01893c48b67dc4b164c4737494721e43461bbc84`.
- **Commands and times:** laptop → te-dev rsync of code and `.git` (so the guard can check
  git); 08:04:20–08:04:33 UTC (13 s, peak 1.7 GB): `uv run te origin external` on te-dev,
  guard passed, exit 0. Reports copied back with scp. No code, config, model or threshold was
  changed before or after this run (the guard would refuse a second run otherwise).
- **Counts:** 500 MET500 patients: 280 in scope (RNA 277, DNA 280, paired 277), 53 out of
  scope (cholangio 24, bladder 16, melanoma 13), 167 other.
- **Headline (A1, in scope, 95% bootstrap CI):** RNA-only top-1 **84.8% (80.9–88.8%), n=277**,
  top-2 91.3%; DNA-only 36.1% (30.7–41.8%), n=280; combined 82.1% (77.1–86.4%), n=280.
  TCGA CV was 99.7% / 62.3% / 99.5%. Combined − RNA-only (A10, paired n=277): −1.8%
  (−4.7% to +0.7%). TCGA-like subtypes (A3): RNA 86.8% (n=243); subtypes TCGA lacks 70.6%
  (n=34); neuroendocrine prostate 2 of 8.
- **Per class (A2, RNA-only):** breast 92.3% (n=91), prostate 79.1% (n=91), sarcoma 89.8%
  (n=49), lung 80.8% (n=26), esophagogastric 70.0% (n=20). Library (A4): polyA 84.2% (n=209),
  capture 86.8% (n=68).
- **Deferral (A5):** threshold-free RNA-only AURC 0.038 (0.021–0.058); accuracy at 50 / 80 /
  100% coverage 98.6% / 91.9% / 84.8%. Pre-registered TCGA threshold (0.99981) answered
  **0 of 277** in-scope patients (as predicted before the freeze); combined (0.98572) answered
  3.6% (10 of 280, all correct). Label-free MET500 threshold (RNA 0.765) answered 80.1% with
  91.9% (88.3–95.5%) accuracy among answered.
- **Gaps:** interpretation, plan/FSD updates and the flagship reading are day 10.

## 2026-12-02 · Overnight stop (added the next morning)

- **~03:06 EST:** the user asked to stop. The main session stopped the orchestrator agent,
  cancelled the 04:09 wake-up and stopped `caffeinate`. `brev stop te-dev` was issued in an
  interrupted call; at 09:45 EST `brev ls` showed `te-dev` **STOPPED**, so it ran.
- The orchestrator had finished days 8 and 9 before it was stopped. Commits:
  `01893c4` 03:03:35 (final models + external-test code), `f70165f` 03:03:40 (freeze),
  `54d1c12` 03:04 (day-8 docs), `d219874` 03:05:08 (MET500 report), `3f112f3` 03:05 (day-9
  worklog). Nothing was left uncommitted.
- **Not done overnight:** day-10 interpretation, docs, the case-review page and the
  clean-checkout check. Done in the morning (next entry).
- **Review of the unreviewed agent work (09:45–09:47 EST):** commit order confirmed: code
  committed → freeze → MET500 results. `frozen.yaml` points at `01893c4`. The pre-registered A5
  deferral analyses (threshold-free curve, label-free MET500 threshold) are in the freeze. Model
  files are committed under `models/origin/` with sha256 values in `frozen.yaml`.

## 2026-12-02 · Day 10 (tissue of origin): interpretation, case-review page, reproducibility

Started: 2026-12-02 09:45 EST · Finished: 2026-12-02 09:56 EST (te-dev UTC: 14:46–14:53)

- **09:46 EST:** `brev start te-dev` (stopped overnight); ready about 1 min later.
- **09:47:** frozen-run outputs copied into git: `reports/origin_met500_predictions.parquet`
  (500 × 62) and `reports/origin_met500_contributions.parquet`. The page then works without
  `te-dev`, and the frozen predictions survive deleting the instance.
- **09:48:** `app/pages/2_Origin_case_review.py` built. Featured cases (frozen run, liver
  biopsies): MO_1355 (breast, called breast, RNA 99.9%), MO_1416 (esophagogastric, called
  correctly, 99.6%), and MO_1536 (breast, confidently called sarcoma at 97%: an honest miss).
  AppTest script checks all passed: both decision rules, reveal, the miss, the out-of-scope
  filter.
- **09:49:** commit `c04bac2` (page + frozen outputs), pushed. `uv run pytest -q`: 99 pass.
- **09:49–09:50:** clean export (`git archive HEAD`) on `te-dev`: `uv sync --locked` + 99
  tests pass. The freeze guard correctly **refused** on that export: no git history, so it
  can't prove the freeze is pushed.
- **09:51–09:52:** fresh `git clone` of a bundle on `te-dev`. `te origin external` passed the
  guard and re-ran in **17 s**. Its predictions were **identical** to the committed frozen run.
  The only report difference is the "generated at" line.
- **Interpretation:** written to the plan ("Tissue-of-origin external test"), with FSD B4 and
  B6 ✅ and B5 partial. Headline: RNA-only 84.8% (80.9–88.8%, n=277) on MET500 vs 99.7% TCGA
  CV. Liver 71.6% (60.8–82.4%, n=74). The liver-gene ablation did not help (+1.4%). DNA adds
  nothing. Answering the 80% most confident gives 91.9%. Out-of-scope rejection by confidence
  alone is weak.
- **Correction to an earlier claim:** the day-9 entry describes the label-free threshold as
  "no labels". It uses no *correctness* labels, but it does use the recorded in-scope group to
  define the set it is computed on. Noted in the plan.
- **Gaps:** browser checks of both app pages (HER2 replay and case review) through
  `brev port-forward`. No distance-based out-of-scope detector. I-SPY 2 and conformal
  prediction not started (stretch).

**Correction (appended 09:52 EST):** the day-10 entry's times run a few minutes late. The
fresh-clone check finished before 09:51 EST, and the day-10 docs commit `0f73819` is
09:51 EST. "Finished: 09:56" should read about 09:51.

## 2026-12-02 · Browser check of the case-review page, label fix, interview script

Started: 2026-12-02 10:15 EST · Finished: about 10:30 EST

- **~10:12 EST:** `te-dev` restarted for the browser check; code synced with rsync (the new
  page existed only on the laptop and GitHub until then). The user started Streamlit and the
  port-forward in two terminals.
- **~10:15:** the user viewed `Origin case review` on MO_1536 (the confident miss) and said it
  looked good. From the screenshot: each bar chart showed only 3 of 5 class labels (Altair
  hides overlapping labels), so "Lung (NSCLC)" and "Esophagus / stomach" were missing on the
  RNA chart. Fixed with `labelOverlap=False` and a taller chart (`app/` only, so the freeze
  guard is unaffected). AppTest: no exceptions. **Not re-viewed in a browser yet.**
- **~10:22:** Streamlit and the tunnel had dropped (the user's terminal had ended, health check
  failed). Restarted Streamlit in the background with `nohup` on `te-dev` and reopened the
  tunnel; health check from the laptop returned 200.
- **User decision:** keep `te-dev` running for now.
- **Written:** `docs/INTERVIEW.md` (30 s / 90 s / 5 min scripts and likely questions), using
  only numbers from the reports. Plan and FSD updated: case-review page viewed in a browser;
  the HER2 replay page is **still unchecked** in a browser.
- **Gaps:** HER2 replay browser check; re-check of the case-review labels; distance-based
  out-of-scope detector, I-SPY 2 and conformal prediction not started. Any new exploratory
  code must live **outside `src/tumor_evidence/origin/`**, because changes there after the
  freeze make `te origin external` refuse to run.

**Correction (appended 10:24 EST):** the entry above says "Finished: about 10:30". Its commit
`7d483ae` is 10:23 EST, so it finished at 10:23. The in-entry times marked "~" are estimates.

## 2026-12-02 · HER2 replay page: browser check and "how to read this" explainer

Started: 2026-12-02 10:25 EST · Finished: 10:30 EST

- **~10:25 EST:** the user viewed the HER2 replay page in a browser (screenshot of X09BR007
  with both assays revealed and the clinical answer shown) and said it works. This closes the
  HER2 browser check that had been open since day 4.
- **Observed in the screenshot:** the bottom bar label read "DNA + RNA + prot…" (truncated).
  Fixed with `labelLimit` / `labelOverlap=False` on that axis.
- **User request:** add an explanation of how to read the page. Added to
  `app/pages/1_HER2_replay.py`: a "How to read this page" expander (the idea, the z-scores,
  the bars, the 0.5 line, the blue adaptive-policy box, the clinic answer, a worked example,
  the sidebar options), captions under the z-scores and under the bars, and a "How to read this
  chart" paragraph on the results tab.
- **Check against the data:** a first draft said HER2-positive tumors "usually sit far above 0
  on all three" assays. In TCGA, 76 clinically positive tumors have no high-level amplification
  and look ordinary, so the sentence was rewritten to say true amplification does, and that
  some clinically positive tumors do not.
- **Test:** AppTest on `te-dev` (data lives there, not on the laptop): no exceptions, protein
  then RNA reveal gives +4.55 / +0.81 / −1.22 for X11BR019, explainer and chart guide present.
  `app/` only, so the freeze guard is unaffected.
- **Gaps:** the new explainer text itself has not been re-read in a browser. The case-review
  page labels were fixed earlier and also not re-viewed.

## 2026-12-02 · Exploratory: untrained-cancer detector (method fixed before running)

Started: 2026-12-02 10:36 EST · Method committed: 10:37 EST (before any result)

- **Origin case-review page:** added a "How to read this page" box (the idea, top row, bars,
  dashed cutoff and the two answer-or-defer rules, gene table, reveal, worked example MO_1536,
  sidebar) and a reading guide on the results tab. The gene-table description was checked
  against `ModalityModel.contributions`: *value* is the gene's log2 FPKM, *contribution* is
  coefficient × standardised rank input relative to the mean class. Synced to `te-dev`;
  AppTest passes; not re-read in a browser.
- **Exploratory detector, committed before the first run.** New package
  `src/tumor_evidence/exploratory/`, **outside the guarded frozen paths** (`origin/`,
  `configs/`, `models/`, `pyproject.toml`, `uv.lock` are untouched). Question: does a
  distance score separate untrained from trained cancers better than the model's confidence?
  Fixed settings: the frozen RNA model's own space, PCA to 50 components fit on TCGA,
  Mahalanobis distance to the nearest class centre (pooled Ledoit-Wolf covariance), baseline
  = 1 − frozen top-class probability, TCGA cutoff = 95% of held-out TCGA passes (5-fold
  patient-level CV). MET500 labels are used only to score trained vs untrained. **Not tuned on
  MET500; both scores are reported whatever the result.**
- **Status:** exploratory and post hoc, designed after seeing the MET500 results. It cannot
  claim pre-registered status.

## 2026-12-02 · Exploratory detector: run and result (negative)

Started: 2026-12-02 10:37 EST · Finished: 10:43 EST

- **10:37 EST (15:37:13 UTC):** first run on `te-dev`, after the method commit `7ff7b83`.
  **15:39:39 UTC** finished (2 min 26 s, peak 3.6 GB). Both scores computed for 496 MET500
  patients with RNA; TCGA cutoffs from 5-fold patient-level CV.
- **10:40–10:42 EST (15:40:18–15:42:46 UTC):** re-run after one label-only change in
  `exploratory/ood.py` (the row called "other" is MET500's unclassified-diagnosis group, 93
  patients, not all 166 other cancers). Numbers identical; only the row label changed.
- **Result:** out of scope (53) vs in scope (277): distance AUROC **0.541 (0.473–0.611)**,
  confidence AUROC **0.722 (0.660–0.785)**. At 20% false alarms distance catches 6%, confidence
  40%. At the TCGA-chosen cutoff: distance flags 55.2% of in-scope and 71.7% of out-of-scope;
  confidence flags 74.4% and 100%. **The detector did not work; confidence is the better score.**
  Reported as a negative result; not adopted.
- **Frozen experiment unaffected:** `require_frozen()` still passes (freeze `f70165f`); no
  file under `src/tumor_evidence/origin`, `configs`, `models`, `pyproject.toml` or
  `uv.lock` changed.
- **Not tested:** why the distance score fails. The box plot suggests in-scope metastases are
  already as far from the TCGA classes as the untrained cancers (median ~9.2 vs ~9.4–9.6), but
  that is a reading of the plot, not an experiment.
- **Gaps:** I-SPY 2 and conformal prediction still not started. The Origin page explainer has
  not been re-read in a browser.

## 2026-12-02 · I-SPY 2 independent HER2 check (agent run, reviewed)

Started: 2026-12-02 10:46 EST · Agent finished: 10:54 EST · Reviewed and committed: 10:55 EST

- **Agent run** (`src/tumor_evidence/exploratory/ispy2.py`; source URLs are module constants,
  **not** in `configs/`, which is frozen):
  - 10:47:23–10:47:32 EST: downloads on `te-dev` (9 s) into `data/raw/ispy2/` with
    MANIFEST.json: GSE196093 series matrix, GPL28470, the GSE194040 gene-level matrix
    (49 MB) and two series matrices.
  - 15:51:45 UTC: first run (38 s); 15:53:03 UTC: final run (37 s) after wording fixes.
- **Accessions:** GSE196096 is a SuperSeries pointing to GSE194040 (mRNA, 988 arrays, 987
  patients) and GSE196093 (RPPA, 736 patients, 139 endpoints). Total HER2 = `ERBB2.total`
  (Dako A0485).
- **Join:** 736 patients have all three, 224 HER2+. Labels agree between the two releases for
  all 736.
- **Result:** AUC RNA 0.933 (0.908–0.955), protein 0.945 (0.922–0.964), paired protein − RNA
  +0.012 (−0.003 to +0.028): no clear winner. Protein added to RNA: AUC +0.012 (+0.003 to
  +0.021), balanced accuracy +0.005 (−0.007 to +0.016).
- **Review (main session):** re-ran on `te-dev`; the report reproduced identically. ruff and 5
  pytest tests pass for the new files. `require_frozen()` still passes (freeze `f70165f`).
- **Caveat:** whether TargetPrint (mRNA) ever decided a clinical label is unknown.

## 2026-12-02 · Detector diagnosis, fixes, conformal sets (agent run, reviewed)

Started: 2026-12-02 10:46 EST · Agent finished: 11:05 EST · Reviewed and committed: 11:07 EST

- **Plan before running:** `e4ea3d8` at 10:55:55 EST (plan file, `ood_fix.py`,
  `frozen_inputs.py`), pushed; first run 15:57:39 UTC (10:57:39 EST). After the plan
  commit, `ood_fix.py` changed only in the legend position; the rerun gave identical numbers.
- **Runs on `te-dev` (UTC):** diagnosis 15:56:31–15:57:39 (68 s, 4.0 GB); fixes
  15:57:39–15:59:40 (120 s); conformal 15:59:40–15:59:44 (4 s); plotting-only reruns
  16:00–16:04, same numbers.
- **Diagnosis:** median distance TCGA held-out 6.52, in-scope metastases 9.19, untrained
  9.47. Untrained cancers sit between two trained classes; organ, liver and library are not
  the cause.
- **Fixes:** confidence AUROC 0.722 is not beaten. Max-logit 0.695, energy 0.688, RMD 0.577,
  kNN 0.600; metastasis-calibrated 0.684 (out of scope) / 0.712 (all untrained); every CI vs
  confidence includes 0.
- **Conformal (α=0.10):** TCGA 89.9–90.0%; MET500 with TCGA calibration LAC 4.3%, APS 97.8% at
  4 classes per set; MET500 cross-conformal LAC 91.0% (set size 1.36), liver 82.4%; untrained
  0/219 empty sets.
- **Review (main session):** plan commit predates the first run (checked). Conformal re-run on
  `te-dev` gave identical numbers; only the runtime line differed. 121 pytest pass, ruff
  clean. `require_frozen()` still passes (freeze `f70165f`).
- **Not tested:** the nearest/2nd-nearest distance ratio (AUROC 0.75), found after the fact.

## 2026-12-02 · Corrections from an outside review; README results; reproduce script

Started: 2026-12-02 11:10 EST · Finished: 11:34 EST

- **Conformal cutoff off by one (bug, now fixed).** `conformal_quantile` took numpy's
  "higher" quantile at level k/n instead of the k-th smallest score, k = ⌈(n+1)(1−α)⌉. That is
  one rank too high for most n (92nd of 100 instead of 91st), so sets were slightly too large.
  Fixed, with a regression test for the exact rank. Re-run 16:21:11–16:21:16 UTC.
  **Corrected results:** MET500 cross-conformal LAC covers 91.0% (252/277) with mean **1.32**
  origins (was 1.36). Liver 82.4% (61/74). Coverage percentages are unchanged.
- **Added comparison:** always returning the top 2 origins covers 91.3% (253/277; liver 86.5%).
  Conformal's only gain is shorter lists (1.32 vs 2), and it needs labelled metastases.
- **Correction to the 11:07 entry:** it said organ, liver admixture and library "are not the
  cause". The checks found **little evidence** that they explain the failure; they are small and
  indirect and do not rule these factors out. Reworded in the plan, REPORT.md and the diagnosis
  report.
- **I-SPY 2, made concrete:** among the 119 RNA-uncertain tumors, adding protein changed 16
  calls: **10 wrong → right, 6 right → wrong** (all 736: 18 changed, 12 fixed, 6 broken).
  Computed on `te-dev` and written into the report by code (`changed_calls`, with a test).
  Re-run 16:22:35–16:23:14 UTC.
- **Hand-written conclusions moved into `reports/notes/`.** The diagnosis and fix reports
  had conclusions pasted in by hand, so a re-run could not reproduce them. The generators now
  read the notes files. Plan-commit provenance (`e4ea3d8`, 10:55:55 EST) is now written by the
  code. Re-run 16:30:11–16:33:25 UTC; numbers unchanged.
- **New:** `docs/REPORT.md` (full results and limitations, plain markdown); a README "Results at
  a glance" table; `scripts/reproduce.sh` / `make reproduce` (`1cb1abe`).
- **First clean-clone reproduce (16:18–16:26 UTC, fresh clone, empty data dir): FAILED at the
  MET500 step.** `te origin train` rewrites `reports/origin_tcga_selection.json`, a frozen
  input; only its `written_at` timestamp differed, and the freeze guard correctly refused. Every
  report up to that point matched apart from timestamps and runtimes. Fixed: the script now
  checks that file against the frozen copy (ignoring the timestamp) and restores it before the
  guarded step. The normaliser was also made to work with macOS sed (no `\b`).
- **`te-dev` "older commit":** the workspace there carries a stale `.git` from an early sync
  (54d1c12). Code is synced with rsync, so the files are current but the git pointer was not.
- **Not committed (not mine):** concurrent edits to `app/`, `.streamlit/config.toml` and a new
  `src/tumor_evidence/demo_ui.py` (about 580 changed lines) by another tool; left untouched.

## 2026-12-02 · Author email hidden, history rewritten, Apache-2.0, repo made public

Started: 2026-12-02 11:36 EST · Finished: 11:40 EST

- **User decision:** make the repo public. Hide the personal email first, and license the code
  under Apache-2.0.
- **Pre-publication scan of the full history:** no tokens or keys, no raw-data files, nothing
  controlled-access; largest tracked file 600 KB. The only personal item was the author email.
- **History rewrite (`git filter-branch`, in a scratch clone):** author and committer email of
  all 29 commits set to the GitHub no-reply address. Dates are unchanged. Every old commit hash
  cited in files or commit messages was mapped to its new hash (53 lines in 16 files, all hash
  swaps). **All commit hashes changed.** Key mapping:
  - freeze `98a2823` → **`f70165f`**
  - code_commit `fcb17cd` → **`01893c4`**
  - MET500 results `5687916` → `d219874`
  - detector plan `703e16a` → `7ff7b83`
  - fix plan `122c0af` → `e4ea3d8`

  Older entries above that cite the old hashes were rewritten by the mapping, so they read with
  the new hashes.
- **Checks before pushing:** no old email left; no stale hash cited; `frozen.yaml` code_commit =
  `01893c4`; freeze guard passes (`f70165f`); order preserved (freeze 03:03:40 EST, MET500
  report 03:05:08).
- **Force-pushed** over `fa758c8` → `ec75c75` (`--force-with-lease`). The local folder was moved
  onto the new history without touching other uncommitted edits. Repo-local `user.email` is now
  the no-reply address.
- **Regenerated** `reports/origin_external.md` and `origin_met500_predictions.parquet` (they
  record the freeze hash), running `te origin external` through the guard on a fresh clone,
  16:39:15–16:39:32 UTC. **Numbers identical**; only the recorded hash changed.
- **License:** Apache-2.0 (`LICENSE`), with a README note that raw data stay with their public
  sources and the repo holds only derived results.
- The earlier clean-clone reproduce (old hashes) is superseded; a final one runs on the public
  repo (next entry).

## 2026-12-02 · Final check: full reproduce from the public repo passes

Started: 16:40 UTC (11:40 EST) · Finished: 16:54:50 UTC (11:54 EST)

- **Anonymous `git clone https://github.com/DevSoVague/tumor-evidence.git`** (no credentials) at
  `17b8657` on `te-dev`, empty data directory, `TE_DATA_DIR=/tmp/repro-data bash scripts/reproduce.sh`.
- Re-downloaded every input from public sources. Rebuilt HER2, the tissue-of-origin features and
  TCGA training. Ran the **frozen MET500 test through the freeze guard** (`f70165f`), then the
  I-SPY 2, detector, diagnosis, fix and conformal analyses. 124 tests passed.
- **All 23 committed reports, CSVs and JSONs MATCH** HEAD apart from timestamps and runtimes. The
  frozen MET500 predictions (500 patients) match. TCGA selection matches its frozen copy
  apart from its timestamp. **Done in 14 min. Everything reproduces.**
- GitHub detects the license as Apache-2.0.
- Earlier attempts, for the record: the first clean-clone run (old hashes, 16:18 UTC) was refused at
  the MET500 step because training rewrote the frozen selection file's timestamp; the script was
  fixed. A relaunch at about 16:40 UTC failed to start (a `pkill -f` pattern matched its own shell)
  and was redone.
