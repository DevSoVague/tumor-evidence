# Work log

Last updated: **2026-12-02**

> A running record of what was done, what we learned, and where things are.
> **[docs/README.md](README.md) remains the ground truth for the plan** (schedule, decisions,
> open questions). If this log and the plan disagree, the plan wins; fix this log.

## Status

Week 1, days 1–4 (shared base + HER2 warm-up) are done on the Brev CPU instance `te-dev`. We
have a pinned data pipeline, a HER2 table and audit, a reveal benchmark on two TCGA label
sets plus an external CPTAC replay, and a Streamlit replay page. The main finding is that the
**TCGA clinical labels, not the models, limit HER2 accuracy**: AUC ~0.80 on the original
labels vs. ~0.92 on a stricter, internally consistent label. Three small items from days 2–4
are still open (reliability plot, browser check of the replay page, a demo case that flips
at 0.5). See [Known gaps](#known-gaps--not-yet-done). **Next: day 5, tissue of origin.**
Download TCGA pan-cancer + MET500, audit counts by cancer type × biopsy organ × library, and
freeze the class list.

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
| `uv run te fetch [study…]` | Download the pinned cBioPortal files (~450 MB); writes `MANIFEST.json` with URL, size, sha256 |
| `uv run te her2 build` / `audit` / `all` | Build the one-row-per-tumor HER2 table, then write the audit |
| `uv run te her2 benchmark` | Models, reveal policies, frontier, CPTAC replay (not run by `brev_setup.sh` or `make`) |
| `uv run streamlit run app/Home.py` | The app on port 8501 |
| `uv run pytest -q` | Tests: **40 pass** (2026-12-02, laptop) |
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
| `reports/her2_frontier.csv` | Balanced accuracy vs. assays revealed, every strategy × band × subset × label set; feeds the results chart |

### Code

| Path | Role |
|---|---|
| `src/tumor_evidence/cli.py` | `te` entry point; enables acceleration before pandas loads |
| `src/tumor_evidence/accel.py` | GPU detection, optional RAPIDS zero-code-change modes |
| `src/tumor_evidence/fetch.py`, `cbioportal.py` | Pinned downloads; readers for clinical tables and matrix rows |
| `src/tumor_evidence/her2/labels.py` | `tcga_label`, `tcga_strict_label`, `cptac_label` |
| `src/tumor_evidence/her2/build.py`, `audit.py`, `benchmark.py` | Table, audit, benchmark |
| `scripts/brev_setup.sh` | One-shot Brev setup: uv, env (GPU extra if a GPU exists), fetch, `her2 all`, doctor |
| `tests/` | `test_labels.py`, `test_build.py`, `test_cbioportal.py`, `test_benchmark.py` |

### App pages

| Page | What it shows |
|---|---|
| `app/Home.py` | Cohort counts, per-cohort assay units, disagreement tables, all tumors |
| `app/pages/1_HER2_replay.py` | **Replay tab:** pick a tumor (featured first, then most DNA-uncertain), reveal RNA/protein, watch P(HER2+) update, see the adaptive policy's advice, show the clinical answer. **Results tab:** cost–agreement frontier with bootstrap CIs per subset. Sidebar: strict/original labels, CPTAC/TCGA tumors |

## Infrastructure and cost habits

| Task | Command (from the laptop unless noted) |
|---|---|
| Sync code to Brev | `rsync -a --exclude .venv --exclude data ./tumor-evidence/ te-dev:/home/ubuntu/workspace/tumor-evidence/` |
| First-time setup | `brev exec te-dev "cd ~/workspace/tumor-evidence && bash scripts/brev_setup.sh"` |
| SSH config refresh | `brev refresh`, then `ssh te-dev` or `brev shell te-dev` |
| Run the app (on `te-dev`) | `uv run streamlit run app/Home.py` |
| View the app | `brev port-forward te-dev -p 8501:8501`, then http://localhost:8501 |
| Start again | `brev start te-dev` |
| **End of every session** | **`brev stop te-dev`** |

- Budget: $100 credit. ~$0.30/hr running, ~$0.03/hr stopped (disk still bills).
- Only `/home/ubuntu/workspace` survives a stop. Deleting the instance loses everything; the
  laptop copy is the source of truth.
- `data/` is not in git or rsync. `te fetch` rebuilds byte-identical inputs in under a minute.
- HER2 needs no GPU. Switch to the cheapest stoppable GPU (A10 / L40S) only if week-2
  training takes over ~10 min per run.

## Known gaps / not yet done

| Gap | Detail |
|---|---|
| Reliability plot | ECE and Brier are reported; the plot itself (FSD A3) is pending |
| Browser check | Replay page passed an AppTest smoke test on Brev but has not been viewed through `brev port-forward` (FSD A5) |
| No flip at 0.5 on CPTAC | With strict labels and the TCGA-chosen band (0.05), no CPTAC tumor flips to the correct call (FSD A6). The demo leans on X11BR019's probability drop and X09BR004's assay choice instead |
| Split by `her2_decided_by` | The plan says to split results by which test decided the label; the benchmark splits by label set and subset, not by IHC vs. FISH. No IHC/FISH toggle in the app |
| Calibration method | Models are plain logistic regression (standardized inputs); the planned Platt/isotonic calibration step was not added |
| Benchmark not in setup | `brev_setup.sh` and the Makefile do not run `te her2 benchmark`; on a fresh box the replay page shows "No benchmark yet" until it is run |
| Equivocal tumors | CPTAC 8, TCGA 21 excluded from scoring; not yet shown as "hard cases" in the demo |
| I-SPY 2 | GSE196096 / GSE196093 listed as an RNA-vs-protein check; not downloaded or verified |
| No commits, no remote | The repo is `git init`-ed with no commits yet; code exists only on the laptop and `te-dev`. Pushing to a private repo is an open question |
| Tissue of origin | Days 5–10 not started; MET500 open-file availability still to verify |

### Fixed right after this log was written (2026-12-02)

- Docs now say 40 tests. TSD §2 describes the benchmark as built: plain logistic regression
  with no separate calibration step (ECE ≤ 0.04), and the symmetric band with
  nearest-neighbor assay choice.
- FSD A4 is marked partial: the IHC/FISH split and its app toggle aren't built. The "hard
  case" button wording now matches the app.
- The root README lists `te her2 benchmark` and the replay page, and describes `te-dev` as a
  CPU instance. `make her2` and `scripts/brev_setup.sh` now also run the benchmark, so a
  fresh box has data for the replay page.
- The plan marks X03BR013 as an early candidate, replaced by X11BR019 / X09BR004 / X09BR007.
- Still open: the pandas 3.0.x pin lives only in `uv.lock` (fine while installs use
  `--locked`); git has no commits or remote yet; the IHC/FISH split.
