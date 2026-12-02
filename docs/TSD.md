# Technical spec (TSD)

> **Living document.** How the system works, in the order things happen. What it does for the
> viewer is in [FSD.md](FSD.md); plan and status are in [README.md](README.md).
> Last updated: **2026-12-02**. Sections marked **(planned)** are design, not built yet.

## 1. One run, end to end (built)

The most common path: a fresh Brev instance goes from empty to a running HER2 app.

```mermaid
flowchart TD
    L[Laptop: code is the source of truth] -->|rsync, no .venv / data| B[Brev te-dev<br/>~/workspace/tumor-evidence]
    B --> S[scripts/brev_setup.sh]
    S --> G{nvidia-smi finds a GPU?}
    G -->|yes| GS[uv sync --locked --extra gpu<br/>adds cudf + cuml]
    G -->|no| CS[uv sync --locked<br/>CPU only]
    GS --> F
    CS --> F
    F[te fetch<br/>pinned cBioPortal files -> data/raw] --> M{file already there,<br/>same commit, same size?}
    M -->|yes| SK[skip]
    M -->|no| DL[download, sha256,<br/>write MANIFEST.json]
    SK --> BU
    DL --> BU
    BU[te her2 build<br/>one row per tumor -> her2_tumors.parquet] --> AU[te her2 audit<br/>-> reports/her2_audit.md]
    AU --> D[te doctor]
    D --> APP[streamlit on Brev :8501]
    APP -->|brev port-forward te-dev -p 8501:8501| V[Laptop browser<br/>localhost:8501]
```

1. **Code goes from the laptop to Brev.** `rsync` copies the repo into
   `/home/ubuntu/workspace/tumor-evidence`, leaving out the local `.venv` and `data/`.
2. **The setup script builds the environment.** It installs uv if missing, then checks for a
   GPU. With one, it installs the locked environment plus RAPIDS; without one, CPU only.
   Python 3.12 either way.
3. **`te fetch` downloads the data.** Each file comes from the cBioPortal datahub at one
   pinned commit. Files already downloaded at the same commit and size are skipped. New
   downloads get a sha256 recorded in `MANIFEST.json`.
4. **`te her2 build` makes the HER2 table.** For each cohort it pulls the ERBB2 row out of
   the DNA, GISTIC, RNA and protein files, joins them on sample ID, attaches the patient's
   clinical HER2 label, and writes one parquet file for both cohorts.
5. **`te her2 audit` checks what's usable.** Counts per cohort, DNA vs. clinical label,
   which test decided each label, and the tumors where DNA and protein disagree most. Written
   to `reports/her2_audit.md`.
6. **`te doctor` reports the machine state.** GPU, driver, RAPIDS, whether acceleration is
   on, where the data lives, which studies are downloaded.
7. **The app runs on Brev and is viewed on the laptop.** Streamlit listens on Brev's
   `localhost:8501`; `brev port-forward` tunnels it over SSH.

### Exact configuration

`configs/datasets.yaml`:

```yaml
datahub_ref: 5e7f0d2ab6a7699ed596c7ddeb83ece02e2ef9d5
studies:
  brca_cptac_2020:
    files: [data_clinical_patient.txt, data_clinical_sample.txt, data_log2_cna.txt,
            data_cna.txt, data_mrna_seq_fpkm.txt, data_protein_quantification.txt]
  brca_tcga:
    files: [data_clinical_patient.txt, data_clinical_sample.txt, data_linear_cna.txt,
            data_cna.txt, data_mrna_seq_v2_rsem.txt, data_rppa.txt]
```

Download URLs, tried in this order (`fetch.py`):

```
https://media.githubusercontent.com/media/cBioPortal/datahub/{ref}/public/{study}/{file}   # Git LFS files
https://raw.githubusercontent.com/cBioPortal/datahub/{ref}/public/{study}/{file}           # if the first returns 0 bytes
```

Assay specs (`her2/build.py`, `COHORTS`). Each row is the exact matrix row read:

| Cohort | Column | File | Row | Match | Unit | Transform |
|---|---|---|---|---|---|---|
| `cptac2020` | `dna` | `data_log2_cna.txt` | `ERBB2` | symbol | log2 copy-number ratio (GISTIC2 input) | none |
| | `dna_call` | `data_cna.txt` | `ERBB2` | symbol | GISTIC2 call (−2..2) | none |
| | `rna` | `data_mrna_seq_fpkm.txt` | `ERBB2` | symbol | log2 FPKM | none (already log2) |
| | `protein` | `data_protein_quantification.txt` | `ERBB2` (row `ERBB2\|NP_004439.2`) | symbol | log2 ratio, TMT mass spec | none |
| `tcga` | `dna` | `data_linear_cna.txt` | `ERBB2` | symbol | capped relative linear copy number (SNP6) | none |
| | `dna_call` | `data_cna.txt` | `ERBB2` | symbol | GISTIC2 call (−2..2) | none |
| | `rna` | `data_mrna_seq_v2_rsem.txt` | `ERBB2` | symbol | log2(RSEM + 1) | `log2(max(x,0) + 1)` |
| | `protein` | `data_rppa.txt` | `ERBB2\|HER2` | **exact** | RPPA log2, total HER2 antibody | none |

TCGA keeps only sample IDs ending `-01` (primary tumor). That drops 5 metastases (`-06`).

Clinical HER2 label rules (`her2/labels.py`), applied in this order:

```
TCGA (fields IHC_HER2, HER2_FISH_STATUS):
    FISH positive                       -> positive  (decided by FISH, or IHC+FISH)
    IHC positive                        -> positive  (IHC; flagged if FISH was negative)
    FISH negative                       -> negative  (FISH, or IHC+FISH)
    IHC negative                        -> negative  (IHC)
    IHC or FISH equivocal, unresolved   -> equivocal
    nothing usable                      -> unknown

CPTAC (field ERBB2_UPDATED_CLINICAL_STATUS):
    positive / negative / equivocal (any case) -> same, decided by "clinical record"
    anything else                              -> unknown
```

Missing-value spellings turned into NaN (`cbioportal.py`):
`""  NA  NaN  nan  [Not Available]  [Not Evaluated]  [Not Applicable]  [Unknown]  [Discrepancy]`

"Usable" (audit, and the modeling set): `complete` (dna, rna, protein all present) **and**
`her2_status` in {positive, negative}.

GPU acceleration (`accel.py`), set by `TE_ACCEL` or `te --accel`:

| Mode | Behavior |
|---|---|
| `auto` (default) | If `nvidia-smi` finds a GPU and RAPIDS is installed: `cudf.pandas.install()`, then `cuml.accel.install()`. Otherwise plain CPU, no error |
| `on` | Same, but raises if there's no GPU or either install fails |
| `off` | Never touches RAPIDS |

Streamlit (`.streamlit/config.toml`): `headless = true`, `address = "localhost"`,
`port = 8501`, `gatherUsageStats = false`.

### Gotchas

> **Every cBioPortal file orders its sample columns differently.** `data_cna.txt` starts
> with `X01BR001`; `data_log2_cna.txt` starts with `CPT000814`. The build joins on sample ID
> and never on column position. `tests/test_build.py` checks this with deliberately shuffled
> fixtures.

> **FISH is a DNA test.** 190 of the 762 usable TCGA labels were decided by FISH, which
> measures the same thing as research copy number. Those labels agree with DNA partly by
> construction, so DNA will look better than it is unless results are split by
> `her2_decided_by`.

> **The Pan-Cancer Atlas TCGA study has no HER2 IHC/FISH fields.** Only the legacy
> `brca_tcga` study does. Don't "upgrade" to `brca_tcga_pan_can_atlas_2018` for HER2.

> **RPPA has two HER2 rows:** `ERBB2|HER2` (total protein) and `ERBB2|HER2_pY1248` (phospho).
> A symbol match on `ERBB2` raises an error on purpose. The TCGA spec uses an exact match.

> **CPTAC's `ERBB2_PROTEOGENOMIC_STATUS` is the paper's own call from research DNA + protein.**
> It's kept as `paper_pg_status` for reference only. Using it as a label would leak the
> answer into the inputs.

> **Values are on different scales per cohort**, e.g. TCGA DNA is capped linear and CPTAC is
> log2 ratio. TCGA's DNA cap shows up as identical z-scores (12.96) for the most amplified
> tumors. Standardize within cohort; never pool raw values.

> **Acceleration must start before pandas is imported.** The CLI imports only the stdlib
> and `accel` at module level and loads everything else inside each command. Importing
> pandas at the top of `cli.py` would silently leave pandas on the CPU. The Streamlit app
> never enables acceleration.

> **cudf pins pandas to `>=3.0,<3.1`.** The lockfile resolves pandas 3.0.6 for both the
> laptop and the GPU box, so behavior is identical. Adding a dependency that needs
> pandas < 3 would break `uv sync --extra gpu`.

> **The LFS URL returns 0 bytes for small, non-LFS files** (e.g. `meta_*.txt`), and the raw
> URL returns a pointer stub for LFS files. The fetcher tries LFS first, falls back to raw,
> and rejects anything starting with `version https://git-lfs`.

> **Brev keeps only `/home/ubuntu/workspace` when stopped**, and deleting the instance loses
> everything. Disk is billed even while stopped (128 GiB ≈ $0.03/hr). If credits run out,
> Brev may stop, then delete, instances.

### What you can check after a run

| Artifact | Where | Contents |
|---|---|---|
| Downloaded files + provenance | `data/raw/<study>/MANIFEST.json` | URL, commit, bytes, sha256, download time per file |
| HER2 table | `data/processed/her2_tumors.parquet` | 1,220 rows (122 CPTAC + 1,098 TCGA) |
| HER2 table metadata | `data/processed/her2_tumors.meta.json` | Build time, datahub commit, units per assay per cohort |
| Audit | `reports/her2_audit.md` | Counts, DNA vs. clinical, label source, disagreement cases |
| Machine state | `te doctor` output | GPU, driver, RAPIDS versions, acceleration on/off, data dir, studies present |
| Environment | `uv.lock` | Exact versions for macOS and Linux (incl. cudf-cu12 26.10.2, cuml-cu12 26.10.0) |

## 2. HER2 modeling and reveal policies (built: `te her2 benchmark`)

```mermaid
flowchart TD
    T[her2_tumors.parquet<br/>usable rows only] --> Z[z-score each assay<br/>within cohort]
    Z --> CV[TCGA: 5-fold stratified CV<br/>by patient]
    CV --> M4[fit 4 calibrated logistic models:<br/>D, D+R, D+P, D+R+P]
    M4 --> P{for each held-out tumor:<br/>P HER2+ given DNA}
    P -->|outside uncertain band| DEC[decide on DNA alone]
    P -->|inside band| PICK[reveal the assay that best resolved<br/>similar training cases]
    PICK --> DEC2[decide with D+R or D+P model]
    DEC --> S[score: agreement vs. assays revealed]
    DEC2 --> S
    S --> FR[sweep band width -> frontier curve<br/>+ 4 fixed strategies as points]
    FR --> R[CPTAC replay: refit on all TCGA,<br/>apply unchanged]
```

1. **Inputs:** usable rows, with each assay z-scored within its cohort (median/MAD, same
   as the audit).
2. **Four models**, one per set of observed assays: `StandardScaler` + `LogisticRegression(C=1)`.
   No separate calibration step. Out-of-fold ECE is ≤ 0.04 on strict labels, so plain logistic
   regression is already well calibrated here. Revisit if ECE rises.
3. **Adaptive policy:** if |P(HER2+ | DNA) − 0.5| < w (symmetric band), reveal first the assay
   whose model had the lower inner-CV log-loss on the tumor's 30 nearest training neighbors
   by DNA (`z_dna`, `dna_call`). If still inside the band, reveal the other assay too.
   Otherwise decide on DNA alone. w is swept over 0.05–0.5. The demo band is the smallest w
   where 'choose' is within 0.01 balanced accuracy of revealing everything, picked on TCGA.
4. **Fixed strategies:** DNA only, always RNA, always protein, reveal everything.
5. **Score:** balanced accuracy vs. the clinical label, against mean assays revealed (0, 1
   or 2 beyond DNA). 1,000 bootstrap resamples for CIs. Reported by label set (original /
   strict) and subset (all, DNA-uncertain, positives without amplification). The split by
   `her2_decided_by` is **not built yet**.
6. **External replay:** fit on all TCGA, apply to CPTAC unchanged. Protein platforms
   differ (RPPA vs. mass spec), which within-cohort z-scoring partly absorbs. Report the
   drop.

Open design choices: whether "decide" should use a threshold tuned on TCGA inner folds
instead of 0.5; whether to add the `her2_decided_by` split.

## 3. Project B: tissue of origin

```mermaid
flowchart TD
    A[TCGA pan-cancer: expression, MC3 mutations,<br/>arm-level CNA] --> H
    B[MET500: expression, mutations,<br/>origin + biopsy organ + library] --> AU[audit counts] --> CL[choose 4-6 classes<br/>+ out-of-scope set]
    CL --> H[harmonize: gene intersection,<br/>per-sample rank normalization]
    H --> TR[TCGA CV: DNA-only, RNA-only,<br/>combined early vs late fusion]
    TR --> FZ[freeze configs/frozen.yaml]
    FZ --> EX[MET500 external test]
    EX --> O1[top-1/top-2]
    EX --> O2[risk-coverage]
    EX --> O3[by biopsy organ]
    EX --> O4[out-of-scope deferral]
    EX --> O5[liver-gene ablation]
```

- **RNA features:** the 19,063 genes in both cohorts minus genes at the expression floor in
  > 95% of either cohort (18,489 left), ranked within each sample (robust to pipeline
  differences). 5,000 genes chosen by variance on TCGA training folds only (nested CV).
- **DNA features:** 299 driver genes (Bailey 2018) as mutated / not mutated, plus TMB
  z-scored within cohort. Unmeasured DNA is missing, never 0. Arm-level copy number not used.
- **Models (built, `origin/modeling.py`, `origin/train.py`):** multinomial logistic regression
  per modality with temperature scaling on an inner 20% hold-out; combined = late fusion
  (geometric mean). XGBoost not built (LR is ~99.7% on TCGA; no GPU needed).
- **Deferral:** max calibrated probability below a threshold chosen on TCGA (80% coverage of
  the final recipe's out-of-fold predictions). Mahalanobis out-of-scope detection not built;
  out-of-scope is measured as how often max-probability answers an excluded type.
- **Freeze (`origin/freeze.py`):** `configs/frozen.yaml` + fitted models in `models/origin/`
  with sha256; `te origin external` refuses unless the freeze commit is pushed, nothing under
  `src/tumor_evidence/origin`, `configs`, `models`, `pyproject.toml`, `uv.lock` changed after
  it, and every hash matches.
- **Data sources:** see `reports/origin_audit.md` (UCSC Xena MET500 + TOIL + MC3, cBioPortal).

Gotchas known in advance:

> **Biopsy-organ signal.** Liver biopsies carry hepatocyte genes and lymph nodes carry
> immune genes. Don't make liver cancer (LIHC) a class unless deliberately testing this;
> the liver-gene ablation measures how much it matters.

> **TCGA skin melanoma is mostly metastases.** If melanoma is a class, its "primary"
> training data already contains metastases.

> **MET500 has polyA and capture RNA libraries, sometimes both for one patient.** Keep one
> library per patient and record which.

> **Never tune on MET500.** `frozen.yaml` must be committed before the first MET500
> prediction. The git history is the proof.

## 4. Infrastructure

| Item | Value |
|---|---|
| Instance | `te-dev`: GCP n2d-standard-8, x86_64, 8 vCPU, 32 GiB RAM, 128 GiB disk, VM Mode w/ Jupyter, stoppable |
| Cost | ~$0.30/hr running, ~$0.03/hr stopped (disk) |
| Workspace | `/home/ubuntu/workspace/tumor-evidence` |
| Access | `ssh te-dev` / `brev shell te-dev` (after `brev refresh`); `brev port-forward te-dev -p 8501:8501` |
| Sync | `rsync -a --exclude .venv --exclude data ./tumor-evidence/ te-dev:/home/ubuntu/workspace/tumor-evidence/` |
| Python | 3.12 (uv-managed), `requires-python >=3.12,<3.14` |
| GPU extra | `cudf-cu12>=26.10`, `cuml-cu12>=26.10`, Linux only; cu12 wheels run on CUDA 12 and 13 drivers |
| Tests | `make test` (pytest, 40 tests); `make lint` (ruff) |

## 5. Code map

| Path | Role in the workflow |
|---|---|
| `src/tumor_evidence/cli.py` | `te` entry point; turns acceleration on first, then loads the command |
| `src/tumor_evidence/accel.py` | GPU detection + RAPIDS zero-code-change modes |
| `src/tumor_evidence/fetch.py` | Step 3: pinned downloads + manifest |
| `src/tumor_evidence/cbioportal.py` | Readers: clinical tables, streaming matrix-row extraction |
| `src/tumor_evidence/her2/labels.py` | Clinical label rules |
| `src/tumor_evidence/her2/build.py` | Step 4: assay specs per cohort → parquet |
| `src/tumor_evidence/her2/audit.py` | Step 5: counts and disagreement cases → markdown |
| `src/tumor_evidence/her2/benchmark.py` | §2: models, reveal policies, frontier, CPTAC replay → `her2_benchmark.md`, `her2_frontier.csv`, `her2_oof.parquet` |
| `src/tumor_evidence/doctor.py` | Step 6 |
| `app/Home.py` | Step 7 |
| `app/pages/1_HER2_replay.py` | HER2 replay page + results chart (reads the benchmark outputs) |
| `scripts/brev_setup.sh` | Steps 2–6 in one command |
