# tumor-evidence

**Is the evidence enough to decide, and if not, what should happen next?** Two projects, one
codebase:

1. **HER2: which test would you run next?** A breast tumor's DNA result for HER2 is
   ambiguous. Would RNA or protein resolve it? Replays real tumors one assay at a time and
   scores reveal strategies by agreement with the clinical HER2 result vs. assays used.
2. **Tissue of origin with deferral.** Predict where a metastasis started from DNA
   and RNA (train on TCGA primaries, test on MET500 metastases), or flag it for review.

Built to run on **NVIDIA Brev** (currently a CPU instance, `te-dev`; GPU optional) and on a laptop.

**Plan, status and decisions: [docs/README.md](docs/README.md)** (the ground truth) ·
[Functional spec](docs/FSD.md) · [Technical spec](docs/TSD.md)

## Results at a glance

Full results and limitations: **[docs/REPORT.md](docs/REPORT.md)**. 95% CIs from bootstrap
resamples of patients.

| Question | Result |
|---|---|
| HER2: does a second assay change the call? | Mostly no. DNA settles most tumors; RNA helps only a small DNA-uncertain group (26 tumors: balanced accuracy 0.60 → 0.65, wide CI). The TCGA clinical label is the main ceiling |
| HER2: RNA or protein? (I-SPY 2, 736 patients) | About equal: AUC 0.93 vs 0.95, paired difference +0.01 (−0.003 to +0.03). Where RNA was uncertain (119), adding protein fixed 10 calls and broke 6 |
| Tissue of origin, TCGA primaries (5-fold CV) | RNA 99.7% top-1 (n=3,399) |
| Tissue of origin, MET500 metastases (frozen test, `f70165f`) | RNA **84.8%** top-1 (80.9–88.8, n=277), top-2 91.3%; DNA adds nothing |
| Liver biopsies | **71.6%** (60.8–82.4, n=74); removing liver genes does not help |
| Answer only the most confident 80% | 91.9% correct (n=222) |
| Flag untrained cancer types | Not solved: confidence AUROC 0.72; a distance detector and 4 pre-registered fixes did not beat it |
| Conformal sets (target 90%) | 90% on TCGA, **4%** on metastases when calibrated on TCGA, 91% when calibrated on metastases (1.32 origins per list; always returning the top 2 covers 91.3%) |

Reproduce everything from public data: `make reproduce` (about 15 min; see
[docs/REPORT.md](docs/REPORT.md#5-reproducing)).

## Quickstart on Brev

From your laptop (Brev CLI installed and `brev login` done):

```bash
brev create te-dev                         # or pick a CPU type in the console (what te-dev uses)
# get the code onto the box: push to a private GitHub repo and `git clone` it into
# ~/workspace, or copy it directly, leaving out the local .venv and data:
brev refresh                               # adds te-dev to your ~/.ssh/config
rsync -a --exclude .venv --exclude data ./tumor-evidence/ te-dev:/home/ubuntu/workspace/tumor-evidence/
brev exec te-dev "cd ~/workspace/tumor-evidence && bash scripts/brev_setup.sh"
brev open te-dev                           # VS Code over SSH (or: brev shell te-dev)
```

Then on the instance run `uv run streamlit run app/Home.py` (Brev VMs have no `make`), and on your laptop
`brev port-forward te-dev -p 8501:8501`, then open http://localhost:8501.

Brev notes:

- Keep the repo in `/home/ubuntu/workspace`. Only that directory survives `brev stop`.
  Deleting the instance loses everything, so push code to git before stopping.
- `data/` is not in git. `te fetch` downloads it again in under a minute, pinned to the
  same datahub commit, so a new box gets byte-identical inputs.
- HER2 work is small and doesn't need a GPU. A CPU instance is fine until the
  tissue-of-origin models.

## Quickstart on a laptop

```bash
make setup        # uv sync --locked (Python 3.12, CPU)
make data         # ~450 MB, mostly TCGA expression and copy number
make her2         # builds data/processed/her2_tumors.parquet + reports/her2_audit.md
make app          # http://localhost:8501
make test
```

## Commands

| Command | What it does |
|---|---|
| `te doctor` | GPU, driver, RAPIDS, acceleration status, data dir, which studies are downloaded |
| `te fetch [source or project…]` | Download pinned inputs (default: HER2, ~450 MB); `te fetch origin` = tissue of origin (~1.3 GB, run on Brev). Records URL, size, sha256 in `MANIFEST.json` |
| `te her2 build` | One row per tumor: ERBB2 DNA, RNA, protein, clinical HER2 label |
| `te her2 audit` | Usable-tumor counts, DNA vs clinical, label source, DNA/protein disagreements |
| `te origin audit` | Tissue of origin: MET500 + TCGA counts by type, biopsy site, library, modality → `reports/origin_audit.md` |
| `te origin features` | Tissue of origin: TCGA + MET500 metadata, RNA and DNA feature tables → `data/processed/origin_*.parquet`, `reports/origin_features.md` (run on Brev) |
| `te her2 benchmark` | Reveal-policy benchmark (original + strict labels, CPTAC replay) → `reports/her2_benchmark.md` |

## GPU acceleration

`uv sync --locked --extra gpu` (or `make setup-gpu`) adds RAPIDS (`cudf-cu12`, `cuml-cu12`; Linux only, locked in `uv.lock`).
The CLI then turns on `cudf.pandas` and `cuml.accel`, so the same pandas and
scikit-learn code runs on the GPU with no code changes, and falls back to the CPU for
anything unsupported. Control it with `TE_ACCEL=auto|on|off` or `te --accel …`. `auto`
(the default) turns it on only when a GPU and RAPIDS are present. The Streamlit app always
runs on plain pandas.

## Data

| Cohort | Study | Tumors | DNA | RNA | Protein | Clinical HER2 label |
|---|---|---|---|---|---|---|
| `tcga` (develop) | `brca_tcga` (legacy Firehose) | 1,098 | SNP6 copy number | RSEM | RPPA antibody | IHC and FISH, recorded separately |
| `cptac2020` (replay) | `brca_cptac_2020` | 122 | WES copy number | FPKM | TMT mass spec | "Updated clinical status" |

Use `brca_tcga`, not the Pan-Cancer Atlas study: only the legacy study has the HER2
IHC and FISH fields.

Label rules (`her2/labels.py`): FISH-amplified or IHC-positive means positive. FISH- or
IHC-negative means negative. Equivocal and unresolved cases are kept out. Every label
records which clinical test decided it, because **FISH is a DNA test**: FISH-decided labels
agree with research DNA partly by construction. Report results split by `her2_decided_by`.

Values stay on each cohort's own scale. Standardize within a cohort and never pool raw
values across cohorts.

## Layout

```
configs/datasets.yaml       pinned datahub commit + files per study
src/tumor_evidence/
  accel.py                  optional RAPIDS acceleration (must run before pandas import)
  cbioportal.py             readers for cBioPortal clinical tables and matrices
  fetch.py                  downloads + MANIFEST.json
  doctor.py                 environment check
  her2/labels.py            clinical HER2 label rules
  her2/build.py             per-cohort assay specs -> her2_tumors.parquet
  her2/audit.py             counts and disagreement cases -> reports/her2_audit.md
  her2/benchmark.py         models + reveal policies -> reports/her2_benchmark.md
app/Home.py                 Streamlit (port 8501)
app/pages/1_HER2_replay.py  HER2 replay page
scripts/brev_setup.sh       one-shot setup on a Brev instance
```

## License

Code: [Apache License 2.0](LICENSE). Raw data are not redistributed: they are downloaded
from their public sources (TCGA and CPTAC via cBioPortal and UCSC Xena, MET500 via cBioPortal and
UCSC Xena, I-SPY 2 via NCBI GEO), and each keeps its own terms of use. The repository holds only derived results (counts,
per-sample predictions and scores keyed by public sample IDs).
