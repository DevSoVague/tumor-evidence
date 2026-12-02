# Tumor Evidence

**Is the evidence enough to decide, and if not, what should happen next?**

Tumor Evidence studies two decisions using DNA, RNA, and protein measurements from public
cancer cohorts. **Both experiments are implemented**, with interactive Streamlit demos and
held-out benchmarks.

- [HER2 assay selection](#her2-replay--which-test-would-you-run-next) is the original idea.
  Given a breast tumor’s DNA result, which extra test is worth running?
- [Tissue of origin with deferral](#origin-case-review--where-did-this-metastasis-start) is
  the main experiment. Given a metastatic biopsy, where did the cancer start, and when
  should the model send the case for review?

## Problem statements and what we built

### HER2 replay · Which test would you run next?

**Problem statement.** Given a breast tumor’s DNA copy number for *ERBB2*, decide whether
to stop or reveal RNA or protein next. Can a policy that chooses which assay to reveal
match the recorded clinical HER2 status just as often while using fewer assays?

Extra copies of *ERBB2* do not always produce a corresponding increase in HER2 protein, so
the assays can tell different stories. In the replay, DNA is visible first. Reveal RNA or
protein, watch the model’s estimate change, then open the clinical record. In CPTAC case
`X11BR019`, revealing protein moves the estimate from about **45% to 32%**. The recorded
status is HER2-negative.

We trained on TCGA breast tumors, compared fixed and adaptive assay-reveal policies, and
replayed cases from a separate CPTAC cohort. The benchmark found no clear advantage for
choosing the next assay per tumor. In a separate I-SPY 2 analysis, adding protein changed
**16** of **119** RNA-uncertain calls. It corrected **10** and introduced **6** errors.
[HER2 benchmark](reports/her2_benchmark.md) · [I-SPY 2 analysis](reports/her2_ispy2.md)

### Origin case review · Where did this metastasis start?

**Problem statement.** Can DNA and RNA identify where a metastasis started and flag cases
outside the model’s scope? Use a metastatic biopsy’s molecular measurements to return
a ranked list of likely primary origins or flag the sample for review when the evidence is weak.

A metastasis can retain gene-expression programs from its original tissue while the biopsy
also contains signals from the organ where it was sampled. The demo lets you compare the
RNA-only and combined models’ rankings, apply an answer-or-defer cutoff, and reveal the
recorded origin. The benchmark also evaluates the DNA-only model.

We trained on TCGA primaries from five categories: **breast, prostate, sarcoma, lung NSCLC,
and esophagogastric cancer**. We froze the models and decision rules before testing on
MET500 metastases. RNA ranked the correct origin first in **84.8%** of 277 in-scope biopsies,
but the RNA cutoff learned on TCGA answered **zero** of them. Reliably flagging cancers
outside the five trained categories remains an open problem. The MET500 cases have known
origins. Clinical validation for cancer of unknown primary would require a dedicated cohort.
[Frozen external test](reports/origin_external.md) · [Detector comparisons](reports/origin_exploratory_ood_fix.md)

### NVIDIA BioHack context

The Nucleate Pittsburgh BioHack 2026 Multi-Omics brief asks, “How can we prototype agentic
frameworks that leverage GNNs to parse phenotype-genotype knowledge graphs?” Tumor Evidence
implements the oncology benchmarks and interactive replays. A follow-up could test whether
a knowledge graph and GNN improve origin ranking or help an agent choose which evidence to
inspect next.

The stack is Python, pandas, scikit-learn, and Streamlit. Both benchmarks were run on CPU,
and the app runs on a laptop or on **NVIDIA Brev**.

**Plan, status and decisions: [docs/README.md](docs/README.md)** (the ground truth) ·
[Functional spec](docs/FSD.md) · [Technical spec](docs/TSD.md)

## Results at a glance

Full results and limitations: **[docs/REPORT.md](docs/REPORT.md)**. 95% CIs from bootstrap
resamples of patients.

| Question | Result |
|---|---|
| HER2: can an adaptive reveal policy improve decisions? | No clear gain over fixed strategies. In the 26 DNA-uncertain TCGA tumors with strict labels, adding RNA moved balanced accuracy from 0.60 to 0.65, with wide intervals |
| HER2: RNA or protein? (I-SPY 2, 736 patients) | About equal: AUC 0.93 vs 0.95, paired difference +0.01 (−0.003 to +0.03). Where RNA was uncertain (119), adding protein fixed 10 calls and broke 6 |
| Tissue of origin, TCGA primaries (5-fold CV) | RNA 99.7% top-1 (n=3,399) |
| Tissue of origin, MET500 metastases (frozen test, `f70165f`) | RNA **84.8%** top-1 (80.9–88.8, n=277) and 91.3% top-2. The combined model scored 1.8 percentage points lower on paired cases (95% CI −4.7 to +0.7) |
| Liver biopsies | **71.6%** (60.8–82.4, n=74); removing liver genes does not help |
| Answer or defer on MET500 | The frozen TCGA RNA cutoff answered 0 of 277 in-scope biopsies. In a retrospective analysis, the most confident 222 of 277 (80.1%) were 91.9% correct |
| Flag untrained cancer types | Confidence AUROC 0.72. The distance detector and four exploratory follow-ups showed no clear improvement over confidence |
| Conformal sets (target 90%) | 90% on TCGA, **4%** on metastases when calibrated on TCGA, 91% when calibrated on metastases (1.32 origins per list; always returning the top 2 covers 91.3%) |

Reproduce everything from public data: `make reproduce` (about 15 min; see
[docs/REPORT.md](docs/REPORT.md#5-reproducing)).

## Quickstart on Brev

From your laptop (Brev CLI installed and `brev login` done):

```bash
brev create te-dev                         # or pick a CPU type in the console (what te-dev uses)
# clone this repo into ~/workspace, or copy it directly, leaving out .venv and data:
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
- A CPU instance can run both benchmarks and the Streamlit demo.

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
app/pages/1_HER2_replay.py   HER2 replay page
app/pages/2_Origin_case_review.py  metastatic biopsy case review
scripts/brev_setup.sh       one-shot setup on a Brev instance
```

## License

Code: [Apache License 2.0](LICENSE). Raw data are not redistributed: they are downloaded
from their public sources (TCGA and CPTAC via cBioPortal and UCSC Xena, MET500 via cBioPortal and
UCSC Xena, I-SPY 2 via NCBI GEO), and each keeps its own terms of use. The repository holds only derived results (counts,
per-sample predictions and scores keyed by public sample IDs).
