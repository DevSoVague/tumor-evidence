"""Day 8: fit the frozen recipe on ALL TCGA and write the freeze config.

`te origin fit-final`
    Reads reports/origin_tcga_selection.json (day-7 recipe + thresholds), fits on every TCGA
    in-scope sample with the modality, and writes models/origin/:
        rna.joblib, dna.joblib, rna_no_liver.joblib   ModalityModel bundles (joblib)
        rna_input_genes.txt, dna_features.txt          ordered model inputs
        MANIFEST.json                                 sha256 of every file + fit facts
    The models are small (< 1 MB each), so they are committed with the code: the frozen
    experiment survives losing the instance. A copy goes to data/processed/origin_models/.
    No MET500 sample is used, except the label-free floor rule (expression values only).

`te origin write-frozen`
    After the code + models commit: writes configs/frozen.yaml with code_commit = HEAD and
    every hash. Commit and push that file alone: that commit is the freeze.
"""

from __future__ import annotations

import json
import shutil
import subprocess
from datetime import UTC, datetime

import numpy as np
import yaml

from tumor_evidence import paths
from tumor_evidence.origin.classes import IN_SCOPE, OUT_OF_SCOPE
from tumor_evidence.origin.evaluate import top_k_accuracy
from tumor_evidence.origin.features import DRIVER_FILE, NONSILENT, read_driver_genes
from tumor_evidence.origin.freeze import FROZEN_PATH, GUARDED_PATHS
from tumor_evidence.origin.modeling import (
    CLASSES,
    LIVER_GENES_FILE,
    TMB,
    dna_features,
    dump_bytes,
    fit_modality,
    floor_filtered_genes,
    label_index,
    load_model,
    load_tables,
    read_gene_list,
    sha256_file,
    sha256_list,
)
from tumor_evidence.origin.train import SELECTION_FILE

MODELS_DIR = paths.REPO_ROOT / "models" / "origin"
MANIFEST = MODELS_DIR / "MANIFEST.json"
MODEL_FILES = {"rna": "rna.joblib", "dna": "dna.joblib", "rna_no_liver": "rna_no_liver.joblib"}

# Planned MET500 analyses, in order. Anything else in the external report is EXPLORATORY.
ANALYSES = [
    ("A1 headline: top-1 / top-2 accuracy on in-scope MET500 patients for RNA-only, DNA-only and "
    "combined, each on every patient with the modality and on the paired (RNA + DNA) patients; "
    "TCGA nested-CV numbers next to them; 95% bootstrap CIs"),
    "A2 per-class patient counts, top-1 / top-2 accuracy and confusion matrix (RNA-only, combined)",
    "A3 TCGA-like subtypes (headline) next to all subtypes",
    "A4 by RNA library: polyA vs capture",
    ("A5 deferral. PRIMARY metric (threshold-free): risk-coverage curve on in-scope MET500 and "
    "its AURC, plus accuracy at fixed coverages 50% / 80% / 100% (most confident first). "
    "Pre-registered TCGA threshold (80% TCGA coverage): coverage it actually achieves on MET500 "
    "and accuracy among answered. SECONDARY, label-free: a threshold set on MET500's own "
    "in-scope top-class probabilities alone (no correctness labels) so that 80% of in-scope "
    "MET500 cases are answered, with accuracy among answered. RNA-only (primary), combined, "
    "DNA-only. Added before the freeze because TCGA is nearly separable (RNA threshold 0.9998), "
    "so the TCGA threshold is not expected to transfer"),
    ("A6 by biopsy organ: liver, lymph node, soft tissue, bone marrow (organs with >= 10 in-scope "
    "patients)"),
    ("A7 FLAGSHIP liver biopsies only: can the model separate different primaries in the same "
    "organ? per-class n, top-1 with CIs, confusion, answered at the frozen threshold "
    "(RNA-only and combined)"),
    ("A8 out of scope: cholangio, bladder, melanoma and the pooled other groups: fraction answered "
    "(95% CI) at BOTH thresholds (TCGA-frozen and the A5 label-free MET500 80% threshold) and "
    "which class they are assigned"),
    ("A9 liver-gene ablation: RNA-only model refit on all TCGA without the liver genes (same "
    "recipe; combined = its late fusion with DNA). Top-1 on in-scope liver biopsies with vs "
    "without (paired bootstrap CI); control: in-scope non-liver biopsies; also mean top-class "
    "probability. Threshold-free"),
    "A10 paired difference combined - RNA-only on MET500 paired in-scope patients",
]


def _repo_rel(p) -> str:
    return str(p.resolve().relative_to(paths.REPO_ROOT.resolve()))


def run() -> None:
    sel = json.loads(SELECTION_FILE.read_text())
    if tuple(sel["classes"]) != CLASSES:
        raise ValueError("class order changed since day 7")
    meta, rna_all, dna_raw = load_tables()
    genes = floor_filtered_genes(rna_all, meta)
    if sha256_list(genes) != sel["rna_genes"]["sha256"]:
        raise ValueError("RNA input genes differ from day 7")
    drivers = read_driver_genes()
    liver = set(read_gene_list(LIVER_GENES_FILE))
    genes_no_liver = [g for g in genes if g not in liver]
    dna_all = dna_features(dna_raw, meta, drivers)

    tcga = meta[meta["cohort"] == "tcga"].sort_values("sample_id")
    r_ids = tcga.loc[tcga["has_rna"], "sample_id"].to_numpy()
    d_ids = tcga.loc[tcga["dna_measured"], "sample_id"].to_numpy()
    y_r = label_index(tcga.set_index("sample_id").loc[r_ids, "label"])
    y_d = label_index(tcga.set_index("sample_id").loc[d_ids, "label"])

    x_r = rna_all.loc[r_ids, genes]
    del rna_all
    bundles = {
        "rna": fit_modality("rna", x_r, y_r, C=sel["rna"]["C"], n_genes=sel["rna"]["n_genes"],
                            rank=True, seed=sel["rna"]["seed"]),
        "rna_no_liver": fit_modality("rna_no_liver", x_r[genes_no_liver], y_r, C=sel["rna"]["C"],
                                     n_genes=sel["rna"]["n_genes"], rank=True,
                                     seed=sel["rna"]["seed"]),
        "dna": fit_modality("dna", dna_all.loc[d_ids], y_d, C=sel["dna"]["C"],
                            n_genes=sel["dna"]["n_genes"], rank=False, seed=sel["dna"]["seed"]),
    }
    MODELS_DIR.mkdir(parents=True, exist_ok=True)
    tmb = dna_raw.loc[d_ids, TMB].astype(float)
    facts = {"written_at": datetime.now(UTC).isoformat(timespec="seconds"),
             "classes": list(CLASSES), "models": {},
             "tcga_tmb_log10": {"mean": float(tmb.mean()), "sd": float(tmb.std(ddof=0))}}
    for name, b in bundles.items():
        path = MODELS_DIR / MODEL_FILES[name]
        path.write_bytes(dump_bytes(b))
        back = load_model(path)  # round trip: the saved file reproduces the fitted model
        x = x_r[b.features] if name.startswith("rna") else dna_all.loc[d_ids]
        y = y_d if name == "dna" else y_r
        p_mem, p_disk = b.predict_proba(x), back.predict_proba(x)
        if not np.allclose(p_mem, p_disk):
            raise AssertionError(f"{name}: saved model does not reproduce predictions")
        m = b.model
        facts["models"][name] = {
            "file": MODEL_FILES[name], "sha256": sha256_file(path),
            "size_bytes": path.stat().st_size, "n_train": len(y),
            "C": m.C, "n_genes": m.n_genes, "rank": m.rank, "seed": m.seed,
            "temperature": m.temp_.temperature if m.temp_ else None,
            "n_input_features": len(b.features), "input_features_sha256": sha256_list(b.features),
            "selected_features_sha256": sha256_list([b.features[i] for i in m.genes_]),
            "train_top1_resubstitution": top_k_accuracy(y, p_mem, 1),
        }
        print(f"  {name}: {len(y)} training samples, {len(b.features)} inputs, "
              f"T={facts['models'][name]['temperature']:.3f}, {path.stat().st_size} bytes")
    (MODELS_DIR / "rna_input_genes.txt").write_text("\n".join(genes) + "\n")
    (MODELS_DIR / "rna_no_liver_input_genes.txt").write_text("\n".join(genes_no_liver) + "\n")
    (MODELS_DIR / "dna_features.txt").write_text("\n".join(bundles["dna"].features) + "\n")
    facts["files_sha256"] = {
        _repo_rel(MODELS_DIR / f): sha256_file(MODELS_DIR / f)
        for f in [*MODEL_FILES.values(), "rna_input_genes.txt", "rna_no_liver_input_genes.txt",
                  "dna_features.txt"]
    }
    MANIFEST.write_text(json.dumps(facts, indent=2) + "\n")
    copy = paths.processed_dir() / "origin_models"
    copy.mkdir(parents=True, exist_ok=True)
    for f in MODELS_DIR.iterdir():
        shutil.copy2(f, copy / f.name)
    print(f"  saved {MODELS_DIR} (+ copy in {copy})")


# ---------------------------------------------------------------- frozen.yaml


def _git(*args: str) -> str:
    return subprocess.run(["git", "-C", str(paths.REPO_ROOT), *args], capture_output=True,
                          text=True, check=True).stdout.strip()


def frozen_config(code_commit: str) -> dict:
    sel = json.loads(SELECTION_FILE.read_text())
    man = json.loads(MANIFEST.read_text())
    liver = read_gene_list(LIVER_GENES_FILE)
    files = dict(man["files_sha256"])
    files[_repo_rel(DRIVER_FILE)] = sha256_file(DRIVER_FILE)
    files[_repo_rel(LIVER_GENES_FILE)] = sha256_file(LIVER_GENES_FILE)
    files[_repo_rel(SELECTION_FILE)] = sha256_file(SELECTION_FILE)
    mods = man["models"]
    return {
        "frozen_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "code_commit": code_commit,
        "note": "Written by `te origin write-frozen` before any MET500 prediction. The commit "
                "that adds this file is the freeze; `te origin external` refuses to run unless "
                "it is pushed and nothing under " + ", ".join(GUARDED_PATHS) + " changed after it.",
        "classes_in_scope": list(IN_SCOPE),
        "label_index_order": list(CLASSES),
        "classes_out_of_scope": list(OUT_OF_SCOPE),
        "other_groups": "every other MET500 group: never trained; pooled secondary out-of-scope "
                        "check",
        "rna": {
            "input": "shared versioned Ensembl IDs (GENCODE v23), log2(FPKM + 0.001); MET500 "
                     "one run per patient, polyA preferred, else capture",
            "floor_rule": "drop genes at the log2(0.001) floor in > 95% of samples in either "
                          "cohort (TCGA in-scope training samples; all MET500 samples with RNA); "
                          "label-free",
            "n_input_genes": mods["rna"]["n_input_features"],
            "input_genes_file": "models/origin/rna_input_genes.txt",
            "input_genes_sha256": mods["rna"]["input_features_sha256"],
            "rank": "per-sample average rank / number of input genes "
                    "(evaluate.rank_within_sample), applied inside the model",
            "n_genes": mods["rna"]["n_genes"],
            "gene_selection": "top variance of ranked values on TCGA training samples",
            "selected_genes_sha256": mods["rna"]["selected_features_sha256"],
        },
        "dna": {
            "driver_list": _repo_rel(DRIVER_FILE),
            "driver_list_sha256": sha256_file(DRIVER_FILE),
            "n_drivers": len(read_driver_genes()),
            "variant_classes": sorted(NONSILENT),
            "features_file": "models/origin/dna_features.txt",
            "features_sha256": mods["dna"]["input_features_sha256"],
            "tmb": "tmb_log10 = log10(1 + non-silent coding calls); z-scored within each cohort "
                   "over all DNA-measured samples of that cohort (TCGA in-scope training; all "
                   "MET500 patients); label-free",
            "tcga_tmb_log10": man["tcga_tmb_log10"],
            "missing": "unmeasured DNA has no row: no DNA prediction (never filled with 0)",
        },
        "model": {
            "estimator": "evaluate.OriginModel: standardize -> multinomial logistic regression "
                         "(lbfgs, max_iter 5000) -> temperature scaling on a stratified 20% "
                         "inner hold-out",
            "rna": {k: mods["rna"][k] for k in ("C", "n_genes", "rank", "seed", "temperature",
                                                 "n_train", "file", "sha256")},
            "dna": {k: mods["dna"][k] for k in ("C", "n_genes", "rank", "seed", "temperature",
                                                 "n_train", "file", "sha256")},
            "rna_no_liver": {k: mods["rna_no_liver"][k] for k in
                             ("C", "n_genes", "rank", "seed", "temperature", "n_train", "file",
                              "sha256")},
            "combined": "late fusion: geometric mean of calibrated RNA and DNA probabilities, "
                        "renormalized (evaluate.combine_late); RNA only if DNA missing, DNA only "
                        "if RNA missing",
            "primary": sel["primary_model"],
            "selection": "nested 5x3 patient-level CV on TCGA (lowest log loss); "
                         "reports/origin_tcga.md",
            "models_dir": "models/origin",
        },
        "deferral": {
            "rule": "defer when the top-class probability < threshold; answer otherwise",
            "target_coverage_tcga": sel["target_coverage"],
            "thresholds": {k: float(v) for k, v in sel["thresholds"].items()},
            "basis": sel["threshold_basis"],
            "primary_model": sel["primary_model"],
        },
        "analyses": ANALYSES,
        "exploratory_rule": "anything in the MET500 report that is not in `analyses` is "
                            "labelled EXPLORATORY",
        "liver_genes": {
            "file": _repo_rel(LIVER_GENES_FILE),
            "sha256": sha256_file(LIVER_GENES_FILE),
            "n": len(liver),
            "rule": "median log2 FPKM >= 3 in TCGA LIHC adjacent-normal liver and >= 3 above the "
                    "highest median of every other TCGA normal tissue with >= 10 samples (CHOL "
                    "excluded); TCGA only",
            "ablation": "analysis A9 with model rna_no_liver",
        },
        "files_sha256": files,
    }


def write_frozen() -> None:
    dirty = _git("status", "--porcelain", "--untracked-files=all", "--",
                 *[p for p in GUARDED_PATHS if (paths.REPO_ROOT / p).exists()])
    if dirty:
        raise SystemExit("commit the code and models first; uncommitted under frozen paths:\n"
                         + dirty)
    code_commit = _git("rev-parse", "HEAD")
    config = frozen_config(code_commit)
    FROZEN_PATH.write_text(
        "# Tissue-of-origin freeze. Do not edit: commit and push this file alone.\n"
        + yaml.safe_dump(config, sort_keys=False, width=100))
    print(f"  wrote {FROZEN_PATH} (code_commit {code_commit})")
