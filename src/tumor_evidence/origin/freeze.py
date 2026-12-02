"""Day-8 freeze guard: no MET500 prediction unless the frozen experiment is committed and pushed.

The external test is only credible if the model, features and deferral threshold were fixed
before anyone saw a MET500 prediction. `require_frozen()` checks that, mechanically:

1. configs/frozen.yaml exists and has every required key;
2. it is tracked by git with no uncommitted changes;
3. the commit that last touched it is on the remote (pushed), so its date can't be rewritten
   locally after the fact.

It returns that commit hash, which every MET500 report must print.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import yaml

from tumor_evidence import paths

FROZEN_PATH = paths.CONFIG_DIR / "frozen.yaml"
REQUIRED_KEYS = (
    "classes_in_scope",
    "classes_out_of_scope",
    "rna",           # gene set / count, rank transform, etc.
    "dna",           # driver gene list + pin, variant classes
    "model",         # estimator + hyperparameters per modality, fusion rule
    "deferral",      # target coverage on TCGA and the resulting confidence threshold
    "analyses",      # planned MET500 analyses, in order
    "liver_genes",   # ablation gene list (or its source + pin)
)


class NotFrozenError(RuntimeError):
    pass


def _git(repo: Path, *args: str) -> str:
    out = subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True,
                         check=False)
    if out.returncode != 0:
        raise NotFrozenError(f"git {' '.join(args)} failed: {out.stderr.strip()}")
    return out.stdout.strip()


def load_frozen(path: Path = FROZEN_PATH) -> dict:
    if not path.exists():
        raise NotFrozenError(f"{path} does not exist: freeze the experiment first (day 8)")
    config = yaml.safe_load(path.read_text()) or {}
    missing = [k for k in REQUIRED_KEYS if k not in config]
    if missing:
        raise NotFrozenError(f"{path} is missing required keys: {', '.join(missing)}")
    return config


def require_frozen(path: Path = FROZEN_PATH, repo: Path = paths.REPO_ROOT) -> str:
    """Return the commit hash that froze the experiment, or raise NotFrozenError."""
    load_frozen(path)
    rel = str(path.resolve().relative_to(repo.resolve()))
    if not _git(repo, "ls-files", rel):
        raise NotFrozenError(f"{rel} is not tracked by git: commit it")
    if _git(repo, "status", "--porcelain", "--", rel):
        raise NotFrozenError(f"{rel} has uncommitted changes: commit them (or revert)")
    commit = _git(repo, "log", "-1", "--format=%H", "--", rel)
    if not commit:
        raise NotFrozenError(f"{rel} has no commit")
    if not _git(repo, "branch", "-r", "--contains", commit):
        raise NotFrozenError(f"commit {commit[:10]} that froze {rel} is not pushed: git push")
    return commit
