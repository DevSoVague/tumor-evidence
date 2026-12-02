"""Day-8 freeze guard: no MET500 prediction unless the frozen experiment is committed and pushed.

The external test is only credible if the model, features and deferral threshold were fixed
before anyone saw a MET500 prediction. `require_frozen()` checks that, mechanically:

1. configs/frozen.yaml exists and has every required key;
2. it is tracked by git with no uncommitted changes;
3. the commit that last touched it is on the remote (pushed), so its date can't be rewritten
   locally after the fact;
4. the freeze covers CODE, not only the config: nothing under GUARDED_PATHS (origin code,
   configs, fitted models, dependency pins) has uncommitted changes or changed between the
   freeze commit and HEAD; `code_commit` in frozen.yaml is an ancestor of the freeze commit
   and differs from it under GUARDED_PATHS only in configs/frozen.yaml;
5. every file listed under `files_sha256` in frozen.yaml (models, gene lists) has that hash.

It returns the freeze commit hash, which every MET500 report must print (with code_commit).
"""

from __future__ import annotations

import hashlib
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
    "code_commit",   # commit whose code + models are frozen (frozen.yaml is added after it)
    "files_sha256",  # {repo-relative path: sha256} for models, gene lists, pinned inputs
)
# Everything that produces a MET500 prediction. app/, docs/ and reports/ may change later.
GUARDED_PATHS = ("src/tumor_evidence/origin", "configs", "models", "pyproject.toml", "uv.lock")


class NotFrozenError(RuntimeError):
    pass


def _git(repo: Path, *args: str, ok_codes: tuple[int, ...] = (0,)) -> str:
    out = subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True,
                         check=False)
    if out.returncode not in ok_codes:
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
    config = load_frozen(path)
    check_code(repo, commit, str(config["code_commit"]), rel)
    check_hashes(repo, config["files_sha256"])
    return commit


def _guarded(repo: Path) -> list[str]:
    return [p for p in GUARDED_PATHS if (repo / p).exists()]


def check_code(repo: Path, freeze_commit: str, code_commit: str, frozen_rel: str) -> None:
    """Refuse if prediction code changed after the freeze, or code_commit does not match."""
    guarded = _guarded(repo)
    dirty = _git(repo, "status", "--porcelain", "--untracked-files=all", "--", *guarded)
    if dirty:
        raise NotFrozenError("uncommitted or untracked changes under frozen paths:\n" + dirty)
    changed = _git(repo, "diff", "--name-only", freeze_commit, "HEAD", "--", *guarded)
    if changed:
        raise NotFrozenError("frozen paths changed after the freeze commit "
                             f"{freeze_commit[:10]}:\n{changed}")
    try:
        full = _git(repo, "rev-parse", "--verify", f"{code_commit}^{{commit}}")
    except NotFrozenError as err:
        raise NotFrozenError(f"code_commit {code_commit!r} is not a commit here") from err
    out = subprocess.run(["git", "-C", str(repo), "merge-base", "--is-ancestor", full,
                          freeze_commit], capture_output=True, check=False)
    if out.returncode != 0:
        raise NotFrozenError(f"code_commit {full[:10]} is not an ancestor of the freeze commit")
    between = set(_git(repo, "diff", "--name-only", full, freeze_commit, "--", *guarded).split())
    if between - {frozen_rel}:
        raise NotFrozenError("frozen paths changed between code_commit and the freeze commit: "
                             + ", ".join(sorted(between - {frozen_rel})))


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def check_hashes(repo: Path, files: dict) -> None:
    if not isinstance(files, dict) or not files:
        raise NotFrozenError("files_sha256 must map repo-relative paths to sha256 hashes")
    for rel, expected in files.items():
        p = repo / rel
        if not p.exists():
            raise NotFrozenError(f"frozen file {rel} is missing")
        if file_sha256(p) != expected:
            raise NotFrozenError(f"frozen file {rel} does not match its sha256 in frozen.yaml")
