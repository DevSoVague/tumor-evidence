import subprocess

import pytest
import yaml

from tumor_evidence.origin.freeze import (
    REQUIRED_KEYS,
    NotFrozenError,
    file_sha256,
    require_frozen,
)


def git(cwd, *args):
    subprocess.run(["git", "-C", str(cwd), *args], check=True, capture_output=True,
                   env={"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
                        "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
                        "PATH": "/usr/bin:/bin:/opt/homebrew/bin:/usr/local/bin"})


@pytest.fixture
def repo(tmp_path):
    remote = tmp_path / "remote.git"
    work = tmp_path / "work"
    git(tmp_path, "init", "-q", "--bare", str(remote))
    git(tmp_path, "init", "-q", "-b", "main", str(work))
    git(work, "remote", "add", "origin", str(remote))
    (work / "configs").mkdir()
    return work


def write_frozen(repo, **override):
    config = {k: "x" for k in REQUIRED_KEYS} | override
    config.setdefault("code_commit", "x")
    path = repo / "configs" / "frozen.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def test_missing_file(repo):
    with pytest.raises(NotFrozenError, match="does not exist"):
        require_frozen(repo / "configs" / "frozen.yaml", repo)


def test_missing_keys(repo):
    path = repo / "configs" / "frozen.yaml"
    path.write_text("classes_in_scope: [a]\n")
    with pytest.raises(NotFrozenError, match="missing required keys"):
        require_frozen(path, repo)


def code_commit(repo):
    """Commit code + a model file; return (commit hash, files_sha256)."""
    src = repo / "src" / "tumor_evidence" / "origin"
    src.mkdir(parents=True)
    (src / "model.py").write_text("THRESHOLD = 0.5\n")
    (repo / "models").mkdir()
    (repo / "models" / "m.bin").write_bytes(b"weights")
    (repo / "app.py").write_text("ui\n")
    git(repo, "add", ".")
    git(repo, "commit", "-qm", "code")
    head = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True,
                          text=True, check=True).stdout.strip()
    return head, {"models/m.bin": file_sha256(repo / "models" / "m.bin")}


def freeze(repo, **override):
    commit, files = code_commit(repo)
    path = write_frozen(repo, code_commit=commit, files_sha256=files, **override)
    git(repo, "add", "configs/frozen.yaml")
    git(repo, "commit", "-qm", "freeze")
    git(repo, "push", "-q", "origin", "main")
    return path


def test_code_changed_after_freeze_is_refused(repo):
    path = freeze(repo)
    assert len(require_frozen(path, repo)) == 40
    (repo / "app.py").write_text("ui v2\n")  # outside the frozen paths: allowed
    git(repo, "commit", "-qam", "app")
    require_frozen(path, repo)
    model = repo / "src" / "tumor_evidence" / "origin" / "model.py"
    model.write_text("THRESHOLD = 0.4\n")
    with pytest.raises(NotFrozenError, match="uncommitted or untracked"):
        require_frozen(path, repo)
    git(repo, "commit", "-qam", "tune after freeze")
    with pytest.raises(NotFrozenError, match="changed after the freeze"):
        require_frozen(path, repo)


def test_untracked_file_in_frozen_path_is_refused(repo):
    path = freeze(repo)
    (repo / "configs" / "extra.yaml").write_text("a: 1\n")
    with pytest.raises(NotFrozenError, match="untracked"):
        require_frozen(path, repo)


def test_model_hash_mismatch_is_refused(repo):
    commit, _files = code_commit(repo)
    path = write_frozen(repo, code_commit=commit,
                        files_sha256={"models/m.bin": "0" * 64})
    git(repo, "add", "configs/frozen.yaml")
    git(repo, "commit", "-qm", "freeze")
    git(repo, "push", "-q", "origin", "main")
    with pytest.raises(NotFrozenError, match="does not match its sha256"):
        require_frozen(path, repo)


def test_code_commit_must_differ_only_by_frozen_yaml(repo):
    commit, files = code_commit(repo)
    (repo / "models" / "m.bin").write_bytes(b"other weights")
    files = {"models/m.bin": file_sha256(repo / "models" / "m.bin")}
    path = write_frozen(repo, code_commit=commit, files_sha256=files)
    git(repo, "add", ".")
    git(repo, "commit", "-qm", "freeze with a model changed since code_commit")
    git(repo, "push", "-q", "origin", "main")
    with pytest.raises(NotFrozenError, match="between code_commit and the freeze commit"):
        require_frozen(path, repo)


def test_unknown_code_commit_is_refused(repo):
    _, files = code_commit(repo)
    path = write_frozen(repo, code_commit="deadbeef", files_sha256=files)
    git(repo, "add", ".")
    git(repo, "commit", "-qm", "freeze")
    git(repo, "push", "-q", "origin", "main")
    with pytest.raises(NotFrozenError, match="not a commit"):
        require_frozen(path, repo)


def test_untracked_uncommitted_unpushed_then_ok(repo):
    commit, files = code_commit(repo)
    path = write_frozen(repo, code_commit=commit, files_sha256=files)
    with pytest.raises(NotFrozenError, match="not tracked"):
        require_frozen(path, repo)
    git(repo, "add", "configs/frozen.yaml")
    git(repo, "commit", "-qm", "freeze")
    with pytest.raises(NotFrozenError, match="not pushed"):
        require_frozen(path, repo)
    git(repo, "push", "-q", "origin", "main")
    commit = require_frozen(path, repo)
    assert len(commit) == 40
    write_frozen(repo, model="changed after the freeze", code_commit=commit, files_sha256=files)
    with pytest.raises(NotFrozenError, match="uncommitted"):
        require_frozen(path, repo)
