import subprocess

import pytest
import yaml

from tumor_evidence.origin.freeze import REQUIRED_KEYS, NotFrozenError, require_frozen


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


def test_untracked_uncommitted_unpushed_then_ok(repo):
    path = write_frozen(repo)
    with pytest.raises(NotFrozenError, match="not tracked"):
        require_frozen(path, repo)
    git(repo, "add", "configs/frozen.yaml")
    git(repo, "commit", "-qm", "freeze")
    with pytest.raises(NotFrozenError, match="not pushed"):
        require_frozen(path, repo)
    git(repo, "push", "-q", "origin", "main")
    commit = require_frozen(path, repo)
    assert len(commit) == 40
    write_frozen(repo, model="changed after the freeze")
    with pytest.raises(NotFrozenError, match="uncommitted"):
        require_frozen(path, repo)
