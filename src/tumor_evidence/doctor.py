"""`te doctor`: is this machine ready? GPU, RAPIDS, data location, downloaded studies."""

from __future__ import annotations

import platform
import shutil
import subprocess
import sys
from importlib import metadata

from tumor_evidence import paths
from tumor_evidence.accel import AccelStatus
from tumor_evidence.fetch import load_config

BREV_WORKSPACE = "/home/ubuntu/workspace"


def run(status: AccelStatus) -> int:
    print(f"python      {sys.version.split()[0]}  ({sys.executable})")
    print(f"platform    {platform.system()} {platform.machine()}")
    print(f"GPU         {status.gpu or 'none, running on CPU'}")
    if status.gpu:
        print(f"driver      {_driver_info()}")
    print(f"RAPIDS      {_rapids_versions()}")
    state = "on" if status.active else "off"
    parts = [f"cudf.pandas={'on' if status.cudf_pandas else 'off'}",
             f"cuml.accel={'on' if status.cuml_accel else 'off'}"]
    print(f"accel       {state} (mode={status.mode}; {', '.join(parts)})")
    for note in status.notes:
        print(f"            - {note}")

    data = paths.data_dir().resolve()
    print(f"data dir    {data}")
    if str(paths.REPO_ROOT).startswith("/home/") and not str(data).startswith(BREV_WORKSPACE):
        print(f"            ! outside {BREV_WORKSPACE}: lost when the Brev instance stops")

    config = load_config()
    sources = {
        **{k: (v, v["files"]) for k, v in config["studies"].items()},
        **{k: (v, [f["name"] for f in v["files"]]) for k, v in config.get("downloads", {}).items()},
    }
    for name, (spec, files) in sources.items():
        raw = paths.raw_dir(name)
        have = sum((raw / f).exists() for f in files)
        hint = "" if have == len(files) else f"   -> te fetch {name}"
        project = spec.get("project", "her2")
        print(f"source      [{project}] {name}: {have}/{len(files)} files{hint}")
    return 0


def _driver_info() -> str:
    exe = shutil.which("nvidia-smi")
    try:
        out = subprocess.run(
            [exe, "--query-gpu=driver_version,memory.total", "--format=csv,noheader"],
            capture_output=True, text=True, timeout=15, check=False,
        )
        return out.stdout.strip().splitlines()[0]
    except (OSError, IndexError, subprocess.TimeoutExpired, TypeError):
        return "unknown"


def _rapids_versions() -> str:
    found = []
    for dist in ("cudf-cu12", "cuml-cu12", "cudf-cu13", "cuml-cu13"):
        try:
            found.append(f"{dist} {metadata.version(dist)}")
        except metadata.PackageNotFoundError:
            pass
    return ", ".join(found) or "not installed (CPU only; GPU box: `uv sync --locked --extra gpu`)"
