"""Where things live on disk.

Data defaults to <repo>/data. On Brev keep the repo under /home/ubuntu/workspace, the only
location that survives an instance stop. Set TE_DATA_DIR to put data somewhere else.
"""

from __future__ import annotations

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_DIR = REPO_ROOT / "configs"
REPORTS_DIR = REPO_ROOT / "reports"


def data_dir() -> Path:
    return Path(os.environ.get("TE_DATA_DIR", REPO_ROOT / "data")).expanduser()


def raw_dir(study: str) -> Path:
    return data_dir() / "raw" / study


def processed_dir() -> Path:
    return data_dir() / "processed"
