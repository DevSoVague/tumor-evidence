"""Optional GPU acceleration for pandas and scikit-learn code.

On a Brev GPU instance with the `gpu` extra installed, `enable()` switches on RAPIDS'
zero-code-change modes: cudf.pandas (pandas on the GPU) and cuml.accel (scikit-learn on
the GPU). Both fall back to the CPU for anything they don't support, so the same code runs
unchanged on a laptop.

`enable()` must run before pandas or scikit-learn is imported. The CLI calls it first.
Control it with TE_ACCEL / --accel: auto (default: on when a GPU and RAPIDS are present),
on (fail loudly if it can't start), off.
"""

from __future__ import annotations

import importlib
import importlib.util
import shutil
import subprocess
import sys
from dataclasses import dataclass, field

MODES = ("auto", "on", "off")


@dataclass
class AccelStatus:
    mode: str
    gpu: str | None
    cudf_pandas: bool = False
    cuml_accel: bool = False
    notes: list[str] = field(default_factory=list)

    @property
    def active(self) -> bool:
        return self.cudf_pandas or self.cuml_accel


def gpu_name() -> str | None:
    """Name of the first NVIDIA GPU, or None if there isn't one."""
    exe = shutil.which("nvidia-smi")
    if exe is None:
        return None
    try:
        out = subprocess.run(
            [exe, "--query-gpu=name", "--format=csv,noheader"],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    names = [line.strip() for line in out.stdout.splitlines() if line.strip()]
    return names[0] if out.returncode == 0 and names else None


def enable(mode: str = "auto") -> AccelStatus:
    if mode not in MODES:
        raise ValueError(f"accel mode must be one of {MODES}, got {mode!r}")
    status = AccelStatus(mode=mode, gpu=gpu_name() if mode != "off" else None)
    if mode == "off":
        return status
    if status.gpu is None:
        if mode == "on":
            raise RuntimeError("--accel on, but nvidia-smi found no GPU.")
        return status

    for name in ("pandas", "sklearn"):
        if name in sys.modules:
            status.notes.append(f"{name} was imported before enable(); it may stay on the CPU.")

    status.cudf_pandas = _install(status, "cudf.pandas")
    status.cuml_accel = _install(status, "cuml.accel")
    if mode == "on" and not (status.cudf_pandas and status.cuml_accel):
        raise RuntimeError("--accel on, but RAPIDS did not start: " + "; ".join(status.notes))
    return status


def _install(status: AccelStatus, module: str) -> bool:
    if importlib.util.find_spec(module.split(".")[0]) is None:
        status.notes.append(f"{module}: not installed (on the GPU box: `uv sync --locked --extra gpu`).")
        return False
    try:
        importlib.import_module(module).install()
    except Exception as exc:  # noqa: BLE001 - RAPIDS raises many CUDA/driver error types
        status.notes.append(f"{module}: failed to start ({type(exc).__name__}: {exc})")
        return False
    return True
