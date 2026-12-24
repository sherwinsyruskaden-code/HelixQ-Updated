"""Environment report for provenance and debugging.

Collects interpreter, platform, selected package versions, external tool versions, the git
commit of the working tree and (only if PyTorch is installed) CUDA visibility. It never
imports heavy packages unless they are already installed, and never downloads anything.
"""

from __future__ import annotations

import importlib.util
import platform
import shutil
import subprocess
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any

#: Distribution names reported when present. Absent packages are reported as ``None``.
TRACKED_PACKAGES: tuple[str, ...] = (
    "affinitylens",
    "pydantic",
    "pyyaml",
    "numpy",
    "scipy",
    "pandas",
    "pyarrow",
    "scikit-learn",
    "xgboost",
    "rdkit",
    "mlflow",
    "torch",
    "pytest",
    "ruff",
)


def package_version(name: str) -> str | None:
    """Installed version of a distribution, or ``None`` if it is not installed."""
    try:
        return version(name)
    except PackageNotFoundError:
        return None


def _run(cmd: list[str], cwd: Path | None = None, timeout: float = 10.0) -> str | None:
    try:
        proc = subprocess.run(  # fixed argv, never a shell
            cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout, check=False
        )
    except (OSError, subprocess.SubprocessError):
        return None
    out = (proc.stdout or proc.stderr).strip()
    return out if proc.returncode == 0 and out else None


def git_commit(cwd: Path | None = None) -> dict[str, Any]:
    """Current commit and whether the working tree has uncommitted changes."""
    sha = _run(["git", "rev-parse", "HEAD"], cwd)
    if sha is None:
        return {"sha": None, "dirty": None}
    status = _run(["git", "status", "--porcelain"], cwd)
    return {"sha": sha, "dirty": bool(status)}


def external_tool_version(binary: str, args: list[str]) -> dict[str, Any]:
    path = shutil.which(binary)
    if path is None:
        return {"path": None, "version": None}
    return {"path": path, "version": _run([path, *args])}


def cuda_info() -> dict[str, Any]:
    """CUDA visibility via PyTorch if (and only if) PyTorch is installed."""
    if importlib.util.find_spec("torch") is None:
        return {"torch_installed": False}
    import torch  # local import: heavy, optional

    info: dict[str, Any] = {
        "torch_installed": True,
        "torch_version": torch.__version__,
        "cuda_runtime": torch.version.cuda,
        "cuda_available": bool(torch.cuda.is_available()),
    }
    if info["cuda_available"]:
        props = torch.cuda.get_device_properties(0)
        info["device_name"] = props.name
        info["device_total_memory_mib"] = round(props.total_memory / 2**20)
    return info


def collect_environment(repo_root: Path | None = None) -> dict[str, Any]:
    return {
        "python": {
            "version": platform.python_version(),
            "implementation": platform.python_implementation(),
            "executable": sys.executable,
        },
        "platform": {
            "system": platform.system(),
            "release": platform.release(),
            "machine": platform.machine(),
        },
        "packages": {name: package_version(name) for name in TRACKED_PACKAGES},
        "tools": {"mmseqs": external_tool_version("mmseqs", ["version"])},
        "cuda": cuda_info(),
        "git": git_commit(repo_root),
    }
