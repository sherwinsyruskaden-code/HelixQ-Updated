"""IMPLEMENTED (v2): explicit, reported compute-device selection and VRAM guards.

Nothing here accelerates RDKit, SciPy/HiGHS or the annealers, which are CPU code. Only PyTorch
work (neural models, frozen ESM-2) can use CUDA. A request for CUDA that cannot be met falls back
to CPU *with a warning and a report flag*; ``strict=True`` raises instead.
"""

from __future__ import annotations

import gc
import logging
import os
import shutil
import subprocess
import time
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from typing import Any

import torch

log = logging.getLogger(__name__)

ENV_VAR = "AFFINITYLENS_DEVICE"
CHOICES = ("auto", "cuda", "cpu")
#: Fraction of *free* VRAM one batch plan may claim (headroom for driver and fragmentation).
VRAM_BUDGET_FRACTION = 0.6


class DeviceError(RuntimeError):
    """CUDA was demanded (``strict``) or memory is insufficient."""


@dataclass(frozen=True)
class DeviceReport:
    """What was asked for, what runs, and whether those differ."""

    requested: str
    resolved: str
    fell_back: bool
    cuda_available: bool
    gpu_name: str | None
    vram_total_mib: int | None
    vram_free_mib: int | None
    torch_version: str
    cuda_runtime: str | None
    note: str

    @property
    def accelerated(self) -> bool:
        return self.resolved == "cuda"

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


_default = os.environ.get(ENV_VAR, "auto").lower()


def set_default(preference: str) -> None:
    """Process-wide default used by models that are not given an explicit device."""
    global _default
    if preference not in CHOICES:
        raise ValueError(f"device must be one of {CHOICES}, got {preference!r}")
    _default = preference


def get_default() -> str:
    return _default if _default in CHOICES else "auto"


def cuda_usable() -> bool:
    """True when CUDA is visible *and* a tiny kernel really runs on it."""
    if not torch.cuda.is_available():
        return False
    try:
        torch.ones(1, device="cuda").add_(1).item()
    except Exception as exc:  # driver/runtime mismatch, OOM at init, ...
        log.warning("CUDA is visible but unusable: %s", exc)
        return False
    return True


def vram_mib() -> tuple[int, int] | None:
    """(free, total) MiB of the current device, or ``None`` without CUDA."""
    if not torch.cuda.is_available():
        return None
    free, total = torch.cuda.mem_get_info()
    return free // 2**20, total // 2**20


def resolve(preference: str | None = None, *, strict: bool = False) -> DeviceReport:
    """Decide the execution device and say why."""
    wanted = (preference or get_default()).lower()
    if wanted not in CHOICES:
        raise ValueError(f"device must be one of {CHOICES}, got {wanted!r}")
    ok = cuda_usable()
    mem = vram_mib() if ok else None
    name = torch.cuda.get_device_name(0) if ok else None
    fell_back = False
    if wanted == "cpu":
        resolved, note = "cpu", "CPU selected explicitly."
    elif ok:
        resolved, note = (
            "cuda",
            ("CUDA selected explicitly." if wanted == "cuda" else "auto: CUDA."),
        )
    elif wanted == "cuda":
        if strict:
            raise DeviceError("CUDA was requested but is not usable in this environment")
        resolved, fell_back = "cpu", True
        note = "CUDA was requested but is not usable; running on CPU."
        log.warning(note)
    else:
        resolved, note = "cpu", "auto: no usable CUDA, running on CPU."
    return DeviceReport(
        requested=wanted,
        resolved=resolved,
        fell_back=fell_back,
        cuda_available=ok,
        gpu_name=name,
        vram_total_mib=None if mem is None else mem[1],
        vram_free_mib=None if mem is None else mem[0],
        torch_version=torch.__version__,
        cuda_runtime=torch.version.cuda,
        note=note,
    )


def get_device(preference: str | None = None, *, strict: bool = False) -> torch.device:
    return torch.device(resolve(preference, strict=strict).resolved)


def autocast(device: torch.device | str, *, enabled: bool = True):
    """bf16 autocast on CUDA (Ada supports it), a no-op on CPU."""
    kind = torch.device(device).type
    return torch.autocast(kind, dtype=torch.bfloat16, enabled=enabled and kind == "cuda")


def release() -> None:
    """Drop Python garbage and cached CUDA blocks (call after a model is discarded)."""
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()


def safe_batch_size(
    bytes_per_item: int, *, upper: int = 8192, lower: int = 1, device: torch.device | None = None
) -> int:
    """Largest batch whose estimated footprint fits the VRAM budget (CPU: ``upper``)."""
    dev = device or get_device()
    if dev.type != "cuda":
        return upper
    free, _ = torch.cuda.mem_get_info()
    return int(max(lower, min(upper, (free * VRAM_BUDGET_FRACTION) // max(1, bytes_per_item))))


def require_vram(needed_mib: int, device: torch.device | None = None) -> None:
    """Raise :class:`DeviceError` if a CUDA device lacks ``needed_mib`` free."""
    dev = device or get_device()
    if dev.type != "cuda":
        return
    free, _ = torch.cuda.mem_get_info()
    if free // 2**20 < needed_mib:
        raise DeviceError(f"need {needed_mib} MiB of VRAM, {free // 2**20} MiB free")


def gpu_telemetry() -> dict[str, Any] | None:
    """Instantaneous readings from ``nvidia-smi`` (temperature, utilisation, power, throttle)."""
    exe = shutil.which("nvidia-smi")
    if exe is None:
        return None
    query = (
        "temperature.gpu,utilization.gpu,memory.used,memory.total,"
        "power.draw,clocks_throttle_reasons.active"
    )
    try:
        out = (
            subprocess.run(
                [exe, f"--query-gpu={query}", "--format=csv,noheader,nounits"],
                capture_output=True,
                text=True,
                timeout=5,
                check=True,
            )
            .stdout.strip()
            .splitlines()[0]
        )
    except (subprocess.SubprocessError, OSError, IndexError):
        return None
    t, util, used, total, power, throttle = (v.strip() for v in out.split(","))

    def num(v: str) -> float | None:
        try:
            return float(v)
        except ValueError:
            return None

    return {
        "temperature_c": num(t),
        "utilisation_pct": num(util),
        "memory_used_mib": num(used),
        "memory_total_mib": num(total),
        "power_w": num(power),
        "throttle_mask": throttle,
    }


@dataclass
class Timing:
    seconds: float = 0.0
    peak_vram_mib: float | None = None


@contextmanager
def measure(device: torch.device | str) -> Iterator[Timing]:
    """Wall-clock time (with CUDA sync) and peak allocated VRAM of a block."""
    dev = torch.device(device)
    cuda = dev.type == "cuda"
    if cuda:
        torch.cuda.synchronize()
        torch.cuda.reset_peak_memory_stats()
    t = Timing()
    start = time.perf_counter()
    try:
        yield t
    finally:
        if cuda:
            torch.cuda.synchronize()
            t.peak_vram_mib = torch.cuda.max_memory_allocated() / 2**20
        t.seconds = time.perf_counter() - start


def timed_repeats(
    fn: Callable[[], Any], device: torch.device | str, *, repeats: int = 5, warmup: int = 2
) -> list[float]:
    """Seconds per call after ``warmup`` untimed calls."""
    for _ in range(warmup):
        fn()
    out = []
    for _ in range(repeats):
        with measure(device) as t:
            fn()
        out.append(t.seconds)
    return out


def wait_until_cool(limit_c: float = 78.0, timeout_s: float = 600.0, poll_s: float = 5.0) -> bool:
    """Block until the GPU is below ``limit_c``; ``True`` if it is (or no sensor is readable).

    A pacing aid between sequential jobs. It never touches clocks, fans or power limits.
    """
    deadline = time.monotonic() + timeout_s
    while True:
        reading = gpu_telemetry()
        if reading is None or reading["temperature_c"] is None:
            return True
        if reading["temperature_c"] < limit_c:
            return True
        if time.monotonic() >= deadline:
            log.warning("GPU still at %.0f C after %.0f s", reading["temperature_c"], timeout_s)
            return False
        time.sleep(poll_s)
