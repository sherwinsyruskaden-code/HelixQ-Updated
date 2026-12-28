from __future__ import annotations

import pytest

torch = pytest.importorskip("torch")

from affinitylens import device as dv  # noqa: E402


def test_cpu_is_always_resolvable() -> None:
    rep = dv.resolve("cpu")
    assert rep.resolved == "cpu"
    assert not rep.fell_back
    assert not rep.accelerated


def test_invalid_preference_rejected() -> None:
    with pytest.raises(ValueError, match="device must be one of"):
        dv.resolve("tpu")
    with pytest.raises(ValueError, match="device must be one of"):
        dv.set_default("tpu")


def test_cuda_request_reports_fallback_or_succeeds() -> None:
    rep = dv.resolve("cuda")
    if rep.cuda_available:
        assert rep.resolved == "cuda"
        assert not rep.fell_back
        assert rep.gpu_name
    else:
        assert rep.resolved == "cpu"
        assert rep.fell_back
        with pytest.raises(dv.DeviceError):
            dv.resolve("cuda", strict=True)


def test_auto_matches_availability() -> None:
    rep = dv.resolve("auto")
    assert (rep.resolved == "cuda") == rep.cuda_available
    assert not rep.fell_back


def test_default_roundtrip() -> None:
    before = dv.get_default()
    try:
        dv.set_default("cpu")
        assert dv.get_device().type == "cpu"
    finally:
        dv.set_default(before)


def test_autocast_noop_on_cpu() -> None:
    with dv.autocast("cpu"):
        out = torch.ones(2) @ torch.ones(2)
    assert out.dtype == torch.float32


def test_safe_batch_size_cpu_uses_upper() -> None:
    assert dv.safe_batch_size(10**9, upper=77, device=torch.device("cpu")) == 77


def test_require_vram_cpu_is_noop() -> None:
    dv.require_vram(10**9, torch.device("cpu"))


def test_measure_records_time() -> None:
    with dv.measure("cpu") as t:
        sum(range(1000))
    assert t.seconds > 0
    assert t.peak_vram_mib is None


def test_telemetry_shape_or_none() -> None:
    t = dv.gpu_telemetry()
    assert t is None or {"temperature_c", "memory_total_mib", "throttle_mask"} <= set(t)


@pytest.mark.skipif(not torch.cuda.is_available(), reason="needs CUDA")
def test_cuda_actually_executes_and_allocates() -> None:
    assert dv.cuda_usable()
    with dv.measure("cuda") as t:
        x = torch.randn(2048, 2048, device="cuda")
        (x @ x).sum().item()
    assert t.peak_vram_mib is not None
    assert t.peak_vram_mib > 10
    assert dv.safe_batch_size(1 << 20, upper=64, device=torch.device("cuda")) >= 1
    with pytest.raises(dv.DeviceError):
        dv.require_vram(10**7, torch.device("cuda"))


def test_wait_until_cool_returns_true_without_a_sensor(monkeypatch) -> None:
    monkeypatch.setattr(dv, "gpu_telemetry", lambda: None)
    assert dv.wait_until_cool(10.0, timeout_s=0.1)


def test_wait_until_cool_times_out_when_hot(monkeypatch) -> None:
    monkeypatch.setattr(dv, "gpu_telemetry", lambda: {"temperature_c": 95.0})
    assert not dv.wait_until_cool(80.0, timeout_s=0.05, poll_s=0.01)


def test_wait_until_cool_passes_when_cool(monkeypatch) -> None:
    monkeypatch.setattr(dv, "gpu_telemetry", lambda: {"temperature_c": 55.0})
    assert dv.wait_until_cool(80.0, timeout_s=0.05)
