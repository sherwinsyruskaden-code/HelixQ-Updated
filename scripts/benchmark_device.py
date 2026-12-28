"""CPU vs CUDA benchmark. Sequential, short, temperature-gated. Writes reports/v2/device_benchmark.json.

Workloads
  esm   : frozen ESM-2 35M / 150M embedding of real Davis kinase sequences (windowed, as in the pipeline).
  infer : trained two-tower checkpoint (Davis cold-drug fold 0), end-to-end numpy -> numpy, synthetic
          standardised inputs of the real dimensionality (speed does not depend on values).
  train : fixed number of optimiser steps of the same architecture on synthetic data (speed only; no
          accuracy is measured or claimed).
"""

from __future__ import annotations

import json
import platform
import statistics
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from affinitylens import device as dv
from affinitylens.features import esm
from affinitylens.models.neural import TwoTowerModel

ROOT = Path(__file__).resolve().parents[1]
MAX_TEMP_C = 78.0  # wait for the GPU to cool below this before each GPU stage
CKPT = ROOT / "runs/models/davis/twotower/cold_drug_fold0"


def cool_down() -> dict | None:
    if not dv.wait_until_cool(MAX_TEMP_C, timeout_s=300):
        raise SystemExit("GPU did not cool below the limit; aborting")
    return dv.gpu_telemetry()


def stat(xs: list[float]) -> dict:
    return {"median_s": statistics.median(xs), "min_s": min(xs), "max_s": max(xs), "n": len(xs)}


def bench_esm(kind: str, dev: str, seqs: list[str], repeats: int) -> dict:
    dv.set_default(dev)
    spec = esm.SPECS[kind]
    esm.esm2_embeddings(seqs[:1], spec)  # load + warm up (untimed)
    times = []
    peak = None
    for _ in range(repeats):
        with dv.measure(dv.get_device()) as t:
            esm.esm2_embeddings(seqs, spec)
        times.append(t.seconds)
        peak = max(peak or 0, t.peak_vram_mib or 0)
    res = stat(times) | {"n_sequences": len(seqs), "residues": sum(map(len, seqs))}
    res["peak_vram_mib"] = peak if dev == "cuda" else None
    res["sequences_per_s"] = len(seqs) / res["median_s"]
    return res


def bench_infer(dev: str, rows: int, batch: int, repeats: int) -> dict:
    dv.set_default(dev)
    model = TwoTowerModel.load(CKPT)
    device = next(model.net_.parameters()).device
    n_total = model.dims_[1]
    x = np.random.default_rng(0).standard_normal((rows, n_total)).astype(np.float32)

    def run() -> None:
        out = []
        with torch.no_grad():
            for s in range(0, rows, batch):
                xb = torch.from_numpy(x[s : s + batch]).to(device)
                out.append(model._forward(xb, device).cpu().numpy())
        np.concatenate(out)

    run()
    times, peak = [], 0.0
    for _ in range(repeats):
        with dv.measure(device) as t:
            run()
        times.append(t.seconds)
        peak = max(peak, t.peak_vram_mib or 0)
    res = stat(times) | {
        "rows": rows,
        "batch": batch,
        "rows_per_s": rows / statistics.median(times),
    }
    res["peak_vram_mib"] = peak if dev == "cuda" else None
    dv.release()
    return res


def bench_train(dev: str, steps: int, batch: int, repeats: int) -> dict:
    from affinitylens.models.neural import _Net

    dv.set_default(dev)
    device = dv.get_device()
    n_drug, n_total = 1241, 1662
    rng = np.random.default_rng(0)
    x = torch.from_numpy(rng.standard_normal((batch * 8, n_total)).astype(np.float32)).to(device)
    y = torch.from_numpy(rng.standard_normal(batch * 8).astype(np.float32)).to(device)

    def run() -> None:
        torch.manual_seed(0)
        net = _Net(n_drug, n_total, True, 512, 0.3).to(device).train()
        opt = torch.optim.AdamW(net.parameters(), lr=1e-3, weight_decay=1e-4)
        for i in range(steps):
            s = (i % 8) * batch
            with dv.autocast(device):
                pred = net(x[s : s + batch])
            loss = torch.mean((pred.float() - y[s : s + batch]) ** 2)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()
        if device.type == "cuda":
            torch.cuda.synchronize()

    run()
    times, peak = [], 0.0
    for _ in range(repeats):
        with dv.measure(device) as t:
            run()
        times.append(t.seconds)
        peak = max(peak, t.peak_vram_mib or 0)
    res = stat(times) | {
        "steps": steps,
        "batch": batch,
        "steps_per_s": steps / statistics.median(times),
    }
    res["peak_vram_mib"] = peak if dev == "cuda" else None
    dv.release()
    return res


def main() -> None:
    prot = pd.read_parquet(ROOT / "data/processed/davis/proteins.parquet")
    seqs = prot.sort_values("protein_id")["sequence"].tolist()[:12]
    report = {
        "hardware": {
            "machine": platform.platform(),
            "gpu": dv.resolve("auto").gpu_name,
            "torch": torch.__version__,
            "cuda_runtime": torch.version.cuda,
            "vram_total_mib": (dv.vram_mib() or (None, None))[1],
        },
        "protocol": "sequential; CPU stage first, each GPU stage starts below "
        f"{MAX_TEMP_C} C; medians of repeated timed runs after untimed warm-up",
        "telemetry": [],
        "results": {},
    }
    stages = [
        ("esm2_35m", lambda d: bench_esm("esm2_35m", d, seqs, 3)),
        ("esm2_150m", lambda d: bench_esm("esm2_150m", d, seqs, 3)),
        ("twotower_inference", lambda d: bench_infer(d, 200_000, 8192, 5)),
        ("twotower_training_steps", lambda d: bench_train(d, 60, 512, 3)),
    ]
    for name, fn in stages:
        report["results"][name] = {}
        for dev in ("cpu", "cuda"):
            if dev == "cuda":
                if not dv.cuda_usable():
                    report["results"][name]["cuda"] = "unavailable"
                    continue
                report["telemetry"].append({"before": f"{name}/cuda", **(cool_down() or {})})
            print(name, dev, flush=True)
            report["results"][name][dev] = fn(dev)
            if dev == "cuda":
                report["telemetry"].append({"after": f"{name}/cuda", **(dv.gpu_telemetry() or {})})
        r = report["results"][name]
        if isinstance(r.get("cuda"), dict):
            r["speedup_cuda_over_cpu"] = r["cpu"]["median_s"] / r["cuda"]["median_s"]
    out = ROOT / "reports/v2/device_benchmark.json"
    out.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report["results"], indent=1))
    sys.stdout.flush()


if __name__ == "__main__":
    main()
