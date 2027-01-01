# CUDA and device management (v2)

Everything below was measured on one machine: HP OMEN 16, Ryzen 7 7840HS, RTX 4060 Laptop GPU
(8 GB VRAM), WSL2 Ubuntu 24.04, PyTorch 2.16.0+cu132 (CUDA runtime 13.2). Raw numbers:
`reports/v2/device_benchmark.json`, produced by `scripts/benchmark_device.py`.

## Audit result

| Check | Finding |
|---|---|
| `nvidia-smi` | RTX 4060 Laptop GPU, 8,188 MiB, idle ~50 C |
| `torch.cuda.is_available()` | `True`; a real kernel runs on it (`device.cuda_usable()`) |
| Existing checkpoints load on CUDA | Yes; CPU and CUDA predictions agree within 0.1 pKd (`test_cpu_and_cuda_predictions_agree`) |
| ESM-2 on GPU | Yes, fp16 on CUDA, 83 MiB (35M) and 307 MiB (150M) peak |
| Did v1 training use CUDA? | It chose CUDA implicitly via `torch.cuda.is_available()` and would have fallen back to CPU with no message. v2 reports and logs the device |

## What uses the GPU

| Operation | Device |
|---|---|
| Two-tower / MLP training and inference (bf16 autocast) | CUDA when available |
| Frozen ESM-2 embeddings (fp16) | CUDA when available |
| Occlusion explanations (re-scoring many variants) | CUDA when available |
| RDKit featurisation, XGBoost/ridge, HiGHS MILP, annealers, simulated quantum annealing | CPU always |

## `affinitylens.device`

* `resolve(pref)` returns a `DeviceReport` (requested, resolved, `fell_back`, GPU name, VRAM, note).
  `pref` is `auto`, `cuda` or `cpu`; the default comes from `AFFINITYLENS_DEVICE` or the app sidebar.
* A CUDA request that cannot be met falls back to CPU **with a warning and `fell_back=True`**;
  `strict=True` raises `DeviceError` instead.
* `cuda_usable()` runs a one-element kernel, so a visible-but-broken driver is not reported as working.
* `safe_batch_size`, `require_vram`, `release`, `measure` (time + peak VRAM), `gpu_telemetry`
  (temperature, utilisation, power, throttle mask) and `wait_until_cool` (pacing only).
* One ESM encoder is resident at a time; a device change releases the previous one.
* Nothing changes clocks, fans or power limits. `scripts/seed_study.py` waits for the GPU to cool
  below 80 C between sequential seeds.

## Measured CPU vs CUDA

Sequential runs, medians of repeated timings after untimed warm-up. Inputs: 12 real Davis kinase
sequences (13,798 residues); the Davis cold-drug fold-0 two-tower checkpoint on synthetic standardised
inputs of the real dimension (speed does not depend on values); 60 AdamW steps at batch 512 on synthetic
data (speed only, no accuracy claim).

| Workload | CPU (s) | CUDA (s) | Speedup | Peak VRAM |
|---|---|---|---|---|
| ESM-2 35M, 12 sequences | 12.71 | 0.385 | 33x | 84 MiB |
| ESM-2 150M, 12 sequences | 41.31 | 0.711 | 58x | 307 MiB |
| Two-tower inference, 200,000 rows, batch 8192 (incl. host-device copies) | 2.78 | 0.201 | 13.9x | 391 MiB |
| Two-tower training, 60 steps, batch 512 | 2.26 | 0.290 | 7.8x | 343 MiB |

The CPU timings vary run to run (inference min 1.76 s, max 3.80 s), so the speedups are indicative,
not exact. They apply to these workloads only; small single predictions are dominated by model load.

## Thermals

GPU temperature at the end of each CUDA stage: 74 C (ESM 35M), 84 C (ESM 150M, software thermal
slowdown flag `0x20` set), 64 C (inference), 61 C (training). The 84 C reading followed a long CPU
stage that heats the shared laptop chassis. The VRAM used is small (under 400 MiB), so the limit here
is thermal, not memory. Earlier KIBA seed training reached 87-89 C. Keep jobs sequential and short;
use `AFFINITYLENS_DEVICE=cpu` to avoid the GPU entirely.
