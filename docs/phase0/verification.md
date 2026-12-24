# Phase 0 verification log

What was actually run, and what it actually printed. Outputs are trimmed to the lines that carry
the result; nothing here is reconstructed from memory of what a command "should" print.

Date: 2026-12-24. Host and versions: [../ENVIRONMENT.md](../ENVIRONMENT.md).

## 1. WSL2 Ubuntu

Only `docker-desktop` distros existed. Installed Ubuntu and created a non-root user:

```bash
wsl --install -d Ubuntu-24.04 --no-launch     # from Windows
```

Then inside the distro: created user `dev`, wrote `/etc/wsl.conf` with `[user] default=dev`.

```
$ . /etc/os-release; echo "$PRETTY_NAME"; uname -r
Ubuntu 24.04.5 LTS
6.6.87.2-microsoft-standard-WSL2
```

## 2. micromamba

Downloaded from `micro.mamba.pm`, tarball sha256
`ac4e93e4e20c41525042e7c789efc6a3a615a954dfed52afebe83ddafe4199ad`.

```
$ micromamba --version
2.10.0
```

The first `micromamba create` hung with no CPU use. Diagnosis and the `OPENSSL_CONF` workaround
are in [../ENVIRONMENT.md](../ENVIRONMENT.md#micromamba-or-pip-hangs-while-downloading). The
root cause is a hypothesis, not a proven fact.

## 3. Conda environment

```bash
micromamba create -y -n affinitylens -f environment.yml
```

The first resolution pulled a **CUDA** xgboost build and several GB of NVIDIA libraries into the
base environment. `environment.yml` was changed to pin `xgboost =*=cpu*`, `py-xgboost =*=cpu*`,
`libxgboost =*=cpu*` and the environment was recreated.

## 4. Locks

```bash
bash scripts/lock.sh
```

Produced `locks/conda-linux-64.explicit.txt` (196 lines, URLs + md5),
`requirements/conda-constraints.txt`, `requirements/dev.lock` and `requirements/ml.lock`
(364 lines). `scripts/conda_constraints.py` initially crashed because `micromamba list --json`
returns an object, not a list; fixed to read `data["packages"]`.

## 5. Pip layer

```
$ micromamba run -n affinitylens pip install --require-hashes -r requirements/dev.lock
$ micromamba run -n affinitylens pip check
No broken requirements found.
```

## 6. Environment report

```
$ micromamba run -n affinitylens affinitylens env-report
python    3.11.18 (CPython)
platform  Linux 6.6.87.2-microsoft-standard-WSL2 x86_64
affinitylens          0.0.1
pydantic              2.14.4
pyyaml                6.0.5
numpy                 2.4.6
scipy                 1.17.1
pandas                3.1.2
pyarrow               26.0.1
scikit-learn          1.9.1
xgboost               3.4.2
rdkit                 2026.9.3
mlflow                3.19.0
torch                 2.16.0
pytest                9.2.0
ruff                  0.17.8
mmseqs                20.ae60e
cuda      available=True runtime=13.2
```

## 7. Lint and format

First run found 7 errors in 5 files and 2 files needing reformatting. All were fixed (long lines
split, `pytest.raises` given `match=`, a `match=` pattern made raw, an import block sorted,
`InvariantViolation` renamed to `InvariantViolationError` per N818).

```
$ micromamba run -n affinitylens ruff check .
All checks passed!
```

## 8. MLflow backend change

`test_mlflow_local_file_store_is_writable` failed: MLflow 3.19 put the **filesystem** tracking
backend into maintenance mode and now requires `MLFLOW_ALLOW_FILE_STORE=true` to use it. Rather
than set an opt-out flag for a deprecated backend, the project switched to a local **SQLite**
backend. `TrackingSection.tracking_uri` now defaults to `sqlite:///runs/mlflow.db`;
`configs/default.yaml`, the CLI test and the hand-written canonical-JSON hash oracle in
`tests/unit/test_config.py` were updated to match.

## 9. GPU layer

```
$ micromamba run -n affinitylens pip install --require-hashes -r requirements/ml.lock
Successfully installed ... torch-2.16.0 triton-3.9.0 nvidia-cuda-runtime-13.2.86 ...
$ nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader
NVIDIA GeForce RTX 4060 Laptop GPU, 8188 MiB, 610.91
```

`test_cuda_tensor_roundtrip` passed — one 4-element tensor moved to the device, multiplied and
summed. **No model, no weights, no dataset.**

`torch_geometric` failed to import:
`AttributeError: module 'torch.jit' has no attribute 'script'` (PyG 2.8.1 scripts `SelectOutput`
at import time; torch 2.16.0 removed `torch.jit.script`). Resolution: PyG was removed from
`requirements/ml.in` and its import test deleted, per ADR 0003 — it is not needed until Phase 7,
and Phase 7 now carries an explicit obligation to pin torch and PyG as one pair.

## 10. Test suite

```
$ micromamba run -n affinitylens pytest -q
53 passed in 11.55s
```

That run includes the `stack` and `gpu` markers because the full local environment was present.
CI runs the same suite without `gpu` (CPU runners) — see `.github/workflows/ci.yml`.

## 11. Hooks

```
$ micromamba run -n affinitylens pre-commit run --all-files
trim trailing whitespace.................................................Passed
fix end of files.........................................................Passed
mixed line ending........................................................Passed
check yaml...............................................................Passed
check toml...............................................................Passed
check for merge conflicts................................................Passed
check for added large files..............................................Passed
detect private key.......................................................Passed
ruff check...............................................................Passed
ruff format..............................................................Passed
```

## 12. HelixQ untouched

HelixQ was audited read-only in an earlier session from a shallow clone kept outside every project
directory. It was never modified, and no HelixQ file was copied into this repository.
`docs/ARCHITECTURE.md` records that no HelixQ code is used. Confirmation of its remote HEAD is in
the Phase 0 completion report.
