# Development environment

Target platform for all of AffinityLens: **WSL2 Ubuntu on Windows 11**, one conda environment
plus a hash-pinned pip layer. See [ADR 0001](decisions/0001-python-and-dependency-management.md)
and [ADR 0002](decisions/0002-wsl2-ubuntu-and-repository-location.md) for why.

## Verified host (Phase 0)

| Item | Value |
| --- | --- |
| Host OS | Windows 11 Home Single Language 10.0.26300 |
| WSL distro | Ubuntu 24.04.5 LTS |
| WSL kernel | 6.6.87.2-microsoft-standard-WSL2 |
| Repository path | `/home/dev/projects/AffinityLens` (Linux filesystem, **not** `/mnt/c`) |
| RAM visible to WSL | ~7.4 GiB (WSL's default 50 % of 16 GiB host RAM) |
| GPU | NVIDIA GeForce RTX 4060 Laptop GPU, 8188 MiB, driver 610.91 |
| Package manager | micromamba 2.10.0 (`~/.local/bin/micromamba`, root prefix `~/micromamba`) |
| Environment name | `affinitylens` |

The repository **must** live on the Linux filesystem. Working from `/mnt/c` makes RDKit and
MMseqs2 I/O an order of magnitude slower and breaks file-mode assumptions.

## Verified versions

Python 3.11.18 (CPython). Conda layer: numpy 2.4.6, scipy 1.17.1, pandas 3.1.2, pyarrow 26.0.1,
scikit-learn 1.9.1, xgboost 3.4.2 (**CPU build**), rdkit 2026.09.3, mmseqs2 20.ae60e.
Pip layer (`requirements/dev.lock`): mlflow 3.19.0, pytest 9.2.0, ruff 0.17.8, pre-commit 4.7.0,
pydantic 2.14.4, pyyaml 6.0.5. Optional ml layer (`requirements/ml.lock`): torch 2.16.0 with
nvidia-cuda-runtime 13.2.86 and triton 3.9.0.

`affinitylens env-report` prints the live versions; treat its output, not this table, as the
source of truth for any given checkout.

## Setup from a fresh clone

```bash
git clone <repo-url> AffinityLens && cd AffinityLens
make env          # create the conda env from the lock, install the pinned pip layer, install hooks
make verify-env   # affinitylens env-report
make test         # unit + leakage-harness tests
make test-stack   # adds the conda scientific-stack checks (rdkit, mmseqs2, mlflow, xgboost)
```

`make env` uses `locks/conda-linux-64.explicit.txt` (exact URLs + md5) and
`requirements/dev.lock` with `pip install --require-hashes`, so a fresh checkout gets byte-identical
packages. **The locks are `linux-64` only.** There is no macOS or Windows-native lock and none is
planned.

Optional, local only — never in CI:

```bash
make env-ml                                   # torch + CUDA wheels (~2.5 GB)
micromamba run -n affinitylens pytest -m gpu  # one tiny CUDA tensor op, no model, no data
```

### torch-geometric is deliberately absent

PyG 2.8.1 (the newest release as of Phase 0) calls `torch.jit.script` at import time, which
torch 2.16.0 removed, so `import torch_geometric` raises `AttributeError`. Per
[ADR 0003](decisions/0003-dependencies-added-when-first-needed.md) it is simply not added yet.
**Phase 7 must pin torch and torch-geometric as one version pair and re-verify the GPU on that
pair before the GNN gate is evaluated.**

## Regenerating the locks

Only when `environment.yml`, `requirements/dev.in` or `requirements/ml.in` changes:

```bash
bash scripts/lock.sh    # rewrites locks/ and requirements/*.lock from the live env
```

The script exports the conda env explicitly, derives `requirements/conda-constraints.txt` (pins
that stop pip replacing a conda-provided package such as numpy), then runs `pip-compile
--generate-hashes` for both pip layers. Re-create the env from the new lock afterwards and re-run
the tests before committing.

## xgboost must stay a CPU build

conda-forge resolves `xgboost` to a CUDA build by default, which pulls multiple GB of NVIDIA
libraries into the base environment. `environment.yml` therefore pins
`xgboost =*=cpu*`, `py-xgboost =*=cpu*` and `libxgboost =*=cpu*`. GPU work stays in the optional
`ml` layer, where it is explicit.

## Troubleshooting

### micromamba (or pip) hangs while downloading

Status: **unresolved.** A client-side workaround is in place; the root cause is unproven.

Symptom: `micromamba create` sits at ~0 % CPU indefinitely. `ss -tin` shows sockets with ~1.5 kB
sent and 1 byte acknowledged — the TLS handshake never completes.

Workaround that fixed it here:

```bash
cat > ~/.config/openssl-nopq.cnf <<'CONF'
openssl_conf = openssl_init
[openssl_init]
ssl_conf = ssl_sect
[ssl_sect]
system_default = system_default_sect
[system_default_sect]
Groups = X25519:secp256r1
CONF
export OPENSSL_CONF=$HOME/.config/openssl-nopq.cnf
```

This restricts the TLS key-exchange groups to the classical ones, so the client stops sending the
large post-quantum (hybrid X25519MLKEM768) key share.

**This is a hypothesis, not a proven root cause.** The evidence is consistent with a network path
that drops the resulting oversized ClientHello, but that was not confirmed at the packet level.
Things that did **not** help: lowering the WSL interface MTU to 1280, `download_threads 1`,
`repodata_use_shards false`. The setting is client-local, affects only this shell, and weakens
nothing beyond forgoing post-quantum key exchange on these downloads. Try without it first.

### Authenticated git from WSL hangs (missing `WSLInterop` registration)

Separate from the TLS issue above, and now **resolved**.

Symptom: `git push` / `git ls-remote` from inside WSL hung indefinitely with no network connection
at all; `git-remote-https` sat for minutes. WSL's git was configured with the Windows GitHub CLI as
its credential helper (`!/mnt/c/Program Files/GitHub CLI/gh.exe auth git-credential`), and WSL could
not execute Windows binaries, so the helper never returned credentials and git blocked on a prompt.
Running `gh.exe` directly failed with `cannot execute binary file: Exec format error`, or had the
shell try to interpret the PE image (`MZ...: not found`).

Diagnosis: `/proc/sys/fs/binfmt_misc/` contained only `register` and `status` — there was no
`WSLInterop` entry, so the kernel had no handler to hand a PE executable to `/init`. Everything
else about interop was healthy: `binfmt_misc` was mounted with `status: enabled`, the
`WSL_INTEROP` socket existed, the Windows PATH was appended, `/mnt/c` was mounted read-write, and
`gh.exe` was readable and executable. Only the registration was missing. It was also absent after
`wsl --terminate` and a clean restart, so nothing was deleting it — it was never created. systemd
was not running (`pid 1 = /init`), which rules out `systemd-binfmt` clearing it, and there is no
`%UserProfile%\.wslconfig`.

Cause: `/etc/wsl.conf` had been overwritten with only a `[user]` section, which dropped the
`[boot] systemd=true` that the Ubuntu 24.04 WSL image ships. On WSL 2.6.3.0 with systemd disabled,
the `WSLInterop` handler was not registered at boot.

Repair (verified): restore the shipped default alongside the existing user setting, then restart
the distribution with `wsl --terminate Ubuntu-24.04`.

```ini
# /etc/wsl.conf
[boot]
systemd=true

[user]
default=dev
```

This was preferred over re-registering the handler from a `[boot] command=` script, because it
restores the distribution's own configuration instead of adding a workaround. After the restart
`WSLInterop` is present automatically (`flags: P`, i.e. registered by WSL itself, not by hand).
The previous file is kept at `/etc/wsl.conf.bak-preinterop`; **leave it in place.**

For Windows git to use the same repository over the `\\wsl.localhost` share, one exception is
needed in the Windows global git config (path-scoped, not a wildcard):

```
safe.directory = %(prefix)///wsl.localhost/ubuntu-24.04/home/dev/projects/AffinityLens
```

Verified after the repair: `cmd.exe` and `gh.exe --version` (gh 2.101.0) both run from WSL;
`gh auth status` reports the account as logged in with the token held in the Windows keyring;
`git ls-remote origin` from WSL succeeds and returns the expected refs; Windows git and WSL git
both see the same commit and both report `core.filemode=true`; the working tree is clean after
Windows git has written to it; and `git fsck --connectivity-only` reports no corruption (any
dangling blobs it lists are ordinary pre-commit leftovers, not damage). The full test suite still
passes under the systemd boot.

Operational guidance:

* **Do not run Windows git and WSL git against this repository at the same time.** Sequential use
  is safe; concurrent use is not.
* Authenticated git from WSL is slower than from Windows, because every network operation spawns
  `gh.exe` through interop to fetch credentials.
* Enabling systemd means a slightly slower first boot and background services starting. That is
  Ubuntu's default behaviour, not a side effect of this fix.
* No credential is stored in the Linux filesystem: there is no `~/.git-credentials` and no
  `~/.config/gh/hosts.yml`; the credential-helper setting holds only a path.

### WSL memory

WSL sees ~7.4 GiB by default. Phase 0 needs nothing more, but ESM-2 embedding (Phase 6) and any
CPU-side batching may. Raising it means creating `%UserProfile%\.wslconfig` with a `[wsl2]
memory=` line and restarting WSL — **a change to the user's Windows configuration, outside the
repository, to be made by the user when a later phase needs it.**
