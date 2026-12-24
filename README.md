# AffinityLens

A leakage-aware benchmark of **drug-target binding-affinity prediction** on the Davis and KIBA
kinase datasets.

> **Status: Phase 0 (project foundation).** No dataset has been acquired, no model has been
> trained, and **no scientific result exists yet**. Do not read any number in this repository as a
> finding. The authoritative, honest feature list is [STATUS.md](STATUS.md).

## Research question

How accurately can drug-target binding affinity be predicted, and how well does the model
generalise to previously unseen drugs and previously unseen proteins?

Planned approach (details in [docs/METHODOLOGY.md](docs/METHODOLOGY.md)):

1. strong classical baselines (RDKit fingerprints, protein sequence features);
2. neural models introduced only after the baselines are established;
3. frozen ESM-2 protein embeddings and a graph neural network, **evaluated rather than assumed
   to help**, and only built if pre-registered evidence gates are met;
4. random, cold-drug, scaffold, cold-protein (sequence-cluster) and cold-both splits with
   split-specific automated leakage tests;
5. censor-aware handling of Davis, entity-level statistics, uncertainty and error analysis;
6. every reported number traceable to an actual experiment output.

## Setup (WSL2 Ubuntu 24.04)

Full instructions, versions and verification notes: [docs/ENVIRONMENT.md](docs/ENVIRONMENT.md).

```bash
git clone <this repository> AffinityLens && cd AffinityLens
make env          # conda lock + hash-checked pip lock + editable install + pre-commit hooks
make test         # lint-free unit, harness and environment tests
make env-ml       # optional, local only: PyTorch CUDA wheels (GPU check; ~2.5 GB)
```

`make` runs everything through `micromamba run -n affinitylens`; activate with
`micromamba activate affinitylens` if you prefer an interactive shell.

## Command line

```bash
affinitylens version
affinitylens config show configs/default.yaml -o project.seed=3
affinitylens config hash configs/default.yaml
affinitylens env-report --json
```

## Repository layout

```
configs/        YAML configuration (strict schema, layered with `extends`)
data/           git-ignored; provenance recorded by a manifest from Phase 1
docs/           architecture, methodology commitments, environment, decision records
locks/          explicit conda lock (exact packages)
requirements/   pip intent (*.in) and hash-pinned locks (*.lock)
scripts/        helper scripts
src/affinitylens/  library: config, cli, envinfo; planned packages are docstring-only
tests/          unit, leakage (control harness), stack (environment) tests
```

## Development

Pre-commit runs Ruff (lint and format) plus hygiene hooks. CI (GitHub Actions) rebuilds the
environment from the lock files and runs the same hooks and the test suite.

What was actually run and verified to set this up:
[docs/phase0/verification.md](docs/phase0/verification.md).

## Licence

Not yet chosen. Until a licence file is added, all rights are reserved by the author.
