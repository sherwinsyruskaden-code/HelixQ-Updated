# Architecture

Status of each part is tracked in [STATUS.md](../STATUS.md). In Phase 0 only the foundation
(packaging, configuration, CLI, environment report, tests, CI) exists.

## Principle

A **library plus command-line first, application second** design. Every scientific step is a
config-driven command that can run without the UI, and the UI can only serve models that carry a
verified evaluation record.

## Data flow

```
acquire -> curate -> splits -> features (cached) -> train -> evaluate (sealed) -> registry
                                                      |
                                                   MLflow (local SQLite backend)
                                                      |
                                       report generator (tables from run IDs)

registry (evaluated checkpoints only) -> inference module -> Streamlit demo
```

## Packages (`src/affinitylens/`)

| Package | Responsibility | Phase | Status |
|---|---|---|---|
| `config` | strict, layered, hashable configuration | 0 | implemented |
| `cli` | `version`, `config show/hash`, `env-report` | 0 | implemented |
| `envinfo` | interpreter, package, tool, CUDA and git provenance | 0 | implemented |
| `data` | acquisition, curation, label semantics, splits | 1-2 | planned |
| `features` | RDKit fingerprints, k-mers, cached frozen ESM-2 | 3-6 | planned |
| `models` | reference baselines, classical, neural, conditional GNN | 3-7 | planned |
| `train` | config-driven training, nested tuning, sealed final evaluation | 3-8 | planned |
| `metrics` | metrics tested against reference implementations | 3 | planned |
| `stats` | entity-level bootstrap, pre-registered comparisons | 8 | planned |
| `uncertainty` | ensembles, group-aware conformal (marginal claims only) | 8 | planned |
| `explain` | attributions and their sanity checks | 8 | planned |
| `registry` | servable checkpoints require an unsealed evaluation record | 8-9 | planned |
| `infer` | inference used by the demo | 9 | planned |

Top-level non-package directories: `configs/` (YAML), `data/` (git-ignored, manifest only),
`tests/`, `scripts/`, `reports/` (generated tables and model cards, Phase 8+), `docs/`.
`app/` (Streamlit) is created in Phase 9.

## Key design rules

* **Registry rule.** A checkpoint is servable only if it has a final evaluation record plus the
  data hash, config hash and git SHA that produced it. This is the structural fix for the earlier
  prototype's fabricated "training".
* **Frozen object = procedure.** What is frozen before the test folds are unsealed is the
  procedure (model list, search spaces, budgets, selection rule, seeds, metrics, code commit),
  not per-fold hyperparameters.
* **Features are cached by content hash**, never materialised as a full drug x protein matrix;
  batches look features up by index.
* **No server infrastructure in the core**: no database server, cache, authentication, message
  queue or container orchestration. A thin API is added only if a second client appears.

## Predecessor

This project is separate from the earlier prototype "HelixQ". No HelixQ code, data, configuration
or documentation is used here.
