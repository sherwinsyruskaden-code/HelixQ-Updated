# Architecture

Status of each part is tracked in [STATUS.md](../STATUS.md). All packages below are implemented.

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
| `cli` | `version`, `config`, `env-report`, `data *`, `train baselines/report/evaluate` | 0-8 | implemented |
| `envinfo` | interpreter, package, tool, CUDA and git provenance | 0 | implemented |
| `data` | acquisition, curation, ChEMBL censoring evidence, entity resolution, splits, leakage audit | 1-2 | implemented |
| `features` | RDKit Morgan counts and descriptors, AAC/DPC, content-hash cache, frozen ESM-2 (35M/150M, windowed), molecular graphs | 3-7 | implemented |
| `models` | mean, additive bias, ridge, XGBoost (plain/exact-only/AFT), MLP, two-tower (Tobit), GIN GNN | 3-7 | implemented |
| `train` | config-driven resumable runs with validation-only selection, MLflow, evaluation lock, final report | 3-8 | implemented |
| `metrics` | regression and Davis censoring-aware protocols, tested by hand-computed values | 3 | implemented |
| `stats` | crossed drug-group x protein-group bootstrap, paired differences | 8 | implemented |
| `uncertainty` | split-conformal, empirical coverage only | 8 | implemented |
| `explain` | TreeSHAP block attribution, novelty and affinity-band error analysis | 8 | implemented |
| `registry` | per (dataset, design) row chosen from validation scores; test results attached for display | 9 | implemented |
| `infer` | five-fold-ensemble prediction for arbitrary SMILES/sequence pairs, `predict_many` for lists | 9, v2 | implemented |
| `optimize` | QUBO construction, exact/MILP/annealing solvers, baselines, retrospective pools | v2 | implemented |
| `device` | explicit CPU/CUDA selection, VRAM guards, autocast, telemetry, thermal pacing | v2 | implemented |
| `explain.attribution` | occlusion attribution for fingerprint bits, atoms and residue windows | v2 | implemented |
| `ui` | theme and contrast checks, data loaders, Altair charts, molecule/protein description, shared candidate-pool builder (`ui/pools.py`), offline 3D conformer viewer (`ui/viewer.py`) | v2 | implemented |

`discovery/` (v3): `targets` (verified sequences, support gate), `chembl`/`curate`/`evidence` (measured data),
`targetmodel` (per-target model and validation), `generate`, `chemcheck` (feasibility rules), `novelty`,
`rank` (score plus QUBO selection), `structures` (verified PDB complexes), `pipeline` (staged run).
`ui/discovery_ui.py` and `ui/proteinviewer.py` support the Discover and Results pages. See `docs/DISCOVERY.md`.

Top-level non-package directories: `configs/` (YAML), `data/` (git-ignored, manifest only),
`tests/`, `scripts/`, `reports/` (generated tables and model cards, Phase 8+), `docs/`.
`app/` holds the Streamlit demo.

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
