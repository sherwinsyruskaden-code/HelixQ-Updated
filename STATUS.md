# STATUS

Honest state of the repository. Every claim here is backed by something in the tree or by a
command recorded in [docs/phase0/verification.md](docs/phase0/verification.md). Nothing is
described as working on the strength of intent.

**Phase: 0 (setup) complete. No data, no models, no results.**

## Implemented and verified

| Thing | Evidence |
| --- | --- |
| Reproducible environment: conda explicit lock + hash-pinned pip layer | `locks/conda-linux-64.explicit.txt`, `requirements/dev.lock`, `make env` |
| Configuration loading: strict frozen pydantic v2 models, YAML `extends` layering, dotted overrides, canonical-JSON `config_hash` | `src/affinitylens/config.py`, `tests/unit/test_config.py` |
| CLI: `version`, `env-report [--json]`, `config show\|hash` | `src/affinitylens/cli.py`, `tests/unit/test_cli.py` |
| Environment capture (package versions, mmseqs version, git commit, CUDA) | `src/affinitylens/envinfo.py`, `tests/unit/test_envinfo.py` |
| Scientific stack usable from Python: RDKit canonicalisation, numeric stack, CPU xgboost, MMseqs2 binary, MLflow local SQLite backend | `tests/stack/test_scientific_stack.py` (marker `stack`) |
| GPU reachable from WSL2 (one tiny CUDA tensor op, no model) | `tests/stack/test_gpu.py` (marker `gpu`, local only) |
| Positive/negative control harness for invariant checkers | `tests/helpers/controls.py`, `tests/leakage/test_control_harness.py` |
| Lint, format, hooks, CI | `pyproject.toml` (ruff, pytest), `.pre-commit-config.yaml`, `.github/workflows/ci.yml` |

Test suite as of the Phase 0 tag: **53 passed, 0 failed** (unit + leakage harness + stack + gpu,
run locally with the `ml` layer installed). CI runs the same suite without `gpu`.

## Partial

- **Modular package layout** exists, but nine of the twelve packages are docstring-only
  placeholders that say `Status: PLANNED (Phase N)`. The structure is real; the contents are not.
  `tests/unit/test_package_structure.py` asserts they still say so, so nobody can quietly ship a
  stub that pretends to work.
- **Methodological commitments** are written down and binding
  ([docs/METHODOLOGY.md](docs/METHODOLOGY.md)), but none are enforced by code yet. The split
  invariants they describe are Phase 2 work; `tests/leakage/README.md` records exactly what must
  be checked.

## Planned — nothing implemented

Everything scientific. In phase order:

| Phase | Scope |
| --- | --- |
| 1 | Davis and KIBA acquisition, curation, label-direction verification, censoring hypothesis test |
| 2 | Split construction and the split-specific leakage invariants (random pair, cold-drug, scaffold, cold-protein, cold-both) |
| 3–4 | Davis and KIBA classical baselines (RDKit features, k-mers, scikit-learn, xgboost) |
| 5 | Neural baselines |
| 6 | Frozen ESM-2 (35M/150M) embeddings |
| 7 | GNN, **conditional** on the validation gate |
| 8 | Evaluation lock (outer test folds unsealed once), entity-level bootstrap, group-aware conformal |
| 9 | Streamlit demo |
| 10 | Release |

No dataset and no pretrained model has been downloaded. There are no placeholder models and no
fabricated metrics anywhere in this repository.

## Open issues carried out of Phase 0

1. **No LICENSE.** Not chosen yet; `README.md` says so. Needs a decision before any public push.
2. **Locks are `linux-64` only.** No macOS or Windows-native lock exists or is planned.
3. **GitHub Actions are pinned to major version tags** (`actions/checkout@v4`,
   `mamba-org/setup-micromamba@v2`), not commit SHAs. Lower supply-chain assurance than the
   Python layer, which is fully hash-pinned.
4. **torch-geometric is not installable against torch 2.16.0.** Phase 7 must resolve the pair.
   See [docs/ENVIRONMENT.md](docs/ENVIRONMENT.md).
5. **WSL sees ~7.4 GiB RAM.** Sufficient for Phase 0; may need a user-made `.wslconfig` change
   before Phase 6.
6. **The micromamba TLS workaround's root cause is unproven.** Documented as a hypothesis with the
   evidence and the things that did not help.
