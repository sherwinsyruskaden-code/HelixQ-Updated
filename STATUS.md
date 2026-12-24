# STATUS

Honest state of the repository. Every claim here is backed by something in the tree or by a
command recorded in [docs/phase0/verification.md](docs/phase0/verification.md) or
[docs/DATA_AUDIT.md](docs/DATA_AUDIT.md). Nothing is described as working on the strength of intent.

**Phase: 1 (data acquisition, provenance and curation audit) complete. No models, no results.**

## Implemented and verified

| Thing | Evidence |
| --- | --- |
| Reproducible environment: conda explicit lock + hash-pinned pip layer | `locks/conda-linux-64.explicit.txt`, `requirements/dev.lock`, `make env` |
| Configuration loading: strict frozen pydantic v2 models, YAML `extends` layering, dotted overrides, canonical-JSON `config_hash` | `src/affinitylens/config.py`, `tests/unit/test_config.py` |
| CLI: `version`, `env-report [--json]`, `config show\|hash`, `data verify\|manifest\|audit` | `src/affinitylens/cli.py`, `tests/unit/test_cli.py` |
| Environment capture (package versions, mmseqs version, git commit, CUDA) | `src/affinitylens/envinfo.py`, `tests/unit/test_envinfo.py` |
| Scientific stack usable from Python: RDKit canonicalisation, numeric stack, CPU xgboost, MMseqs2 binary, MLflow local SQLite backend | `tests/stack/test_scientific_stack.py` (marker `stack`) |
| GPU reachable from WSL2 (one tiny CUDA tensor op, no model) | `tests/stack/test_gpu.py` (marker `gpu`, local only) |
| Positive/negative control harness for invariant checkers | `tests/helpers/controls.py`, `tests/leakage/test_control_harness.py` |
| Lint, format, hooks, CI | `pyproject.toml` (ruff, pytest), `.pre-commit-config.yaml`, `.github/workflows/ci.yml` |
| Pinned, checksum-verified acquisition of Davis and KIBA from a commit-pinned source | `src/affinitylens/data/sources.py`, `scripts/fetch_raw_data.sh`, `data/MANIFEST.json` |
| Integrity gate: every loader path verifies SHA-256 before reading | `src/affinitylens/data/manifest.py`, `tests/unit/test_data_manifest.py` |
| Long-format loaders preserving original identifiers, units and measurement variants | `src/affinitylens/data/loaders.py`, `tests/unit/test_data_loaders.py` |
| Data-quality audit: dimensions, duplicates, label distributions, entity conflicts, ceiling evidence | `src/affinitylens/data/audit.py`, `tests/unit/test_data_audit.py` |
| Verified findings on the real files, locked as regression tests | `tests/data/test_real_datasets.py` (marker `data`), `docs/DATA_AUDIT.md` |

Test suite as of the Phase 1 tag: **102 passed, 0 failed** (unit + leakage harness + stack + gpu +
real-data assertions, run locally with the `ml` layer and `data/raw` present). CI runs the same
suite without `gpu` and without `data`, since the raw files are not redistributed.

## Partial

- **Modular package layout** exists, but eight of the twelve packages are docstring-only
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
| 2 | Split construction and the split-specific leakage invariants (random pair, cold-drug, scaffold, cold-protein, cold-both) |
| 3–4 | Davis and KIBA classical baselines (RDKit features, k-mers, scikit-learn, xgboost) |
| 5 | Neural baselines |
| 6 | Frozen ESM-2 (35M/150M) embeddings |
| 7 | GNN, **conditional** on the validation gate |
| 8 | Evaluation lock (outer test folds unsealed once), entity-level bootstrap, group-aware conformal |
| 9 | Streamlit demo |
| 10 | Release |

The Davis and KIBA **datasets** have been acquired and audited (Phase 1). **No pretrained model has
been downloaded, no model has been trained, and no benchmark result exists.** There are no
placeholder models and no fabricated metrics anywhere in this repository.

## Open issues carried out of Phase 1

1. **Davis cannot separate an imputed blank from a genuine 10,000 nM measurement.** Both are stored
   as `10000`. Blocking for any censoring-aware metric; resolvable from the Nature supplementary
   table or ChEMBL `CHEMBL1908390`. See [docs/DATA_AUDIT.md](docs/DATA_AUDIT.md) section 3.
2. **The Davis benchmark holds 68 of the published 72 inhibitors.** The four removed, and the
   reason, are undocumented upstream, so the panel is a subset of unknown bias.
3. **The KIBA 12.1 threshold is not a verified re-expression of Tang's 3.0.** The equivalence
   implies negative raw KIBA scores, which is unconfirmed. Not used as a threshold in any code.
4. **Entity grouping is unresolved for Phase 2.** 81 Davis protein identifiers share a sequence
   with another identifier (44.6 % of affected cells carry conflicting labels, max 4.75 pKd), and
   75 KIBA drug identifiers share a canonical SMILES. A split keyed on identifier would leak, and
   these groups impose an irreducible error floor that must be quoted when accuracy is reported.
5. **Raw data cannot be redistributed.** The upstream repository has no licence, so reproduction
   requires each user to download from the pinned commit themselves.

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
