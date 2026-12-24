# STATUS

Honest state of the repository. Every claim here is backed by something in the tree or by a
command recorded in [docs/phase0/verification.md](docs/phase0/verification.md) or
[docs/DATA_AUDIT.md](docs/DATA_AUDIT.md). Nothing is described as working on the strength of intent.

**Phase: 9 (Streamlit app on real checkpoints) complete; Phase 8 frozen-test evaluation before it; Phase 7 GNN gate (failed) before it; Phase 6 ESM-2 before it; Phase 5 neural baselines before it; Davis and KIBA classical baselines (Phases 3-4) before it. Validation-split results only; the test folds are sealed until Phase 8.**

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
| Davis censoring established from ChEMBL per-measurement relations (20,931/20,931 ceiling entries censored) | `src/affinitylens/data/chembl.py`, `tests/unit/test_chembl.py`, `docs/SPLITS.md` §1 |
| Entity resolution: sequence groups, MMseqs2 clusters, InChIKey blocks, stereo-free scaffolds | `src/affinitylens/data/entities.py`, `tests/unit/test_entities.py` |
| Deterministic nested splits (5 designs x 5 folds) with split-specific leakage audit and negative controls | `src/affinitylens/data/{splits,leakage,prepare}.py`, `tests/leakage/test_splits_invariants.py`, `tests/data/test_phase2_real.py` |
| Features (Morgan counts, RDKit descriptors, AAC/DPC) with content-hash cache; metrics (regression, Davis censoring-aware protocols) | `src/affinitylens/{features,metrics}`, `tests/unit/test_features.py`, `tests/unit/test_metrics.py` |
| Mean, additive-bias, ridge, XGBoost (legacy, exact-only, survival:aft) baselines with validation-only selection, resumable runs, MLflow | `src/affinitylens/{models,train}`, `configs/classical.yaml`, `tests/unit/test_models.py`, `tests/data/test_phase3_real.py`, [docs/BASELINES.md](docs/BASELINES.md) |
| MLP and two-tower networks (bf16 autocast, Tobit censoring loss for Davis), validation-only | `src/affinitylens/models/neural.py`, `tests/unit/test_neural.py`, `configs/neural.yaml`, [docs/NEURAL.md](docs/NEURAL.md) |
| Frozen ESM-2 35M (and 150M comparison) embeddings: pinned safetensors, hash-verified, overlap-windowed for long sequences, cached | `src/affinitylens/features/esm.py`, `scripts/fetch_esm2.py`, `tests/unit/test_esm_pooling.py`, [docs/ESM2.md](docs/ESM2.md) |
| Pure-PyTorch GIN drug encoder and capacity-matched gate (failed on both datasets) | `src/affinitylens/models/gnn.py`, `src/affinitylens/features/graph.py`, [docs/GNN.md](docs/GNN.md), ADR 0008 |
| Evaluation lock, crossed entity bootstrap, split-conformal, TreeSHAP and error analysis on sealed test folds | `src/affinitylens/{train/evaluate,train/final_report,stats,uncertainty,explain}`, `reports/final/`, [docs/FINAL_RESULTS.md](docs/FINAL_RESULTS.md) |
| Streamlit app: regime-aware prediction from registry-selected five-fold checkpoints, real test tables; row choice from validation only | `app/streamlit_app.py`, `src/affinitylens/{registry,infer}`, `reports/final/registry.json`, `tests/data/test_phase9_real.py` |

Test suite at Phase 3: see the verification line in the Phase 3 commit message and CI; Phase 2 tag: **193 passed, 0 failed** (unit + leakage harness + stack + gpu +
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
| 10 | Release |

The Davis and KIBA datasets have been acquired and audited (Phase 1). **No pretrained model has been downloaded.** Davis and KIBA classical baselines are trained and scored on validation splits only; no test-set result exists. There are no
placeholder models and no fabricated metrics anywhere in this repository.

## Open issues carried out of Phase 2

1. **KIBA transformation constant is unrecoverable.** The raw Tang et al. scores are not available;
   KIBA is therefore evaluated as continuous regression only and no threshold (12.1) is used.
2. **Davis scaffold split is identical to cold-drug** (68 drugs, 68 distinct scaffolds). Scaffold
   generalisation is measurable on KIBA only.
3. **Cold-both is small and discards >50 % of pairs.** Exploratory by methodology.
4. **Identical-feature entities carry conflicting labels** (Davis 44.6 % of affected cells, up to
   4.75 pKd; KIBA 60.9 %), an irreducible error floor for feature-only models.
5. **The benchmark Davis panel omits 4 of 72 compounds that are more often censored** (83.1 % vs
   69.6 %), so it is mildly optimistic about measurability.
6. **Raw data cannot be redistributed** (no upstream licence); ChEMBL pages are CC BY-SA 3.0 and
   likewise not committed. MMseqs2 identity 0.4 is a modelling choice without sensitivity analysis.

*Resolved in Phase 2:* the Davis blank-versus-measured ambiguity (see `docs/SPLITS.md` §1).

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

## Open issues carried out of Phase 3

1. **Baselines are validation-only, single seed (0), five folds.** Fold spread is descriptive, not a
   confidence interval; entity-level bootstrap and the test evaluation are Phase 8.
2. **AFT showed no gain over plain XGBoost on `c_rmse`** with a two-point scale grid; the log-normal
   assumption is untested. Not evidence that censoring-aware training cannot help.
3. **Selection metric `c_rmse` is project-defined** and mildly favours models that output ≤ 5.0 for
   the ceiling; `exact_*` and `censor_ci` are reported alongside for that reason.
4. **No hardware-heavy training yet**: all Phase 3 models are CPU (XGBoost hist, ridge).

## Open issues carried out of Phase 4

1. **KIBA cold-drug results are optimistic**: a connectivity split leaves close analogues in
   training (cold_drug RMSE 0.595 vs scaffold 0.687 for XGBoost). Quote the scaffold figure for
   unseen-chemotype claims.
2. **No demonstrated gain over additive bias on KIBA cold_protein** with composition features.

## Open issues carried out of Phase 5

1. **Tobit rows lose on `c_rmse` (also the selection metric) but not on `censor_ci`.** The metric
   rewards clamping censored predictions to <= 5.0; resolve in Phase 8 with protocol-matched
   comparison, not by switching the selection metric after seeing results.
2. **Neural gains over XGBoost are small and mostly inside fold spread on cold splits**; single seed.
3. **Neural models need the optional `ml` layer (torch)**; they are absent from `MODEL_FAMILIES`
   and their tests are skipped in CI, which has no torch.

## Open issues carried out of Phase 6

1. **ESM-2 benefit is Davis cold-protein only** (about 0.05 `c_rmse`); none on KIBA. Davis has 442
   kinases, so this does not support a general claim about proteins.
2. **ESM-2 650M was not tried**; 150M showed no consistent gain over 35M.
3. **The ESM repositories were listed under the `biohub` organisation** at download; digests and
   revisions are pinned, but the upstream ownership change is unverified beyond that listing.
4. **Weights and embeddings are git-ignored**; `scripts/fetch_esm2.py` recreates them.
5. **Tag note:** `v0.6-esm2` was pushed by mistake while the Phase 6 commit had failed its lint hook,
   so it points at the Phase 5 commit `9a86a1c`. Tags are never deleted or moved here; the correct
   Phase 6 tag is `v0.6.1-esm2`.

## Open issues carried out of Phase 7

1. **The GNN gate failed (0-1 of 5 folds on both datasets).** A stronger or pretrained graph model is
   an untested hypothesis, not a refuted one.
2. **KIBA GNN random_pair was not completed** (outside the gate; stopped to limit GPU heat, 87 C seen).
3. **GPU bf16 index_add_ is not bit-deterministic**, so GNN predictions can differ by ~0.01 across loads.

## Open issues carried out of Phase 8

1. **Test folds are unsealed** (`runs/evaluation_lock.json`, local; digest and row set summarised in
   FINAL_RESULTS). Further model selection on these folds would be invalid.
2. **Single seed**; the bootstrap covers entity resampling only, not training variance.
3. **Conformal coverage is empirical and sometimes ~0.87 vs nominal 0.90** on Davis.
4. **Davis cold-drug/scaffold gains over additive bias are weak** (only the two-tower is separable).
5. **Tag note:** `v0.8-evaluation` was pushed while the Phase 8 commit had failed its hooks, so it points at
   the Phase 7 commit `c15cde5`. The correct Phase 8 tag is `v0.8.1-evaluation`. Tags are never moved.

## Open issues carried out of Phase 9

1. **The app needs local artefacts** (`data/processed`, `runs/models`, `runs/predictions`); they are git-ignored
   and rebuilt by the commands in the README. It shows an error, never placeholder output, if they are missing.
2. **Regime is inferred by exact InChIKey-block / sequence membership**; a near-identical but not
   identical entity is treated as new (conservative).
3. **The 90 % interval is a regime-average half-width**, not per-pair adaptive, and the five fold
   checkpoints each saw only 80 % of the data.
