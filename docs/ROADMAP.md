# Roadmap and release record

| Phase | Scope | Tag | Outcome |
|---|---|---|---|
| 0 | Foundation: environment, config, CLI, CI | `v0.0-setup` | done |
| 1 | Davis/KIBA acquisition, provenance, audit | `v0.1-data` | done |
| 2 | Entity resolution, leakage audit, deterministic splits; Davis censoring resolved from ChEMBL | `v0.2-splits` | done |
| 3 | Davis classical baselines (mean, bias, ridge, XGBoost; legacy / exact-only / AFT) | `v0.3-davis-baselines` | done |
| 4 | KIBA classical baselines (continuous regression only) | `v0.4-kiba-baselines` | done |
| 5 | MLP, two-tower, Tobit loss | `v0.5-neural` | done |
| 6 | Frozen ESM-2 35M; 150M comparison | `v0.6.1-esm2` (`v0.6-esm2` is a mis-tag, see below) | done; 150M not justified, 650M not tried |
| 7 | GNN with pre-registered gate | `v0.7-gnn-gate` | gate failed; not carried forward |
| 8 | Sealed test evaluation, bootstrap, conformal, explanation | `v0.8.1-evaluation` (`v0.8-evaluation` is a mis-tag) | done |
| 9 | Streamlit app on real checkpoints | `v0.9-app` | done |
| 10 | Handover, reproducibility audit, release | `v1.0` | see STATUS |

**Mis-tags.** `v0.6-esm2` and `v0.8-evaluation` were pushed while their commits had failed a
pre-commit hook, so they point at the preceding phase's commit (`9a86a1c`, `c15cde5`). Tags are
never moved or deleted in this repository; use the `.1` tags.

## Deferred, untested or out of scope

* **QUBO extension:** done on the v2 branch (`docs/QUBO.md`); no claim of quantum advantage is made.
* **Stronger or pretrained GNN, edge-aware GNN:** untested hypothesis.
* **ESM-2 650M:** not tried (150M gave no consistent gain over 35M).
* **Multiple training seeds:** done for the two-tower in v2 (`docs/V2_RESULTS.md`); other models remain single-seed.
* **Scaffold sensitivity of KIBA cold-drug optimism, MMseqs2 identity sensitivity:** not analysed.
* **External validation set:** none.

## v2 (branch `research/v2-development`)

Done: QUBO and solvers, seed study, app redesign, device module, optimiser workspace, occlusion
attribution, uncertainty and MC-dropout studies. Not done: new architectures, external datasets,
active learning. Tagged `v2.0-rc1`, not merged to `main`.
