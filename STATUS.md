# STATUS

> Branch `feature/discovery-platform` adds the discovery platform (see `docs/DISCOVERY.md`). The text below describes release `v1.0`.

Honest state of the repository at release `v1.0`. Every claim here is backed by something in the
tree, by a command recorded in `docs/`, or by the committed outputs under `reports/final/`.

**All ten phases are implemented. Davis and KIBA baselines, neural models, ESM-2, a gated GNN, the
sealed test evaluation and the Streamlit app are done; the QUBO extension was not started.**

## Implemented and verified

| Area | Evidence |
|---|---|
| Locked environment (conda explicit lock + hash-pinned pip layers incl. torch, transformers, streamlit), config, CLI, CI | `locks/`, `requirements/*.lock`, `src/affinitylens/{config,cli,envinfo}.py`, `.github/workflows/ci.yml` |
| Pinned, checksum-verified data acquisition and audit | `data/MANIFEST.json`, `docs/DATA_AUDIT.md` |
| Davis censoring established from ChEMBL (20,931/20,931 ceiling entries censored) | `src/affinitylens/data/chembl.py`, `docs/SPLITS.md` |
| Entity resolution and 5 designs x 5 folds of deterministic nested splits with audited invariants | `src/affinitylens/data/{entities,splits,leakage,prepare}.py`, `tests/leakage/` |
| Features (Morgan, descriptors, AAC/DPC, windowed frozen ESM-2, molecular graphs), metrics | `src/affinitylens/{features,metrics}`, `docs/ESM2.md` |
| Baselines, neural models, ESM rows, GNN gate (validation only) | `src/affinitylens/{models,train}`, `docs/{BASELINES,NEURAL,ESM2,GNN}.md` |
| Sealed test evaluation, crossed entity bootstrap, split-conformal, TreeSHAP, error analysis | `src/affinitylens/{train,stats,uncertainty,explain}`, `reports/final/`, `docs/FINAL_RESULTS.md` |
| Registry and Streamlit app on real checkpoints | `src/affinitylens/{registry,infer}`, `app/`, `tests/data/test_phase9_real.py` |
| Reproducibility spot-audit in a fresh clone (splits byte-identical, five re-fits identical) | `docs/REPRODUCIBILITY.md` |

Tests: **268 passed, 1 skipped** locally (unit, leakage controls, stack, GPU and real-data); the CI
subset runs without GPU, torch and raw data. Lint and pre-commit are clean.

## Deferred, untested or not done

* QUBO extension (not started; no quantum claim is made); stronger or pretrained GNN (untested);
  ESM-2 650M; multiple training seeds; external validation; scaffold/MMseqs2-identity sensitivity.

## Open issues and limitations

1. **KIBA transformation constant is unrecoverable**; regression only, no threshold.
2. **Davis scaffold is the same design as cold-drug** (68 drugs, 68 scaffolds; different fold assignment); **cold-both** discards >50 %
   of pairs and is exploratory.
3. **Identical-feature entities have conflicting labels** (Davis 44.6 % of affected cells): an error floor.
4. **Four ChEMBL-only compounds, more often censored**, are absent from the benchmark panel.
5. **One seed**; the bootstrap covers entity resampling only. Folds share data.
6. **Tobit/AFT rows lose on `c_rmse`**, which is project-defined and also the Davis selection metric.
7. **KIBA cold-drug is optimistic** (analogues remain in training); use scaffold for new chemotypes.
8. **Conformal coverage is empirical**, 0.87-0.91 vs nominal 0.90, calibrated on validation groups.
9. **GNN gate failed**; hypothesis about stronger GNNs untested.
10. **Raw data, ChEMBL pages, ESM weights, checkpoints and the evaluation lock are not committed**
    (no upstream licence / size); scripts and digests recreate them. No licence file for this code
    (all rights reserved). MMseqs2 identity 0.4 is a choice without sensitivity analysis.
11. **Mis-tags:** `v0.6-esm2` and `v0.8-evaluation` point at the preceding phase's commit; use
    `v0.6.1-esm2` and `v0.8.1-evaluation`. Tags are never moved or deleted.
12. **Environment is linux-64 only**; GitHub Actions are pinned to major tags; the TLS workaround
    used for some downloads has an unproven root cause. Hardware: ~7.5 GB RAM visible to WSL.
13. **The app needs local artefacts** and infers regime by exact entity membership.

## v2 work (branch `research/v2-development`, release candidate `v2.0-rc1`)

v1.0 is unchanged. See `docs/V2_RESULTS.md` for numbers, `docs/QUBO.md` for the formulation and
`docs/RESEARCH_REVIEW.md` for sources.

| Area | Evidence |
|---|---|
| QUBO candidate selection: proved-safe penalty, exact/MILP/SA/swap-SA/simulated-quantum solvers, baselines, retrospective benchmark | `src/affinitylens/optimize/`, `tests/unit/test_qubo.py`, `reports/v2/` |
| Five-seed study of the two-tower (seeds 1-4 on unchanged splits) | `scripts/seed_study.py`, `reports/v2/seed_study_*.json` |
| Redesigned multi-page app, real charts, WCAG-AA tested palette, browser-checked | `app/views/`, `src/affinitylens/ui/`, `docs/screenshots/` |
| Batch prediction for candidate lists | `Predictor.predict_many` |
| Device module, GPU status, CPU-vs-CUDA benchmark (measured) | `src/affinitylens/device.py`, `docs/CUDA.md`, `reports/v2/device_benchmark.json` |
| Task-first Home, Shortlist in 3D page, offline conformer viewer (shapes are not binding poses) | `app/views/shortlist.py`, `src/affinitylens/ui/viewer.py` |
| Optimiser workspace, occlusion explanations, uncertainty and MC-dropout studies | `app/views/`, `explain/attribution.py`, `reports/v2/*_study.json` |

Findings: redundancy-aware selection removes near-duplicates but does not find more top compounds;
single-flip SA and the simulated quantum annealer lose to greedy at larger pools while MILP is
fast and usually proved optimal; the two-tower beats the bias baseline in 5/5 seeds except on
Davis scaffold/cold-protein/cold-both (0/5) and KIBA cold-protein (3/5, fragile).

**Not done in v2 (so `v2.0` is not claimed):** new architectures, extra datasets, active
learning. MC dropout was evaluated (no RMSE gain, not in the Predict UI). Occlusion attribution exists. The research review was written without re-fetching
references.
