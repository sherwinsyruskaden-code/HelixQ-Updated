# AffinityLens v2: full handover

Everything needed to continue on another machine. Written at the end of the autonomous v2 session
(2026-12-27). Numbers and claims below come from files in the repo; where a file is the source it is named.

## 1. What the project is

**AffinityLens**: a leakage-aware drug-target binding-affinity (DTI) benchmark on **Davis** and **KIBA**.
Separate from the earlier prototype **HelixQ** (`github.com/sherwinsyruskaden-code/HelixQ`), which must
stay untouched (do not access or modify it).

- Repo: `github.com/sherwinsyruskaden-code/AffinityLens` (private, no licence, all rights reserved).
- Original path: `/home/dev/projects/AffinityLens` in WSL2 Ubuntu 24.04.
- Datasets: Davis 68 drugs x 442 kinases (30,056 pairs; censoring pKd < 5.0 established from ChEMBL);
  KIBA 2,111 x 229 (118,254 pairs; regression only, transformation constant unrecoverable).
- 5 split designs (random_pair, cold_drug, scaffold, cold_protein, cold_both) x 5 folds, seed 0.

## 2. Git state

| Ref | Commit | Meaning |
|---|---|---|
| tag `v1.0` | `51a732f` | v1 release (10 phases). Never move or delete. |
| `main` | `cc06146` | v1 plus two docs-only precision commits. Untouched by v2. |
| `research/v2-development` | `17336d8` | all v2 work, pushed, CI green |
| tag `v2.0-rc1` | `17336d8` | release candidate, NOT `v2.0` (goals unmet, section 6) |

v2 commits: `fb5d8dc` (code, tests, app, reports) and `17336d8` (docs, screenshots, status).
CI (`.github/workflows/ci.yml`) triggers on `main` and `research/**`. Known mis-tags from v1:
`v0.6-esm2`, `v0.8-evaluation` (use `v0.6.1-esm2`, `v0.8.1-evaluation`). Tags are never moved.

### Rules of engagement (from the user's standing instructions)
- Be concise and token-efficient.
- **No Claude/Anthropic/Codex attribution anywhere** (commits, PRs, comments, files). Commit under the user's name only.
- Never force-push, rewrite history, delete branches/tags, or move tags.
- Verify downloads are safe before running them (source, scripts, network calls).
- Close any browser tabs you open.
- Free/open-source only; no paid GPU/API/cloud. No heavy jobs concurrently. Do not disable thermal protections.
- Never fabricate metrics, outputs or screenshots; report negative results; unmeasured pairs are not negatives; do not merge labels across datasets.
- Do not commit raw datasets without redistribution permission, or credentials.
- Guard commits: `if ! git commit ...; then exit 1; fi`, so a failed pre-commit hook never leads to tagging/pushing the wrong commit. The end-of-file hook rewrote JSON once, so re-`git add` and commit again.
- After a failed push, verify with `git ls-remote origin refs/heads/<branch>` before retrying (one push disconnected but a retry worked).

## 3. Setting up on a new laptop

**Not in Git** (git-ignored): `data/` (raw datasets), `runs/` (~2.1 GB checkpoints, predictions,
seed runs under `runs/seeds/seed{1..4}`), ESM-2 weights, the evaluation lock. Committed outputs are in
`reports/final/` (v1) and `reports/v2/` (v2). Without `runs/` and `data/` the app's Predict page,
retrospective candidates and seed-study re-evaluation will not work; the unit tests and QUBO tests do.
Recreate artefacts with the pinned scripts (`data/MANIFEST.json` gives sources and digests; see
`docs/REPRODUCIBILITY.md`, `README.md`), or copy `data/` and `runs/` across.

Environment (was): micromamba env `affinitylens`, Python 3.11, linux-64 only. Locks: `locks/` (conda explicit)
and `requirements/*.lock` (hash-pinned pip). Key versions: torch 2.16 (cu132), transformers, streamlit 1.69,
scipy 1.17.1, xgboost, rdkit, altair (bundled with streamlit). **No PyG**: the GNN is pure PyTorch.

```bash
export PATH=$HOME/.local/bin:$PATH MAMBA_ROOT_PREFIX=$HOME/micromamba
micromamba run -n affinitylens pytest -q          # 347 passed, 1 skipped (~60 s)
micromamba run -n affinitylens ruff check src app scripts tests
micromamba run -n affinitylens ruff format --check src app scripts tests
micromamba run -n affinitylens streamlit run app/streamlit_app.py --server.port 8601
```

Hardware used: HP OMEN 16, Ryzen 7 7840HS, RTX 4060 Laptop 8 GB, 16 GB RAM (WSL saw ~7.5 GB). The GPU hit
87-89 C with software thermal slowdown during the KIBA seed training. Protections were not touched.
On a different machine, check VRAM/RAM before the seed study.

Quirks when driving WSL from Windows Git Bash (only relevant if you reuse that setup):
write scripts to a file, copy into WSL and run with `wsl.exe -d Ubuntu-24.04 -- bash -c ...`; foreground
commands time out at ~600 s so run long jobs in the background; `gh` is a Windows binary; Streamlit does
not hot-reload editable-package modules (`affinitylens.ui.*`), so restart the server after editing `src/`.
`OPENSSL_CONF=$HOME/scratch/openssl-nopq.cnf` was a TLS workaround for some downloads (root cause unproven).

## 4. What v2 added (all verified by tests/benchmarks unless noted)

### 4.1 QUBO candidate selection: `src/affinitylens/optimize/`
Full formulation in `docs/QUBO.md`, decision record `docs/decisions/0009-v2-scope-and-qubo.md`.

- Minimise `E(x) = -sum a_i x_i + lambda * sum_{i<j} w_ij x_i x_j + P (sum x - k)^2`.
- `a_i` = (mu - kappa*sigma), min-max scaled to [0,1]. `w_ij = max(0, S_ij - tau)/(1 - tau)` with S the
  Morgan Tanimoto similarity (radius 2, 2048 bits).
- `Q_ii = -a_i + P(1-2k)`, `Q_ij = lambda*w_ij + 2P`, offset `P k^2`.
- Proved-safe penalty: `P = 1.05 * max(max a, lambda * max_i T_i)`, `T_i` = sum of the k-1 largest entries of
  row i of w. Tested by exhaustive search; a negative control with P=0 breaks it.
- Files: `qubo.py` (`utility`, `redundancy_weights`, `safe_penalty`, `Qubo`, `build_qubo`), `solvers.py`,
  `pool.py` (`tanimoto_matrix`, `CandidatePool`, `selection_metrics`, `compare_selectors`), `retrospective.py`
  (pools from held-out cold-drug predictions of two-tower and XGBoost; sigma = half their gap; proteins need >= 40 measured).
- Solvers: exact enumeration (n <= 24), exact k-subsets, MILP (scipy/HiGHS, `y_ij >= x_i+x_j-1`), single-flip SA
  (default sweeps=600, restarts=6), swap-move SA (constraint-preserving, not a pure QUBO solver), simulated quantum
  annealing (**classical path-integral simulation; no quantum hardware, no quantum-advantage claim**).
  Baselines: random, top_k, mmr_greedy, greedy_objective, swap_local_search.
- Benchmark parameters fixed before the run: k = 10% of pool, lambda = 1, tau = 0.4, kappa = 0 (kappa = 1 as sensitivity).
  Scripts: `scripts/benchmark_qubo.py` (309 s, 25 proteins per dataset), `scripts/summarise_qubo.py`.
  Outputs: `reports/v2/qubo_*.csv`, `qubo_meta.json`, `qubo_summary.md`.

### 4.2 Findings (negative results included)
- **KIBA retrospective (25 proteins):** top_k mean measured 12.590, 7.0 top-decile hits, 17.7 redundant pairs.
  Exact MILP: 12.334 [12.092, 12.590], difference -0.256 [-0.394, -0.140], 5.56 hits, 1.5 redundant pairs.
  Davis: top_k 6.284 vs exact 5.941. **Redundancy-aware selection removes near-duplicates but does NOT find more top compounds.**
- MILP proved optimal on 100% of Davis pools and 96% of KIBA pools; 0.018 s at n=320.
- Single-flip SA worse than greedy at scale (gap 6.57 at n=320, greedy 0). Swap-SA gap 0.025 at n=320.
  SQA weakest (gap 8.60). Longer schedules only fixed small instances.
- **Seed study** (`scripts/seed_study.py`, `reports/v2/seed_study_{davis,kiba}.json`): two-tower retrained on seeds 1-4
  on unchanged splits, validation-only hyperparameter selection, paired crossed entity bootstrap (1,000 reps) vs the
  bias baseline. Seed 0 reproduces v1 exactly; seed sd 0.002-0.008, small next to entity-bootstrap width.
  Davis: beats bias 5/5 seeds on random_pair and cold_drug, 0/5 on scaffold, cold_protein, cold_both.
  KIBA: 5/5 on every design except **cold_protein 3/5 (the v1 finding is fragile)**.
  The plain mean-of-5-seeds ensemble had a lower point estimate than every single seed in 9 of 10 cells
  (not tested against the single-seed errors; only the point estimates were compared).
- **Per-fold conformal coverage** varies more than the pooled mean shows (Davis cold-drug two-tower 0.775-0.937).
- Davis scaffold is the same design as cold-drug (68 drugs, 68 scaffolds), only the fold assignment differs
  (per-fold test overlap 7-29%); they are not independent evidence (`docs/SPLITS.md`, `docs/BASELINES.md`).

### 4.3 Inference
`Predictor.predict_many(smiles, sequence, *, drug_known, protein_known) -> (DataFrame, errors dict)` in
`src/affinitylens/infer/predict.py`. Embeds the protein once, uses the regime's ensemble per candidate, bad SMILES go
to `errors`, a bad protein raises `QueryError`. Consistency with `predict` is tested.

### 4.4 App redesign
- `app/streamlit_app.py` (`st.navigation`, default page has no `url_path`) and `app/views/{overview,predict,candidates,results,optimisation,methods}.py`.
- `src/affinitylens/ui/`: `theme.py` (palette, type scale, `contrast()`, labelled callouts Note/Caution/Limitation/Verified, `stat` cards),
  `data.py` (artefact loaders, `MissingArtefactError`, path-safe `_shown`), `charts.py` (Altair: model comparison, coverage, parity, interval, trade-off, scaling, bootstrap CI),
  `chem.py` (RDKit depiction, `nearest_drugs`, protein description). System fonts only. Theme in `.streamlit/config.toml`.
- Screenshots (real, taken from the running app): `docs/screenshots/{overview,predict,candidates,results,optimisation}.jpg`. There is no Methods-page screenshot.
- Browser-found defects already fixed: truncated metric labels, key-value overflow, blank interval chart (mismatched y axes), button text colour.

### 4.5 Tests, CI, docs
- `tests/unit/test_qubo.py` (~51 tests), `tests/unit/test_ui.py` (WCAG >= 4.5 contrast, type scale, chart specs, chem helpers),
  `tests/data/test_phase9_real.py` (AppTest per page, real prediction; needs local artefacts), `tests/unit/test_package_structure.py` (`optimize`, `ui` in `IMPLEMENTED_SUBPACKAGES`; subpackage docstrings must contain "IMPLEMENTED").
- Docs: `docs/V2_RESULTS.md` (main results), `docs/QUBO.md`, `docs/RESEARCH_REVIEW.md` (**written from memory, references not re-fetched; verify before citing**),
  `docs/decisions/0009-...`, updated `README.md`, `STATUS.md`, `docs/ROADMAP.md`, `docs/ARCHITECTURE.md`, `docs/FINAL_RESULTS.md` (v2 addendum).

## 5. v1 reference facts (still true)
- Test results: `reports/final/{davis,kiba}_test_results.json` (`splits[design].rows[row]` has `primary_ci [est, lo, hi]`, `conformal_alpha0.1`, `metrics`; plus `contrasts`).
  `reports/final/registry.json` maps rows to checkpoints. Predictions: `runs/predictions/<ds>/<row>__<split>.parquet` (fold, part, row_idx, pred).
- Headline (two-tower vs bias, sealed test): Davis c_rmse random 0.485 vs 0.732, cold-drug 0.762 vs 0.861;
  KIBA RMSE random 0.409 vs 0.610, cold-drug 0.589 vs 0.790. On unseen entities most of the advantage disappears.
- Known v1 limitations are listed in `STATUS.md` (conflicting labels for identical features, Tobit/AFT losing on c_rmse, GNN gate failed, etc.).

## 6. Not done (why `v2.0` was not tagged)
The mission asked for more than was delivered. Undone:
1. Better prediction engine: no new architectures (cross-attention, new representations, ensembles beyond the seed mean).
2. Uncertainty beyond conformal: no MC-dropout/deep ensembles evaluation.
3. Active learning, residue-level attribution, similarity exploration beyond `nearest_drugs`.
4. Additional datasets (needs licence and label review; no label merging; unmeasured != negative).
5. Research review not re-verified against sources; no MMseqs2/scaffold sensitivity analysis; other models remain single-seed.
6. App: no Methods-page screenshot; Candidates "new compounds" mode lacks a recorded screenshot.

## 7. Suggested next steps (in order)
1. Clone, check out `research/v2-development`, restore `data/` and `runs/`, run the tests (expect 347 passed, 1 skipped).
2. Re-verify the references in `docs/RESEARCH_REVIEW.md` online and fix any that are wrong.
3. Pick one engine improvement, pre-register the comparison (validation-only selection, 5 seeds, entity bootstrap vs bias baseline), run, report even if it loses.
4. Add uncertainty (deep ensemble over the seeds already trained is cheapest) and test coverage per fold.
5. Only then consider external datasets, after a licence review.
6. When the acceptance criteria are met: CI green, clean tree, docs/screenshots current, then tag `v2.0` (annotated) and merge normally. Never force-push.

## 8. Open caveats
- Seed study intervals cover entity resampling, not training-seed variance (seed variance is reported separately).
- Retrospective QUBO pools use predictions of models that never saw the pool drugs (cold-drug folds), so measured values evaluate selection fairly, but k, lambda, tau were fixed by choice, not tuned, and only 25 proteins per dataset were used.
- App infers the known/new regime by exact entity membership.
- Environment is linux-64 only; GitHub Actions are pinned to major tags.
