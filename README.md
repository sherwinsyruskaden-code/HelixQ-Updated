# HelixQ

A leakage-aware benchmark of **drug-target binding-affinity prediction** on the Davis and KIBA
kinase datasets: entity-resolved splits with automated leakage audits, censoring-aware handling of
Davis, a ladder of baselines (mean, additive bias, ridge, XGBoost, MLP, two-tower, frozen ESM-2, a
gated GNN), a single sealed test evaluation with entity-level bootstrap intervals, and a small
Streamlit demo that serves real checkpoints.

**Status: v1.0 (tag `v1.0`) is the immutable ten-phase release; v2 work is on
`research/v2-development` (see [docs/V2_RESULTS.md](docs/V2_RESULTS.md) and [STATUS.md](STATUS.md)).**
Every number in `docs/` is produced by code in this repository from the outputs under
`reports/` or `runs/`. This is a research benchmark, not a tool for decisions about real
compounds.

## Discovery platform

The app now starts from a **target protein** instead of a benchmark table: pick a disease
demonstration (COVID-19 Mpro, EGFR, HIV-1 protease, acetylcholinesterase), enter a sequence, or load a
UniProt entry; the platform proposes compounds, filters them, estimates potency with a model trained
on that target's own ChEMBL data, checks novelty and feasibility separately, and returns up to ten
varied candidates with 2D and 3D views, comparison and export. Models are labelled validated or
exploratory by a written rule. Nothing is docked and 3D shapes are not binding poses.
Details, limits and results: [docs/DISCOVERY.md](docs/DISCOVERY.md).
Custom proteins: [docs/CUSTOM_PROTEINS.md](docs/CUSTOM_PROTEINS.md). Architecture, target-support rules, novelty and uncertainty evaluation, QUBO verification and limits: [docs/DISCOVERY_ENGINE.md](docs/DISCOVERY_ENGINE.md). The discovery models predict from chemical structure only; the protein sequence identifies the target and selects the model. Independent validation, variant safeguards, novelty recovery, measurement import, retraining and rollback, and BLAST recovery: [docs/RELIABILITY.md](docs/RELIABILITY.md).

**What the discovery platform is.** A local tool for prioritising candidate molecules for one target
protein at a time. Each target's model is an ensemble of five XGBoost regressors (gradient-boosted
decision trees) that read Morgan fingerprints and calculated properties of a molecule and predict a
measured potency, with a 90 % prediction interval. Candidates are made by recombining fragments of known
actives (BRICS) and checked for validity and structural alerts. The final ten are chosen by an exact
classical solver (mixed-integer linear programming) for a QUBO that trades predicted potency against
structural similarity; no quantum hardware is used and no quantum advantage is claimed.

**Independent validation results (BindingDB, measurements from other publications, models untouched).**

| Target | Result |
|---|---|
| BACE1 | Spearman 0.80, R² 0.59, 90 % intervals covered 84 % (nominal 90 %). 66 % of the records come from one publication. |
| CA2 | Spearman 0.63; weak independent evidence, intervals covered 74 %. Heavily concentrated in a few publications. |
| AChE | Spearman 0.49, R² −0.67; weak independent evidence, intervals covered 56 %. |
| CDK2 | Spearman 0.38; narrowly meets the validation threshold (0.30). |
| EGFR | Spearman 0.21; **failed** independent validation. Predictions are exploratory. |
| HIV-1 protease, SARS-CoV-2 Mpro | Not independently validated: their UniProt entries are polyproteins and the records cannot be separated by chain. |

No successful live NCBI BLAST similarity result was obtained during recorded testing because of
external-service delays. Novelty lookup covers only a limited number of candidates per run. The platform
predicts target-specific activity, not efficacy, toxicity, selectivity or clinical success.

**What it cannot establish.** It does not show that a molecule binds, is active in cells or people, can be
made, or is safe. A model trained for one protein says nothing about another; there is no cross-protein
model. A candidate "not found in checked databases" is not thereby new, and a failed or timed-out lookup
is never reported as an absence. A variant of a protein never inherits the validated status of its
reference. Independent validation exists only for targets where BindingDB records can be separated by
protein and enough remain after removing training publications and compounds; its results, and how much
of the evidence comes from a few publications, are on each results page and in
[docs/RELIABILITY.md](docs/RELIABILITY.md).

**Run the app** (API plus the editorial front end):

```bash
uvicorn affinitylens.api.app:app --port 8800   # then open http://127.0.0.1:8800/
```

Live searches with progress, protein identification from a pasted sequence, the QUBO shortlist
optimiser with adjustable weights, single-molecule prediction, CSV/JSON export and the recorded
benchmark tables are served from `src/affinitylens/api`; interactive docs at `/api/docs`.

## Headline findings (test folds, one seed; intervals are entity-bootstrap 95 % CIs)

Full tables, contrasts and caveats: [docs/FINAL_RESULTS.md](docs/FINAL_RESULTS.md).

* **Most of the signal on random pairs is entity propensity**; a learned interaction adds a lot
  there (KIBA two-tower RMSE 0.409 vs additive-bias 0.610; Davis `c_rmse` 0.485 vs 0.732).
* **Generalisation to unseen entities is much weaker.** On Davis, only the two-tower separates from
  the additive-bias baseline on cold-drug (-0.098 RMSE [-0.172, -0.032]); on cold-protein, scaffold
  and cold-both nothing does. On KIBA the gain survives cold-drug and scaffold.
* **ESM-2 (35M) helps Davis cold-protein** (XGBoost -0.051 [-0.083, -0.024]) **and does not help
  KIBA** (it hurts the neural models on cold-protein). 150M is not better than 35M.
* **A pure-PyTorch GNN failed its pre-registered gate** against a capacity-matched fingerprint
  network on both datasets; it was not carried into the final evaluation.
* **Censoring-aware losses (AFT, Tobit) did not beat plain regression on `c_rmse`.** Davis ceiling
  values are censored (Kd > 10 µM, pKd < 5.0), established from ChEMBL records, not assumed.
* KIBA's transformation constant is unrecoverable, so it is evaluated as continuous regression only.

## What v2 adds

* **Candidate selection as a QUBO** ([docs/QUBO.md](docs/QUBO.md)): budgeted, redundancy-aware
  selection with a proved penalty bound, exact (exhaustive, MILP), annealing and classical
  baselines, benchmarked against measured values on held-out predictions. Finding: the exact
  classical solver is best at these sizes; redundancy-aware selection removes near-duplicates but
  does **not** find more top compounds than ranking; single-flip QUBO annealing is worse than greedy;
  simulated quantum annealing (a CPU simulation) is weakest. No quantum-advantage claim.
* **Training-seed replication** of the two-tower comparison ([docs/V2_RESULTS.md](docs/V2_RESULTS.md)).
* **A rebuilt interface**: prediction workspace, candidate selection with export, model results with
  per-fold calibration, optimisation benchmark, methods and limits. Every figure is read from real
  artefacts; missing artefacts produce an explicit message.
* Per-fold conformal coverage, which the v1.0 pooled mean had hidden.

## What the second v2 pass adds

* **Device management** (`src/affinitylens/device.py`, [docs/CUDA.md](docs/CUDA.md)): explicit
  auto/cuda/cpu selection in the app sidebar, no silent fallback, real-kernel CUDA check, VRAM
  guards, bf16 autocast on CUDA only, GPU telemetry, temperature-gated pacing.
  Measured CPU vs CUDA (RTX 4060 Laptop): ESM-2 35M 33x, ESM-2 150M 58x, two-tower inference 14x,
  two-tower training 7.8x (`reports/v2/device_benchmark.json`; CPU timings vary run to run).
* **Optimiser workspace**: choose a pool, k, diversity penalty, uncertainty aversion and solvers; compare
  objective, time and proved-optimal vs heuristic status; export selections. Simulated quantum
  annealing is a classical simulation and was the weakest solver on the example pool.
* **Explanations** (`explain/attribution.py`): occlusion-based fingerprint-bit/atom and residue-window
  attribution. These are model attributions, not biological evidence.
* **Uncertainty studies**: five-seed disagreement and MC dropout against absolute error. Useful on
  KIBA (Spearman about 0.2-0.5), uninformative on Davis. MC dropout is reported on the Results page,
  not offered in Predict.
* **A task-first app**: Home offers three plain tasks (3D shortlist, check a molecule, browse
  candidates); the technical pages sit under "Lab". The **Shortlist in 3D** page picks a target,
  solves for a diverse shortlist (exact solver, proved optimal when it finishes) and draws each
  compound as a rotatable 3D structure. Shapes are RDKit conformers (ETKDG plus MMFF94) of the
  molecule alone, not docked poses; the viewer is a small self-contained script with no external
  libraries. AffinityLens ranks existing or pasted compounds; it does not generate new molecules.
* Dark navigation rail, instrument-style prediction readout and GPU status.

Reproduce: `python scripts/benchmark_device.py`, `scripts/uncertainty_study.py`,
`scripts/mc_dropout_study.py`.

Not done in v2 (with reasons): cross-attention and foundation-model encoders, active
learning, external datasets; the deep ensemble is only the five-seed mean. See [docs/RESEARCH_REVIEW.md](docs/RESEARCH_REVIEW.md).

## Documents

| | |
|---|---|
| [docs/PROJECT_HANDOVER.md](docs/PROJECT_HANDOVER.md) | end-to-end account of the project, decisions and limits |
| [docs/METHODOLOGY.md](docs/METHODOLOGY.md), [docs/SPLITS.md](docs/SPLITS.md) | binding methodology; entity resolution and splits |
| [docs/DATA_AUDIT.md](docs/DATA_AUDIT.md), [data/DATA_CARD.md](data/DATA_CARD.md) | dataset provenance and verified findings |
| [docs/BASELINES.md](docs/BASELINES.md), [docs/NEURAL.md](docs/NEURAL.md), [docs/ESM2.md](docs/ESM2.md), [docs/GNN.md](docs/GNN.md) | validation-stage results per phase |
| [docs/FINAL_RESULTS.md](docs/FINAL_RESULTS.md) | the sealed test evaluation (v1.0) |
| [docs/V2_RESULTS.md](docs/V2_RESULTS.md), [docs/QUBO.md](docs/QUBO.md), [docs/RESEARCH_REVIEW.md](docs/RESEARCH_REVIEW.md) | v2 results, QUBO mathematics, literature and decisions |
| [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md), [docs/ROADMAP.md](docs/ROADMAP.md), [docs/decisions/](docs/decisions/) | design, phases and tags, ADRs |
| [docs/ENVIRONMENT.md](docs/ENVIRONMENT.md), [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md) | setup and the reproducibility audit |

## Reproduce

Requires WSL2/Linux, micromamba, and for the neural and ESM rows an NVIDIA GPU (developed on an
RTX 4060 Laptop, 8 GB). Details: [docs/ENVIRONMENT.md](docs/ENVIRONMENT.md).

```bash
git clone https://github.com/sherwinsyruskaden-code/HelixQ-Updated && cd HelixQ-Updated
make env && make env-ml                 # hash-locked environment (+ torch, transformers, streamlit)
make fetch-data                         # raw Davis/KIBA, checksum-verified (not redistributed)
bash scripts/fetch_chembl_davis.sh      # ChEMBL records establishing Davis censoring
python scripts/fetch_esm2.py esm2_35m   # pinned safetensors weights, SHA-256 verified
affinitylens data prepare               # entities, splits, leakage audit (~40 s)
for ds in davis kiba; do                # validation-only model fitting (several hours in total)
  affinitylens train baselines --dataset $ds
  affinitylens train baselines --dataset $ds --config configs/neural.yaml
  affinitylens train baselines --dataset $ds --config configs/esm.yaml
done
for ds in davis kiba; do affinitylens train evaluate --dataset $ds; done   # opens the sealed test folds
python scripts/render_final_tables.py && python scripts/explain_test_results.py
python scripts/build_registry.py && make app
# v2
python scripts/benchmark_qubo.py && python scripts/summarise_qubo.py     # QUBO benchmark (~5 min, CPU)
python scripts/seed_study.py train --dataset davis --seeds 1 2 3 4        # seed replication (GPU)
python scripts/seed_study.py evaluate --dataset davis --seeds 1 2 3 4
```

Optional validation-stage comparisons: `configs/esm150.yaml` (ESM-2 150M) and `configs/gnn.yaml`
(GNN gate; use `--split cold_drug --split scaffold`).

## Command line

```bash
affinitylens data verify | manifest | audit | prepare
affinitylens train baselines --dataset davis --config configs/classical.yaml
affinitylens train report --dataset davis        # validation table
affinitylens train evaluate --dataset kiba       # evaluation lock: the only place test rows are predicted
```

## Repository layout

```
app/              Streamlit workbench (pages in app/views/)
configs/          experiment YAML (classical, neural, esm, esm150, gnn)
data/             git-ignored; provenance in MANIFEST.json and DATA_CARD.md
docs/             methodology, results, ADRs
reports/final/    committed test results (JSON), rendered tables, explain.json, registry.json
scripts/          fetchers (raw data, ChEMBL, ESM-2), table rendering, explanation, registry
src/affinitylens/ data, features, models, train, metrics, stats, uncertainty, explain, registry, infer,
                  optimize (QUBO, solvers), ui (theme, charts, loaders)
tests/            unit, leakage controls, real-data (`-m data`), stack and GPU checks
```

## Data and licence

Raw datasets (DeepDTA repository, no upstream licence) and ChEMBL pages are fetched, never
committed. ESM-2 weights (MIT) are fetched and digest-verified, never committed. No licence has been
chosen for this repository's code; until one is added, all rights are reserved by the author.
