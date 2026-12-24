# AffinityLens

A leakage-aware benchmark of **drug-target binding-affinity prediction** on the Davis and KIBA
kinase datasets: entity-resolved splits with automated leakage audits, censoring-aware handling of
Davis, a ladder of baselines (mean, additive bias, ridge, XGBoost, MLP, two-tower, frozen ESM-2, a
gated GNN), a single sealed test evaluation with entity-level bootstrap intervals, and a small
Streamlit demo that serves real checkpoints.

**Status: all ten phases implemented (see [STATUS.md](STATUS.md)).** Every number in `docs/` is
produced by code in this repository from the outputs under `reports/final/` or `runs/`. This is a
research benchmark, not a tool for decisions about real compounds.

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

## Documents

| | |
|---|---|
| [docs/PROJECT_HANDOVER.md](docs/PROJECT_HANDOVER.md) | end-to-end account of the project, decisions and limits |
| [docs/METHODOLOGY.md](docs/METHODOLOGY.md), [docs/SPLITS.md](docs/SPLITS.md) | binding methodology; entity resolution and splits |
| [docs/DATA_AUDIT.md](docs/DATA_AUDIT.md), [data/DATA_CARD.md](data/DATA_CARD.md) | dataset provenance and verified findings |
| [docs/BASELINES.md](docs/BASELINES.md), [docs/NEURAL.md](docs/NEURAL.md), [docs/ESM2.md](docs/ESM2.md), [docs/GNN.md](docs/GNN.md) | validation-stage results per phase |
| [docs/FINAL_RESULTS.md](docs/FINAL_RESULTS.md) | the sealed test evaluation |
| [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md), [docs/ROADMAP.md](docs/ROADMAP.md), [docs/decisions/](docs/decisions/) | design, phases and tags, ADRs |
| [docs/ENVIRONMENT.md](docs/ENVIRONMENT.md), [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md) | setup and the reproducibility audit |

## Reproduce

Requires WSL2/Linux, micromamba, and for the neural and ESM rows an NVIDIA GPU (developed on an
RTX 4060 Laptop, 8 GB). Details: [docs/ENVIRONMENT.md](docs/ENVIRONMENT.md).

```bash
git clone https://github.com/sherwinsyruskaden-code/AffinityLens && cd AffinityLens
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
app/              Streamlit demo
configs/          experiment YAML (classical, neural, esm, esm150, gnn)
data/             git-ignored; provenance in MANIFEST.json and DATA_CARD.md
docs/             methodology, results, ADRs
reports/final/    committed test results (JSON), rendered tables, explain.json, registry.json
scripts/          fetchers (raw data, ChEMBL, ESM-2), table rendering, explanation, registry
src/affinitylens/ data, features, models, train, metrics, stats, uncertainty, explain, registry, infer
tests/            unit, leakage controls, real-data (`-m data`), stack and GPU checks
```

## Data and licence

Raw datasets (DeepDTA repository, no upstream licence) and ChEMBL pages are fetched, never
committed. ESM-2 weights (MIT) are fetched and digest-verified, never committed. No licence has been
chosen for this repository's code; until one is added, all rights are reserved by the author.
