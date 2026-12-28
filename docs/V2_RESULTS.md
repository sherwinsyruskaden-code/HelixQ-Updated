# v2 results

Everything below is produced by code in this repository: `scripts/benchmark_qubo.py` and
`scripts/summarise_qubo.py` (outputs in `reports/v2/`), and `scripts/seed_study.py`. Numbers are
copied from `reports/v2/qubo_summary.md` and `reports/v2/seed_study_*.json`. The v1.0 results
(`docs/FINAL_RESULTS.md`) are unchanged.

## 1. Candidate selection (QUBO)

Formulation and proofs: [QUBO.md](QUBO.md). Benchmark design (parameters fixed in advance):
`k` = 10 % of the pool, `lambda` = 1, `tau` = 0.4, `kappa` = 0; pools are all drugs measured against
one target protein (25 randomly drawn proteins per dataset, at most 150 drugs per pool); scores are
the sealed **cold-drug out-of-fold test predictions** (mean of two-tower and XGBoost); selections
are scored against the **measured** values. Stochastic selectors use 5 seeds. Intervals are 95 %
bootstrap intervals over proteins, the independent unit.

### Retrospective check, KIBA (25 proteins; higher measured value is better)

| selector | mean measured [95 % CI] | minus top-k [95 % CI] | top-decile hits (of k) | redundant pairs (S > 0.4) | objective gap to exact |
|---|---|---|---|---|---|
| top-k by predicted score | 12.590 [12.282, 12.874] | 0 | 7.00 | 17.7 | 4.36 |
| exact MILP (QUBO optimum) | 12.334 [12.092, 12.590] | -0.256 [-0.394, -0.140] | 5.56 | 1.5 | 0 |
| swap-move annealing | 12.321 [12.078, 12.578] | -0.269 [-0.407, -0.148] | 5.42 | 1.5 | 0.12 |
| single-flip QUBO annealing | 11.979 [11.779, 12.180] | -0.611 [-0.747, -0.480] | 3.28 | 2.1 | 1.92 |
| simulated quantum annealing (CPU simulation) | 11.798 [11.628, 11.965] | -0.792 [-0.944, -0.626] | 2.08 | 3.7 | 3.41 |
| random | 11.629 [11.466, 11.792] | -0.960 [-1.164, -0.751] | 1.33 | 5.8 | 4.89 |

Davis (25 proteins, pools of at most 68 drugs): top-k 6.284 [5.978, 6.625] measured, 2.48 top-decile
hits, 2.76 redundant pairs; exact 5.941 [5.684, 6.241], 1.64 hits, 0.80 redundant pairs (difference
to top-k -0.343 [-0.447, -0.239]). The full tables, including the `kappa` = 1 variant, are in
`reports/v2/qubo_summary.md`.

**What this shows.**

* The exact solver always satisfies the cardinality constraint and was proved optimal by HiGHS on
  all Davis pools and 96 % of KIBA pools; it finishes in about a millisecond to a second.
* **Diversity has a measurable cost in hit rate.** Penalising redundancy removes about 16 redundant
  pairs per KIBA pool but lowers the mean measured value by 0.26 (KIBA score units) and the number of
  top-decile compounds found from 7.0 to 5.6. This benchmark gives **no evidence that
  redundancy-aware selection finds more good compounds** than ranking; it trades some hits for a more
  varied set. Whether variety is worth that depends on how correlated prediction errors are within
  a chemotype, which was not measured here.
* The kappa = 1 variant (prefer confident candidates) left the main conclusions unchanged: the
  diversity cost against top-k, and annealing and simulated quantum annealing as the weakest
  selectors.
* All selectors beat random; none was tuned on these pools.

### Solver comparison

| finding | evidence |
|---|---|
| Exact MILP is fast enough that nothing else is needed at these sizes | n = 320, k = 32: 0.018 s mean, proved optimal on all synthetic instances |
| Single-flip annealing of the penalised QUBO is **worse than plain greedy** | mean objective gap to the best selector at n = 160: 2.56 vs 0.00 for greedy; n = 320: 6.57 vs 0.00 |
| Reason | the cardinality penalty creates barriers of order `P` between feasible sets, while useful differences in utility are much smaller; lengthening the schedule from 150 to 600 sweeps removed the gap on 14-variable instances but not on large ones (probed on separate instances with seeds disjoint from the benchmark) |
| Constraint-preserving swap annealing recovers near-optimal solutions | gap 0.025 at n = 320 (not a QUBO solver) |
| Simulated quantum annealing is the weakest heuristic | gap 8.60 at n = 320; **this is a classical simulation and says nothing about quantum hardware** |
| Greedy on the objective and 1-swap local search match the optimum on most pools | gap 0.000 on all synthetic sizes; 80-84 % of KIBA pools exactly optimal |

So in this study a QUBO formulation is useful as a precise, provable statement of the selection
problem, and the exact classical solver is the right tool at this scale. No result supports
quantum advantage or even an annealing advantage.

### Trade-off in lambda

Sweeping lambda from 0 to 4 moves the exact selection (almost monotonically on KIBA, monotonically on Davis) from the top-k set (KIBA mean
measured 12.855, 15.8 redundant pairs) to a diverse set (12.542, 0.5 pairs); the curve is shown in
the app and in `reports/v2/qubo_summary.md`.

## 2. Training-seed replication of the two-tower comparison

Seed 0 is the v1.0 run; seeds 1-4 retrain the same two-tower grid (`configs/neural.yaml`, row
`twotower`) with a different initialisation and shuffling seed on the **unchanged splits**;
hyperparameters are chosen on validation inside each seed. Per seed, the pooled test metric
(Davis `c_rmse`, KIBA RMSE) is compared with the additive-bias baseline by the same paired crossed
entity bootstrap (1,000 replicates) as v1.0. The five-seed ensemble is the plain mean of the five
predictions (fixed in advance; no weights). `*` = the interval of (two-tower minus bias) excludes 0.
Seed 0 reproduces the v1.0 numbers exactly.

### Davis (`c_rmse`)

| design | bias | seeds 0-4 | mean (sd) | vs bias, seeds with interval excluding 0 | 5-seed ensemble [95 % CI] |
|---|---|---|---|---|---|
| random_pair | 0.732 | 0.485 0.484 0.489 0.485 0.483 | 0.485 (0.002) | 5 of 5 | 0.462 [0.413, 0.510] |
| cold_drug | 0.861 | 0.762 0.762 0.772 0.772 0.774 | 0.768 (0.006) | **5 of 5** | 0.758 [0.664, 0.856] |
| scaffold | 0.857 | 0.815 0.833 0.829 0.818 0.829 | 0.825 (0.008) | 0 of 5 | 0.813 [0.700, 0.932] |
| cold_protein | 0.795 | 0.776 0.773 0.781 0.782 0.780 | 0.778 (0.004) | 0 of 5 | 0.768 [0.652, 0.880] |
| cold_both | 0.877 | 0.850 0.859 0.859 0.854 0.844 | 0.853 (0.006) | 0 of 5 | 0.848 [0.722, 0.990] |

### KIBA (RMSE)

| design | bias | seeds 0-4 | mean (sd) | vs bias, seeds with interval excluding 0 | 5-seed ensemble [95 % CI] |
|---|---|---|---|---|---|
| random_pair | 0.610 | 0.409 0.406 0.408 0.411 0.409 | 0.408 (0.002) | 5 of 5 | 0.380 [0.362, 0.398] |
| cold_drug | 0.790 | 0.589 0.589 0.587 0.589 0.592 | 0.589 (0.002) | 5 of 5 | 0.571 [0.540, 0.603] |
| scaffold | 0.792 | 0.657 0.655 0.656 0.654 0.663 | 0.657 (0.004) | 5 of 5 | 0.640 [0.602, 0.675] |
| cold_protein | 0.681 | 0.649 0.656 0.663 0.652 0.666 | 0.657 (0.007) | **3 of 5** | 0.645 [0.605, 0.682] |
| cold_both | 0.834 | 0.740 0.738 0.736 0.734 0.732 | 0.736 (0.003) | 5 of 5 | 0.726 [0.682, 0.769] |

**What this shows.**

* **Training-seed variance is small next to entity-sampling variance.** The seed-to-seed standard
  deviation of the pooled metric is 0.002-0.008, while the entity-bootstrap 95 % half-widths are
  about 0.02-0.15. The single-seed limitation of v1.0 therefore does not threaten its headline
  contrasts; the dominant uncertainty is which drugs and proteins happen to be held out. (Seed
  variance of the other rows, hyperparameter-grid variance and split-seed variance were not measured.)
* **The v1.0 verdicts replicate.** Davis: the two-tower beats the bias baseline on random pairs and
  cold-drug in 5 of 5 seeds and on no other design in any seed, even though every point estimate is
  below the baseline. KIBA: 5 of 5 on every design except cold-protein.
* **KIBA cold-protein is fragile.** The v1.0 interval excluded zero, but with other seeds it does so
  in only 3 of 5 (difference -0.015 to -0.032). The v1.0 statement that two-tower helps on KIBA
  cold-protein should be read as "small and seed-dependent".
* **A five-seed ensemble helps modestly.** Its point estimate is below the best single seed in 9 of
  10 dataset-design cells (the exception is Davis cold-both), by up to 0.03 RMSE on KIBA random pairs.
  The ensemble interval is not a paired comparison with a single seed, so no significance claim is made.
* All of this is for the two-tower only and for **test** predictions on pre-stated comparisons;
  nothing was selected from it. Thermal note: the GPU reached 87-89 degrees C and engaged its own
  thermal slowdown during the KIBA seeds; no protection was altered.

## 3. Interface verification

The rebuilt interface (`app/`, `src/affinitylens/ui/`) was run in a browser and each page was
exercised: Overview, Predict (a real prediction, 6.50 pKd for the first Davis drug against AAK1,
matching the v1.0 app), Candidate selection (retrospective mode, selection run, exports present),
Model results, Optimisation benchmark and Methods. Automated tests drive every page through
Streamlit's `AppTest` on the real artefacts, check WCAG-AA contrast of every text/background pair,
and verify that missing artefacts produce an explicit message and no output. During browser review
two real defects were found and fixed: a Vega-Lite specification error that left the interval chart
blank, and long values overflowing the key-value panels.

## 4. Per-fold conformal coverage

The v1.0 report quoted pooled mean coverage (0.87-0.91). Per fold it varies much more: the two-tower
on Davis cold-drug ranges from 0.775 to 0.937 across the five folds. The Model results page now plots
every fold. This does not change any v1.0 number; it shows the marginal coverage hides large
fold-to-fold variation when the held-out entities change.

## 5. Not done

Cross-attention and foundation-model encoders, MC dropout, active learning, residue-level
attribution, external datasets (BindingDB, PDBbind, BioSNAP), and a GNN beyond the failed v1.0
gate. See [RESEARCH_REVIEW.md](RESEARCH_REVIEW.md) for why each was left out. Multi-seed training
covers the two-tower only.

## Product upgrade (second v2 pass)

* **Device management and CUDA.** `src/affinitylens/device.py`, `docs/CUDA.md`. CUDA verified by
  execution; measured speedups 7.8x to 58x on four workloads; the device is reported, never silently
  changed.
* **Uncertainty studies** (`scripts/uncertainty_study.py`, `scripts/mc_dropout_study.py`). Five-seed
  disagreement tracks absolute error on KIBA (Spearman 0.20 to 0.50 depending on the design) and
  barely on Davis (-0.08 to 0.09, intervals include zero for cold-drug, cold-protein, cold-both).
  Monte-Carlo dropout from one checkpoint set gives about the same ranking (KIBA 0.21 to 0.51) and
  leaves accuracy unchanged (RMSE differences below 0.003). Neither is a calibrated probability.
* **Explanations.** Occlusion attributions for Morgan bits (mapped to atoms) and sequence segments,
  labelled as model attribution only. Tested on a linear model with known coefficients and a planted
  sequence motif.
* **Interface.** New visual system, six redesigned pages, an Optimiser workspace that runs nine
  selectors on a user-chosen pool and labels each result proved optimal or heuristic.

Not done: new prediction architectures (cross-attention, new molecular representations), active
learning, external datasets. A deep-ensemble variant was already available as the five-seed mean
(`docs/V2_RESULTS.md`, seed study) and is not substituted for the registry models.
