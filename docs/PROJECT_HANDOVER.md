# Project handover

An end-to-end account of AffinityLens for someone who has not followed its development.

## 1. Purpose and scope

Question: how well can binding affinity be predicted for the kinase datasets Davis and KIBA, and
how much of that survives when the drug, the protein or both are unseen? The point of the project
is the *rigour* of the answer: entity-resolved splits, audited leakage, honest censoring, a sealed
test evaluation and uncertainty that respects repeated entities. It is separate from an earlier
prototype (HelixQ), which was not touched.

## 2. Hypotheses and verdicts

| Hypothesis | Verdict |
|---|---|
| H1 Learned interaction beats additive entity bias on random pairs | **Supported** on both datasets |
| H2 ...and on unseen drugs / proteins | **Partly**: KIBA yes (cold-drug, scaffold; cold-protein only two-tower); Davis only two-tower on cold-drug; none on Davis cold-protein, scaffold, cold-both |
| H3 Frozen ESM-2 helps unseen proteins | **Davis only** (XGBoost -0.051, MLP -0.045 RMSE); not on KIBA, where it hurts the neural models |
| H4 Larger ESM-2 (150M) helps further | Not supported (<= 0.01 difference) |
| H5 A GNN beats a capacity-matched fingerprint network on unseen drugs | **Gate failed** (0-1 of 5 folds, both datasets); stronger GNNs untested |
| H6 Censoring-aware training (AFT, Tobit) improves Davis | Not supported on `c_rmse`; ranking (`censor_ci`) similar or slightly higher; not a pre-specified test |
| H7 Conformal intervals reach nominal coverage | Approximately (0.87-0.91 vs 0.90), empirical, not guaranteed |

## 3. Data, provenance and decisions

* **Source:** DeepDTA repository pinned to commit `a546a843…`; no upstream licence, so raw data is
  fetched, SHA-256 verified and never committed (`data/MANIFEST.json`, `data/DATA_CARD.md`).
* **Davis:** 68 drugs x 442 kinases (379 distinct sequences, 221 MMseqs2 clusters). All 20,931
  ceiling values are *censored* (Kd > 10 µM, pKd < 5.0), established by matching each drug's 442-value
  multiset to ChEMBL document CHEMBL1908390 (22,400 `>` records at exactly 10,000 nM, none exact).
  9,125 pairs are exact. 4 ChEMBL compounds missing from the benchmark are more censored (83 % vs 70 %).
* **KIBA:** 2,111 x 229, 118,254 observed pairs; the DeepDTA transformed variant (higher = stronger).
  The shift constant is unrecoverable, so **no threshold is used** and only regression is evaluated.
* **Entities:** drugs group by InChIKey connectivity block, proteins by MMseqs2 cluster (0.4 identity,
  0.8 coverage); scaffolds are stereo-free Murcko with singleton acyclic groups. On Davis the
  scaffold split is the same design as cold-drug (68 distinct scaffolds; different fold assignment). Identical-feature entities carry
  conflicting labels (Davis 44.6 % of shared cells), an irreducible error floor.
* **Splits:** 5 designs x 5 folds, seed 0, byte-reproducible; validation carved from the training
  set with the same grouping key; audited by invariants with positive and negative controls.
  Cold-both discards 53-55 % of pairs and is exploratory.

## 4. Models and features

Drug: Morgan count fingerprints (radius 2, 1024 bits, log1p) + all RDKit 2-D descriptors (cached
by content hash). Protein: AAC + DPC + log length (421-d) or frozen ESM-2 (480-d 35M, 640-d 150M;
mean over residues, overlap-averaged 1,022-residue windows for longer sequences).

Rows: `mean`; `bias` (additive drug-group + protein-group, shrinkage grid, zero for unseen);
`ridge`; `xgb` (depth {5, 8}, early stopping on validation); `xgb_exact`, `ridge_exact`;
`xgb_aft` (survival:aft on Kd); `mlp` and `twotower` (AdamW, bf16, early stopping); `*_tobit`
(one-sided Gaussian likelihood for censored pairs); `*_esm` variants; GIN GNN with a matched
two-tower comparator (gate only). Hyperparameters are chosen per (row, split, fold) on validation
only; the selection metric is Davis `c_rmse`, KIBA RMSE.

## 5. Training configuration and hardware

Single seed (0). RTX 4060 Laptop (8 GB VRAM), 16 CPU threads, ~7.5 GB RAM visible to WSL; models
fit in < 1 GB VRAM. GPU temperature peaked at 87 °C (KIBA GNN gate) and no thermal protection was
altered. Runs are resumable (config digest) and logged to a local MLflow SQLite store; checkpoints
total ~2 GB under `runs/models` (git-ignored). Wall time: Davis classical ~35 min, KIBA classical
~55 min, neural ~40 min, ESM ~1 h, GNN gate ~40 min.

## 6. Results

See [FINAL_RESULTS.md](FINAL_RESULTS.md) (test) and [BASELINES](BASELINES.md), [NEURAL](NEURAL.md),
[ESM2](ESM2.md), [GNN](GNN.md) (validation). The main validation findings recur on test (see FINAL_RESULTS point 6); no row-by-row
rank agreement was computed. Uncertainty is a crossed drug-group x protein-group bootstrap; contrasts are paired.

## 7. Process lessons (relevant to trusting the repository)

* Hand-computed and negative-control tests caught real defects: a scaffold-split stereo leak, a
  boolean-cast stereoisomer count, a call-time-bound default in the manifest builder, and an
  off-by-one in the conformal quantile. Real-artefact tests caught a wrong column name in the app.
* A quoted script chained `git tag` after a failed commit twice, creating two mis-tags
  (`v0.6-esm2`, `v0.8-evaluation`). They are documented, not moved; the `.1` tags are correct.
* The ESM-2 repositories were listed under the `biohub` organisation at download time. Revision and
  digest pins fix the bytes used, but the upstream ownership change itself is unverified.

## 8. App

`app/streamlit_app.py` (`make app`). It infers the regime from the query (known / new drug and
protein by exact InChIKey block / sequence), loads the validation-selected row's five fold
checkpoints from `runs/models`, and shows the ensemble mean, a regime-average 90 % half-width, fold
disagreement (explicitly not calibrated) and the sealed test error for that regime. Without the
local artefacts it shows an error, never placeholder output. Tests: `tests/data/test_phase9_real.py`
reproduces a stored fold prediction and drives the app headlessly.

## 9. Reproduction

README "Reproduce"; audit in [REPRODUCIBILITY.md](REPRODUCIBILITY.md).

## 10. Repository history

Tags: `v0.0-setup`, `v0.1-data`, `v0.2-splits`, `v0.3-davis-baselines`, `v0.4-kiba-baselines`,
`v0.5-neural`, `v0.6.1-esm2` (`v0.6-esm2` mis-tag), `v0.7-gnn-gate`, `v0.8.1-evaluation`
(`v0.8-evaluation` mis-tag), `v0.9-app`, `v1.0`. CI (GitHub Actions: ruff, pre-commit, CI-subset
tests without GPU or raw data) passed for every phase commit that has been checked.

## 11. Known bugs and limitations

* One seed; the bootstrap covers entity resampling, not training variance.
* Davis conclusions rest on 68 drugs; Davis cold-drug and scaffold are the same design (different fold assignments); cold-both is small.
* KIBA cold-drug is optimistic (analogues remain in training); quote scaffold for new chemotypes.
* Tobit/AFT rows lose on the project-defined `c_rmse`, which also drives selection; this is a
  metric-model mismatch, not proof that censoring-aware modelling cannot help.
* Conformal coverage is empirical, marginal, and sometimes ~0.87 vs 0.90.
* No external dataset; no pretrained GNN; no seed ensembles; 650M ESM and QUBO extension not done.
* Environment locks are linux-64 only; CI does not run torch, ESM, XGBoost-heavy or real-data tests.

## 12. Honest assessment

The engineering and the statistical discipline are the strong parts: leakage is audited with
negative controls, test data was sealed until one pre-specified command, and every contrast comes
with an interval that respects repeated entities. The scientific yield is modest and mostly
negative or conditional: on Davis the evidence for generalisation beyond entity propensity is weak
(68 drugs), ESM-2 and censoring-aware losses help in narrow settings or not at all, and the GNN
did not earn its place. It is a credible small benchmark and a solid template, not a
state-of-the-art claim; a publication-quality version would need multiple seeds, more datasets,
external validation and stronger structure-aware models.
