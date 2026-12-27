# Final test evaluation (Phase 8)

All numbers below come from `reports/final/*_test_results.json`, produced by
`affinitylens train evaluate --dataset {davis,kiba}` (tables rendered by
`scripts/render_final_tables.py`; nothing typed by hand).

## Protocol

* **Evaluation lock.** Development (Phases 3-7) never passed a test index to any model or metric.
  The command loads each pre-specified row's saved per-fold checkpoint (hyperparameters chosen on
  validation only) and writes validation and test predictions; nothing is refit.
  `runs/evaluation_lock.json` records the row set, config digests and git commit; a rerun with a
  different row set is refused. The row set (`train/evaluate.py: PRESPECIFIED_ROWS`) excludes the
  GNN (gate failed, ADR 0008) and ESM-2 150M (no case on validation, docs/ESM2.md).
* **Pooling.** Each test pair appears once per design; the five folds' test pairs are pooled.
* **Uncertainty.** 95 % intervals use a *crossed entity bootstrap* (2,000 replicates): drug groups
  (InChIKey connectivity block) and protein groups (MMseqs2 cluster) are resampled independently,
  pairs weighted by the product. Pairs, folds and the single seed are **not** treated as independent.
  Differences between rows are bootstrapped on the same resampled weights (paired).
  The CI covers entity sampling only, not training-seed or hyperparameter variability (one seed).
* **Davis metrics.** `c_rmse` is the primary metric for Davis. It penalises a censored pair
  (pKd < 5.0) only for predicting above 5.0 and is project-defined; it is not a complete treatment of
  censoring. `exact_rmse`, `censor_ci` and `binder_*` are in the JSON. KIBA is continuous regression only.
* **Conformal.** Split-conformal absolute-residual intervals at 90 %, calibrated on each fold's
  validation set (same grouping design as its test set). For Davis, calibration and coverage use
  exact pairs only. Exchangeability of validation and test *groups* is assumed, not demonstrated, so
  the coverage is reported as an **empirical** result per design, not a guarantee.

## Results

### Davis: `c_rmse` on pooled test pairs, estimate [95 % crossed entity-bootstrap CI]

| row | random_pair | cold_drug | scaffold | cold_protein | cold_both |
|---|---|---|---|---|---|
| bias | 0.732 [0.642, 0.819] | 0.861 [0.740, 0.978] | 0.857 [0.736, 0.973] | 0.795 [0.684, 0.908] | 0.877 [0.744, 1.017] |
| mean | 0.895 [0.764, 1.026] | 0.899 [0.768, 1.029] | 0.901 [0.768, 1.035] | 0.895 [0.764, 1.025] | 0.877 [0.744, 1.017] |
| mlp | 0.497 [0.443, 0.548] | 0.779 [0.681, 0.875] | 0.822 [0.705, 0.941] | 0.793 [0.674, 0.912] | 0.858 [0.729, 0.994] |
| mlp_esm | 0.507 [0.452, 0.558] | 0.784 [0.690, 0.880] | 0.818 [0.704, 0.933] | 0.748 [0.641, 0.864] | 0.849 [0.723, 0.984] |
| mlp_tobit | 0.639 [0.593, 0.686] | 0.939 [0.820, 1.055] | 0.956 [0.839, 1.070] | 0.948 [0.822, 1.083] | 1.023 [0.861, 1.185] |
| ridge | 0.730 [0.640, 0.817] | 0.854 [0.751, 0.956] | 0.859 [0.742, 0.974] | 0.816 [0.714, 0.923] | 0.881 [0.765, 1.004] |
| ridge_exact | 1.192 [1.087, 1.304] | 1.237 [1.145, 1.341] | 1.230 [1.145, 1.315] | 1.218 [1.126, 1.313] | 1.213 [1.147, 1.278] |
| twotower | 0.485 [0.435, 0.532] | 0.762 [0.675, 0.857] | 0.815 [0.707, 0.930] | 0.776 [0.662, 0.889] | 0.850 [0.721, 0.986] |
| twotower_esm | 0.480 [0.429, 0.529] | 0.772 [0.681, 0.868] | 0.825 [0.714, 0.939] | 0.760 [0.658, 0.875] | 0.839 [0.718, 0.971] |
| twotower_tobit | 0.616 [0.571, 0.661] | 0.923 [0.795, 1.053] | 0.951 [0.824, 1.072] | 0.932 [0.803, 1.083] | 1.020 [0.848, 1.192] |
| twotower_tobit_esm | 0.600 [0.554, 0.646] | 0.901 [0.787, 1.015] | 0.936 [0.821, 1.048] | 0.938 [0.776, 1.142] | 0.958 [0.804, 1.113] |
| xgb | 0.554 [0.497, 0.608] | 0.813 [0.718, 0.914] | 0.839 [0.735, 0.947] | 0.793 [0.683, 0.905] | 0.879 [0.750, 1.020] |
| xgb_aft | 0.598 [0.547, 0.648] | 0.864 [0.751, 0.976] | 0.913 [0.798, 1.028] | 0.840 [0.726, 0.960] | 0.933 [0.793, 1.074] |
| xgb_esm | 0.540 [0.484, 0.593] | 0.815 [0.711, 0.924] | 0.831 [0.724, 0.940] | 0.741 [0.643, 0.839] | 0.863 [0.730, 1.001] |
| xgb_exact | 1.031 [0.964, 1.110] | 1.214 [1.155, 1.277] | 1.193 [1.140, 1.248] | 1.196 [1.152, 1.243] | 1.290 [1.236, 1.344] |

Pre-specified contrasts, davis (RMSE difference A − B, negative favours A; * = interval excludes 0):

| contrast | random_pair | cold_drug | scaffold | cold_protein | cold_both |
|---|---|---|---|---|---|
| ESM-2 35M vs AAC/DPC: mlp | +0.010 [-0.002, +0.022] | +0.005 [-0.016, +0.027] | -0.004 [-0.019, +0.011] | -0.045 [-0.091, -0.010] * | -0.009 [-0.044, +0.021] |
| ESM-2 35M vs AAC/DPC: twotower | -0.005 [-0.014, +0.004] | +0.010 [-0.008, +0.031] | +0.010 [-0.011, +0.032] | -0.016 [-0.054, +0.015] | -0.011 [-0.041, +0.018] |
| ESM-2 35M vs AAC/DPC: xgb | -0.014 [-0.023, -0.005] * | +0.001 [-0.028, +0.029] | -0.008 [-0.027, +0.009] | -0.051 [-0.083, -0.024] * | -0.015 [-0.043, +0.008] |
| interaction signal: twotower vs additive bias | -0.248 [-0.322, -0.176] * | -0.098 [-0.172, -0.032] * | -0.042 [-0.110, +0.022] | -0.019 [-0.055, +0.011] | -0.027 [-0.074, +0.012] |
| interaction signal: xgb vs additive bias | -0.179 [-0.255, -0.108] * | -0.047 [-0.108, +0.010] | -0.018 [-0.059, +0.025] | -0.002 [-0.023, +0.016] | +0.002 [-0.029, +0.037] |
| neural vs tree: twotower vs xgb | -0.069 [-0.093, -0.048] * | -0.051 [-0.090, -0.015] * | -0.024 [-0.067, +0.013] | -0.016 [-0.046, +0.006] | -0.029 [-0.071, +0.007] |

Empirical coverage of 90 % split-conformal intervals, davis (calibrated on validation; coverage-weighted mean over 5 folds):

| row | random_pair | cold_drug | scaffold | cold_protein | cold_both |
|---|---|---|---|---|---|
| bias | 0.901 (±1.90) | 0.876 (±2.23) | 0.897 (±2.29) | 0.908 (±2.34) | 0.872 (±2.46) |
| mean | 0.899 (±2.56) | 0.881 (±2.48) | 0.895 (±2.51) | 0.910 (±2.68) | 0.872 (±2.46) |
| mlp | 0.896 (±1.27) | 0.886 (±2.04) | 0.876 (±2.01) | 0.908 (±2.23) | 0.870 (±2.37) |
| mlp_esm | 0.897 (±1.29) | 0.885 (±2.01) | 0.880 (±2.04) | 0.906 (±2.06) | 0.879 (±2.33) |
| mlp_tobit | 0.894 (±1.78) | 0.879 (±2.42) | 0.870 (±2.40) | 0.907 (±2.77) | 0.870 (±2.80) |
| ridge | 0.901 (±1.89) | 0.881 (±2.08) | 0.882 (±2.14) | 0.914 (±2.29) | 0.872 (±2.32) |
| ridge_exact | 0.903 (±1.50) | 0.899 (±1.68) | 0.888 (±1.71) | 0.914 (±1.78) | 0.898 (±1.84) |
| twotower | 0.895 (±1.21) | 0.881 (±1.88) | 0.872 (±1.92) | 0.912 (±2.24) | 0.871 (±2.35) |
| twotower_esm | 0.895 (±1.19) | 0.879 (±1.87) | 0.870 (±1.95) | 0.907 (±2.02) | 0.880 (±2.31) |
| twotower_tobit | 0.893 (±1.68) | 0.871 (±2.40) | 0.868 (±2.44) | 0.910 (±2.70) | 0.876 (±2.87) |
| twotower_tobit_esm | 0.892 (±1.63) | 0.872 (±2.36) | 0.874 (±2.38) | 0.889 (±2.49) | 0.882 (±2.73) |
| xgb | 0.896 (±1.40) | 0.905 (±2.13) | 0.867 (±2.10) | 0.904 (±2.27) | 0.874 (±2.39) |
| xgb_aft | 0.895 (±1.62) | 0.888 (±2.29) | 0.869 (±2.37) | 0.901 (±2.42) | 0.869 (±2.61) |
| xgb_esm | 0.897 (±1.35) | 0.897 (±2.18) | 0.878 (±2.12) | 0.904 (±1.99) | 0.875 (±2.41) |
| xgb_exact | 0.895 (±1.23) | 0.890 (±1.56) | 0.876 (±1.53) | 0.905 (±1.65) | 0.883 (±1.61) |

### Kiba: `rmse` on pooled test pairs, estimate [95 % crossed entity-bootstrap CI]

| row | random_pair | cold_drug | scaffold | cold_protein | cold_both |
|---|---|---|---|---|---|
| bias | 0.610 [0.570, 0.648] | 0.790 [0.735, 0.841] | 0.792 [0.736, 0.842] | 0.681 [0.641, 0.720] | 0.834 [0.778, 0.895] |
| mean | 0.837 [0.782, 0.888] | 0.837 [0.782, 0.888] | 0.837 [0.783, 0.888] | 0.837 [0.783, 0.887] | 0.834 [0.778, 0.895] |
| mlp | 0.399 [0.380, 0.419] | 0.599 [0.565, 0.632] | 0.674 [0.635, 0.711] | 0.666 [0.623, 0.708] | 0.747 [0.702, 0.792] |
| mlp_esm | 0.410 [0.391, 0.430] | 0.606 [0.572, 0.639] | 0.679 [0.641, 0.716] | 0.691 [0.643, 0.737] | 0.756 [0.714, 0.801] |
| ridge | 0.628 [0.589, 0.664] | 0.894 [0.852, 0.938] | 0.988 [0.947, 1.029] | 0.733 [0.684, 0.776] | 0.927 [0.874, 0.984] |
| twotower | 0.409 [0.390, 0.429] | 0.589 [0.556, 0.621] | 0.657 [0.619, 0.694] | 0.649 [0.610, 0.686] | 0.740 [0.696, 0.785] |
| twotower_esm | 0.410 [0.390, 0.431] | 0.591 [0.558, 0.622] | 0.656 [0.620, 0.692] | 0.672 [0.631, 0.712] | 0.749 [0.708, 0.791] |
| xgb | 0.441 [0.418, 0.463] | 0.584 [0.551, 0.617] | 0.650 [0.614, 0.686] | 0.677 [0.638, 0.714] | 0.752 [0.708, 0.800] |
| xgb_esm | 0.434 [0.412, 0.456] | 0.583 [0.550, 0.615] | 0.651 [0.614, 0.686] | 0.670 [0.629, 0.708] | 0.747 [0.701, 0.794] |

Pre-specified contrasts, kiba (RMSE difference A − B, negative favours A; * = interval excludes 0):

| contrast | random_pair | cold_drug | scaffold | cold_protein | cold_both |
|---|---|---|---|---|---|
| ESM-2 35M vs AAC/DPC: mlp | +0.011 [+0.006, +0.016] * | +0.007 [+0.001, +0.013] * | +0.006 [-0.001, +0.013] | +0.025 [+0.003, +0.046] * | +0.009 [-0.009, +0.030] |
| ESM-2 35M vs AAC/DPC: twotower | +0.001 [-0.004, +0.007] | +0.002 [-0.003, +0.007] | -0.001 [-0.007, +0.005] | +0.023 [+0.003, +0.042] * | +0.009 [-0.008, +0.026] |
| ESM-2 35M vs AAC/DPC: xgb | -0.007 [-0.011, -0.003] * | -0.002 [-0.008, +0.004] | +0.001 [-0.005, +0.007] | -0.007 [-0.029, +0.013] | -0.006 [-0.021, +0.010] |
| interaction signal: twotower vs additive bias | -0.201 [-0.228, -0.172] * | -0.201 [-0.233, -0.168] * | -0.135 [-0.162, -0.109] * | -0.032 [-0.055, -0.010] * | -0.094 [-0.136, -0.059] * |
| interaction signal: xgb vs additive bias | -0.169 [-0.192, -0.145] * | -0.206 [-0.239, -0.173] * | -0.142 [-0.170, -0.115] * | -0.005 [-0.020, +0.011] | -0.082 [-0.111, -0.055] * |
| neural vs tree: twotower vs xgb | -0.032 [-0.041, -0.023] * | +0.005 [-0.006, +0.016] | +0.007 [-0.004, +0.018] | -0.027 [-0.046, -0.010] * | -0.013 [-0.034, +0.006] |

Empirical coverage of 90 % split-conformal intervals, kiba (calibrated on validation; coverage-weighted mean over 5 folds):

| row | random_pair | cold_drug | scaffold | cold_protein | cold_both |
|---|---|---|---|---|---|
| bias | 0.899 (±0.92) | 0.897 (±1.33) | 0.901 (±1.37) | 0.896 (±1.01) | 0.891 (±1.34) |
| mean | 0.902 (±1.38) | 0.901 (±1.39) | 0.905 (±1.43) | 0.892 (±1.32) | 0.891 (±1.34) |
| mlp | 0.900 (±0.61) | 0.897 (±0.94) | 0.903 (±1.11) | 0.896 (±1.01) | 0.894 (±1.16) |
| mlp_esm | 0.900 (±0.63) | 0.895 (±0.95) | 0.902 (±1.11) | 0.891 (±1.03) | 0.890 (±1.16) |
| ridge | 0.898 (±0.96) | 0.902 (±1.45) | 0.896 (±1.60) | 0.898 (±1.13) | 0.896 (±1.47) |
| twotower | 0.900 (±0.62) | 0.897 (±0.93) | 0.904 (±1.08) | 0.896 (±0.97) | 0.895 (±1.14) |
| twotower_esm | 0.900 (±0.63) | 0.895 (±0.93) | 0.905 (±1.09) | 0.891 (±1.01) | 0.889 (±1.13) |
| xgb | 0.899 (±0.67) | 0.897 (±0.91) | 0.906 (±1.08) | 0.896 (±1.02) | 0.894 (±1.16) |
| xgb_esm | 0.899 (±0.67) | 0.901 (±0.92) | 0.904 (±1.07) | 0.893 (±1.01) | 0.895 (±1.17) |

## What the test results support

1. **Interaction signal.** On KIBA, XGBoost and the two-tower network beat the additive-bias baseline
   with intervals excluding zero on every design except cold-protein for XGBoost (-0.005 [-0.020,
   +0.011]); on random pairs the gap is about -0.17 to -0.20 RMSE. On Davis the evidence is
   narrower: it is clear on random pairs (two-tower -0.248), but on **cold-drug only the two-tower
   beats bias** (-0.098 [-0.172, -0.032]; XGBoost's interval includes 0), and on scaffold (the same
   design as cold-drug on Davis, 68 drugs, but a different fold assignment), cold-protein and cold-both no row separates from bias.
2. **Neural versus trees.** The two-tower beats XGBoost on Davis random-pair and cold-drug and on
   KIBA random-pair and cold-protein (intervals exclude 0); it is tied on the other designs.
3. **ESM-2 35M.** On Davis cold-protein, replacing AAC/DPC with ESM-2 improves XGBoost (-0.051
   [-0.083, -0.024]) and the MLP (-0.045 [-0.091, -0.010]); the two-tower improvement is not
   distinguishable from 0. This confirms the validation finding, on 442 kinases. On **KIBA, ESM-2
   does not help and hurts the MLP and two-tower on cold-protein** (+0.025, +0.023, intervals above
   0), again as validation suggested. No claim that ESM-2 helps generally is supported.
4. **Censoring-aware training did not win on `c_rmse`.** Tobit and AFT rows have worse `c_rmse` and
   `exact_rmse` than the plain rows, while `censor_ci` is similar or slightly higher; the
   exact-only rows win `exact_rmse` and lose `c_rmse` as designed. Whether a censoring-aware model
   is better for ranking is not established by these intervals (not a pre-specified contrast).
5. **Cold-both** (about 1,200 Davis test pairs, 4,700 KIBA) has wide intervals; only KIBA shows
   separation from bias. It remains exploratory.
6. **Validation versus test.** The main validation findings recur on test (ESM-2 helps Davis
   cold-protein but not KIBA; neural models at least match XGBoost; additive bias is hard to beat on
   unseen entities). A row-by-row rank correlation between validation and test was not computed.

## Uncertainty calibration

Empirical 90 % coverage ranges from 0.87 to 0.91 on Davis and 0.89 to 0.91 on KIBA across rows and
designs. It is close to nominal but **below 0.90 for several Davis scaffold, cold-drug and cold-both
rows (about 0.87-0.88)**, consistent with validation groups not being perfectly exchangeable with
test groups. Interval half-widths are large relative to the label spread on cold designs (Davis
about 2 pKd units, KIBA about 1 on cold-both); they are marginal, not per-pair adaptive.

## Explanation and error analysis (`reports/final/explain.json`, `scripts/explain_test_results.py`)

* **TreeSHAP block attribution (XGBoost, fold 0, up to 3,000 test pairs).** Mean |SHAP| share:
  Davis protein 48-54 %, descriptors 26-34 %, Morgan 18-20 %; KIBA protein 44-45 %, descriptors
  28-30 %, Morgan 26-27 %. The protein block carries the largest share, consistent with
  protein-level propensity being the dominant signal. Single features are diffuse (top feature
  <= 3.3 % of total); dipeptide composition (e.g. `DPC_CW`) and generic descriptors recur. These are
  associations in the fitted model, not mechanistic claims.
* **Structural novelty (max Tanimoto of each test drug to the fold's training drugs).** On KIBA
  cold-drug, RMSE falls from about 0.71 (similarity < 0.3) to 0.49 (>= 0.6) for both XGBoost and the
  two-tower, so error tracks novelty. On **Davis the relationship is absent or reversed**
  (correlation of similarity with loss 0.0 to 0.1), so Davis error is not explained by drug
  similarity; with 68 drugs the novelty bins hold few entities, so this is weak evidence.
* **Affinity band (random-pair).** Error is largest for the strongest binders: Davis RMSE 0.93 (XGBoost) /
  0.81 (two-tower) for the top half of pKd versus 0.31-0.35 for the censored-dominated lower half;
  KIBA 0.70 / 0.63 in the top quartile versus about 0.28-0.35 elsewhere. Predictions regress toward
  the mean at the extremes.

## Limitations

One seed; the bootstrap covers entity resampling only. Folds share data. Davis conclusions rest on
68 drugs and 442 kinases (379 distinct sequences); KIBA's transformation is unrecoverable so its
scores are not interpretable as affinities. Hyperparameter grids are small. No external dataset
was evaluated, so there is no out-of-distribution evidence.

## v2 addendum

A five-seed study of the two-tower (`docs/V2_RESULTS.md`) shows the KIBA cold-protein advantage over
the bias baseline holds in only 3 of 5 seeds, so that v1 finding is fragile. Per-fold conformal
coverage varies more than the pooled mean suggests (Davis cold-drug two-tower 0.775-0.937).
