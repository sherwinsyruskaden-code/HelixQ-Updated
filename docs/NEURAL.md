# Neural baselines (Phase 5)

**Scope.** Validation splits only; test folds sealed. Models: `mlp` (one MLP on the concatenated
Phase 3 features) and `twotower` (separate drug and protein towers, joint head), bf16 autocast on
the RTX 4060 (peak GPU temperature seen: 64 °C; all models fit in < 1 GB VRAM), AdamW, early
stopping on validation loss, seed 0, grid dropout ∈ {0.1, 0.3}. Davis adds `*_tobit`: exact pairs
use a Gaussian NLL, censored pairs use `-log Φ((5.0 − μ)/σ)` with fixed σ ∈ {0.7, 1.0}
(`configs/neural.yaml`, ADR 0007). Selection metric is as for the classical rows (Davis `c_rmse`,
KIBA RMSE); the neural and classical rows share features, folds and protocol, so they are
directly comparable, with the one-seed caveat that fold spread is descriptive, not a CI.

Neural rows next to the best classical rows (mean ± sd over 5 folds):


### Davis

| split | row | c_rmse | exact_rmse | exact_pearson | censor_ci | binder_auroc | legacy_rmse |
|---|---|---|---|---|---|---|---|
| cold_both | bias | 0.895 ± 0.245 | 1.386 ± 0.308 | nan | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.895 ± 0.245 |
| cold_both | mlp | 0.849 ± 0.252 | 1.347 ± 0.255 | 0.176 ± 0.197 | 0.599 ± 0.077 | 0.65 ± 0.172 | 0.849 ± 0.252 |
| cold_both | mlp_tobit | 0.969 ± 0.296 | 1.63 ± 0.261 | 0.152 ± 0.17 | 0.606 ± 0.073 | 0.65 ± 0.172 | 1.035 ± 0.273 |
| cold_both | twotower | 0.851 ± 0.244 | 1.337 ± 0.23 | 0.142 ± 0.189 | 0.6 ± 0.061 | 0.645 ± 0.176 | 0.851 ± 0.244 |
| cold_both | twotower_tobit | 0.979 ± 0.281 | 1.682 ± 0.195 | 0.174 ± 0.181 | 0.616 ± 0.075 | 0.663 ± 0.186 | 1.06 ± 0.258 |
| cold_both | xgb | 0.858 ± 0.237 | 1.349 ± 0.274 | 0.213 ± 0.133 | 0.592 ± 0.078 | 0.688 ± 0.091 | 0.858 ± 0.237 |
| cold_both | xgb_aft | 0.922 ± 0.238 | 1.524 ± 0.172 | 0.067 ± 0.161 | 0.574 ± 0.087 | 0.627 ± 0.126 | 0.949 ± 0.211 |
| cold_drug | bias | 0.863 ± 0.137 | 1.327 ± 0.166 | 0.233 ± 0.052 | 0.66 ± 0.029 | 0.726 ± 0.049 | 0.863 ± 0.137 |
| cold_drug | mlp | 0.788 ± 0.116 | 1.22 ± 0.116 | 0.386 ± 0.039 | 0.715 ± 0.037 | 0.799 ± 0.038 | 0.788 ± 0.116 |
| cold_drug | mlp_tobit | 0.93 ± 0.124 | 1.508 ± 0.084 | 0.344 ± 0.063 | 0.725 ± 0.037 | 0.802 ± 0.035 | 1.189 ± 0.187 |
| cold_drug | twotower | 0.772 ± 0.098 | 1.151 ± 0.1 | 0.432 ± 0.051 | 0.717 ± 0.036 | 0.815 ± 0.028 | 0.772 ± 0.098 |
| cold_drug | twotower_tobit | 0.914 ± 0.137 | 1.502 ± 0.102 | 0.329 ± 0.039 | 0.721 ± 0.033 | 0.791 ± 0.026 | 1.132 ± 0.175 |
| cold_drug | xgb | 0.824 ± 0.121 | 1.259 ± 0.115 | 0.325 ± 0.073 | 0.69 ± 0.042 | 0.766 ± 0.051 | 0.825 ± 0.121 |
| cold_drug | xgb_aft | 0.868 ± 0.106 | 1.403 ± 0.067 | 0.314 ± 0.092 | 0.696 ± 0.048 | 0.775 ± 0.042 | 0.91 ± 0.097 |
| cold_protein | bias | 0.807 ± 0.074 | 1.342 ± 0.104 | 0.206 ± 0.069 | 0.741 ± 0.018 | 0.743 ± 0.043 | 0.807 ± 0.074 |
| cold_protein | mlp | 0.779 ± 0.076 | 1.302 ± 0.084 | 0.298 ± 0.098 | 0.763 ± 0.025 | 0.803 ± 0.04 | 0.779 ± 0.076 |
| cold_protein | mlp_tobit | 0.943 ± 0.097 | 1.672 ± 0.089 | 0.257 ± 0.094 | 0.767 ± 0.024 | 0.798 ± 0.039 | 1.325 ± 0.039 |
| cold_protein | twotower | 0.771 ± 0.077 | 1.308 ± 0.079 | 0.302 ± 0.071 | 0.764 ± 0.024 | 0.81 ± 0.026 | 0.772 ± 0.077 |
| cold_protein | twotower_tobit | 0.912 ± 0.09 | 1.627 ± 0.083 | 0.262 ± 0.067 | 0.775 ± 0.025 | 0.806 ± 0.029 | 1.25 ± 0.072 |
| cold_protein | xgb | 0.786 ± 0.07 | 1.309 ± 0.094 | 0.269 ± 0.062 | 0.76 ± 0.012 | 0.793 ± 0.026 | 0.786 ± 0.07 |
| cold_protein | xgb_aft | 0.835 ± 0.082 | 1.467 ± 0.104 | 0.252 ± 0.074 | 0.766 ± 0.019 | 0.788 ± 0.032 | 0.901 ± 0.09 |
| random_pair | bias | 0.73 ± 0.011 | 1.143 ± 0.019 | 0.41 ± 0.013 | 0.793 ± 0.006 | 0.862 ± 0.008 | 0.733 ± 0.011 |
| random_pair | mlp | 0.488 ± 0.003 | 0.786 ± 0.01 | 0.752 ± 0.005 | 0.884 ± 0.007 | 0.961 ± 0.002 | 0.488 ± 0.002 |
| random_pair | mlp_tobit | 0.638 ± 0.018 | 1.105 ± 0.023 | 0.669 ± 0.008 | 0.891 ± 0.006 | 0.955 ± 0.002 | 1.953 ± 0.182 |
| random_pair | twotower | 0.473 ± 0.004 | 0.748 ± 0.014 | 0.767 ± 0.007 | 0.881 ± 0.004 | 0.963 ± 0.002 | 0.476 ± 0.004 |
| random_pair | twotower_tobit | 0.613 ± 0.023 | 1.053 ± 0.041 | 0.691 ± 0.004 | 0.898 ± 0.005 | 0.961 ± 0.003 | 1.95 ± 0.106 |
| random_pair | xgb | 0.548 ± 0.009 | 0.857 ± 0.02 | 0.701 ± 0.008 | 0.864 ± 0.004 | 0.945 ± 0.004 | 0.549 ± 0.008 |
| random_pair | xgb_aft | 0.595 ± 0.017 | 1.018 ± 0.031 | 0.674 ± 0.015 | 0.876 ± 0.007 | 0.943 ± 0.007 | 0.963 ± 0.023 |
| scaffold | bias | 0.832 ± 0.059 | 1.312 ± 0.092 | 0.204 ± 0.147 | 0.638 ± 0.028 | 0.683 ± 0.085 | 0.832 ± 0.059 |
| scaffold | mlp | 0.767 ± 0.086 | 1.209 ± 0.096 | 0.376 ± 0.108 | 0.716 ± 0.047 | 0.795 ± 0.062 | 0.767 ± 0.086 |
| scaffold | mlp_tobit | 0.894 ± 0.084 | 1.499 ± 0.159 | 0.277 ± 0.16 | 0.718 ± 0.053 | 0.772 ± 0.087 | 1.212 ± 0.311 |
| scaffold | twotower | 0.769 ± 0.068 | 1.164 ± 0.059 | 0.364 ± 0.098 | 0.714 ± 0.031 | 0.801 ± 0.045 | 0.769 ± 0.068 |
| scaffold | twotower_tobit | 0.874 ± 0.072 | 1.498 ± 0.107 | 0.294 ± 0.146 | 0.714 ± 0.041 | 0.781 ± 0.072 | 1.076 ± 0.053 |
| scaffold | xgb | 0.786 ± 0.035 | 1.217 ± 0.049 | 0.307 ± 0.181 | 0.666 ± 0.071 | 0.742 ± 0.097 | 0.786 ± 0.035 |
| scaffold | xgb_aft | 0.862 ± 0.084 | 1.465 ± 0.113 | 0.309 ± 0.158 | 0.69 ± 0.057 | 0.759 ± 0.085 | 0.911 ± 0.098 |

### KIBA (continuous regression only)

| split | row | rmse | mae | pearson | spearman | ci |
|---|---|---|---|---|---|---|---|
| cold_both | bias | 0.809 ± 0.066 | 0.59 ± 0.031 | nan | nan | 0.5 ± 0.0 |
| cold_both | mlp | 0.728 ± 0.056 | 0.523 ± 0.042 | 0.436 ± 0.013 | 0.369 ± 0.033 | 0.637 ± 0.013 |
| cold_both | twotower | 0.716 ± 0.052 | 0.519 ± 0.036 | 0.455 ± 0.027 | 0.39 ± 0.043 | 0.646 ± 0.015 |
| cold_both | xgb | 0.738 ± 0.055 | 0.54 ± 0.039 | 0.405 ± 0.04 | 0.365 ± 0.033 | 0.636 ± 0.013 |
| cold_drug | bias | 0.788 ± 0.047 | 0.515 ± 0.025 | 0.334 ± 0.017 | 0.438 ± 0.02 | 0.662 ± 0.008 |
| cold_drug | mlp | 0.603 ± 0.036 | 0.378 ± 0.019 | 0.697 ± 0.015 | 0.68 ± 0.015 | 0.772 ± 0.007 |
| cold_drug | twotower | 0.596 ± 0.032 | 0.374 ± 0.018 | 0.702 ± 0.014 | 0.683 ± 0.022 | 0.774 ± 0.01 |
| cold_drug | xgb | 0.595 ± 0.025 | 0.379 ± 0.011 | 0.703 ± 0.018 | 0.694 ± 0.016 | 0.776 ± 0.007 |
| cold_protein | bias | 0.663 ± 0.036 | 0.477 ± 0.025 | 0.57 ± 0.035 | 0.478 ± 0.017 | 0.683 ± 0.008 |
| cold_protein | mlp | 0.652 ± 0.045 | 0.452 ± 0.026 | 0.592 ± 0.046 | 0.529 ± 0.048 | 0.704 ± 0.021 |
| cold_protein | twotower | 0.634 ± 0.037 | 0.452 ± 0.02 | 0.615 ± 0.044 | 0.543 ± 0.051 | 0.709 ± 0.024 |
| cold_protein | xgb | 0.657 ± 0.038 | 0.467 ± 0.022 | 0.578 ± 0.042 | 0.483 ± 0.039 | 0.684 ± 0.018 |
| random_pair | bias | 0.61 ± 0.006 | 0.406 ± 0.003 | 0.683 ± 0.006 | 0.686 ± 0.005 | 0.77 ± 0.002 |
| random_pair | mlp | 0.398 ± 0.006 | 0.24 ± 0.007 | 0.879 ± 0.004 | 0.869 ± 0.005 | 0.874 ± 0.004 |
| random_pair | twotower | 0.408 ± 0.003 | 0.25 ± 0.001 | 0.873 ± 0.002 | 0.856 ± 0.002 | 0.867 ± 0.002 |
| random_pair | xgb | 0.44 ± 0.004 | 0.282 ± 0.002 | 0.851 ± 0.003 | 0.833 ± 0.003 | 0.848 ± 0.001 |
| scaffold | bias | 0.82 ± 0.065 | 0.533 ± 0.041 | 0.323 ± 0.017 | 0.43 ± 0.028 | 0.658 ± 0.011 |
| scaffold | mlp | 0.702 ± 0.051 | 0.454 ± 0.023 | 0.585 ± 0.096 | 0.595 ± 0.064 | 0.73 ± 0.028 |
| scaffold | twotower | 0.689 ± 0.045 | 0.448 ± 0.021 | 0.6 ± 0.075 | 0.6 ± 0.049 | 0.733 ± 0.021 |
| scaffold | xgb | 0.687 ± 0.042 | 0.449 ± 0.022 | 0.606 ± 0.057 | 0.617 ± 0.027 | 0.738 ± 0.013 |

## Reading the results

* **Davis, legacy-label models:** MLP and two-tower beat XGBoost on `c_rmse` in every design
  except cold-both ties (e.g. random_pair 0.473 vs 0.548; cold_drug 0.772 vs 0.824; scaffold
  0.767 vs 0.786). The cold_protein gap (0.771 vs 0.786) is within one fold-sd, so it is **not**
  a demonstrated improvement. Gains over the additive-bias row on cold splits are modest
  (e.g. cold_protein 0.771 vs 0.807).
* **Tobit is worse on `c_rmse` and `exact_rmse` but not on ranking.** Its `censor_ci` matches or
  slightly exceeds the MSE models on random_pair (0.898 vs 0.881) and cold_protein (0.775 vs
  0.764). `c_rmse` and the Tobit latent mean answer different questions (the former rewards
  clamping censored predictions to ≤ 5.0), and `c_rmse` is also the selection metric, so this is
  a metric/model mismatch to resolve in Phase 8, not proof that censoring-aware training fails.
* **KIBA:** neural models lead on random_pair (MLP 0.398 vs XGBoost 0.440) and, for two-tower, on
  cold_protein (0.634 vs 0.657, under one fold-sd) and cold_both (0.716 vs 0.738, within fold-sd). On
  cold_drug and scaffold they
  are tied with XGBoost within fold-sd. The KIBA caveat from Phase 4 applies: cold_drug is more
  optimistic than scaffold.
* No neural row is shown to generalise to unseen entities beyond what the validation folds
  indicate; no test claim exists yet.

```
affinitylens train baselines --config configs/neural.yaml --dataset davis   # ~15 min on GPU
affinitylens train baselines --config configs/neural.yaml --dataset kiba    # ~25 min on GPU
```
