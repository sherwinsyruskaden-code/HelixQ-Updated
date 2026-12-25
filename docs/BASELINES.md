# Classical baselines: Davis (Phase 3) and KIBA (Phase 4)

**Scope.** Validation-split results only. The outer test folds are sealed until the Phase 8
evaluation lock; nothing here is a test result and none should be quoted as one.
Decisions: [ADR 0007](decisions/0007-classical-baselines-and-selection.md).

## Rows

| Row | Model | Davis label treatment |
|---|---|---|
| `mean` | global mean | ceiling as exact 5.0 (legacy) |
| `bias` | additive drug-group + protein-group bias, shrinkage λ ∈ {0,1,5,20}; unseen entity → 0 | legacy |
| `ridge` | ridge, α ∈ {1,10,100,1000} on Morgan counts + RDKit descriptors + AAC/DPC | legacy |
| `xgb` | XGBoost, depth ∈ {5,8}, early stopping on validation | legacy |
| `ridge_exact`, `xgb_exact` | as above, censored pairs removed from training | exact only |
| `xgb_aft` | XGBoost `survival:aft` (normal, scale ∈ {1,2}); censored pair = Kd in (10 000 nM, ∞) | censored-aware |

Hyperparameters are chosen per (row, split, fold) by validation `c_rmse`. One seed (0), five folds;
**folds are not independent replicates**, so "±" is the across-fold standard deviation of one seed,
a descriptive spread and not a confidence interval.

## Validation results (mean ± sd over 5 folds)

Metric names carry their protocol: `exact_*` on the 9,125 exact pairs only; `c_rmse` penalises a
censored pair only when predicted above pKd 5.0; `censor_ci` is concordance over determinable
pairs; `binder_auroc` is at pKd ≥ 7; `legacy_rmse` treats the ceiling as exact 5.0.

| split | row | c_rmse | exact_rmse | exact_pearson | censor_ci | binder_auroc | legacy_rmse |
|---|---|---|---|---|---|---|---|
| cold_both | bias | 0.895 ± 0.245 | 1.386 ± 0.308 | nan | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.895 ± 0.245 |
| cold_both | mean | 0.895 ± 0.245 | 1.386 ± 0.308 | nan | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.895 ± 0.245 |
| cold_both | ridge | 0.907 ± 0.205 | 1.34 ± 0.224 | 0.095 ± 0.227 | 0.585 ± 0.104 | 0.619 ± 0.197 | 0.91 ± 0.203 |
| cold_both | ridge_exact | 1.211 ± 0.095 | 1.086 ± 0.142 | -0.015 ± 0.193 | 0.526 ± 0.116 | 0.503 ± 0.203 | 1.211 ± 0.095 |
| cold_both | xgb | 0.858 ± 0.237 | 1.349 ± 0.274 | 0.213 ± 0.133 | 0.592 ± 0.078 | 0.688 ± 0.091 | 0.858 ± 0.237 |
| cold_both | xgb_aft | 0.922 ± 0.238 | 1.524 ± 0.172 | 0.067 ± 0.161 | 0.574 ± 0.087 | 0.627 ± 0.126 | 0.949 ± 0.211 |
| cold_both | xgb_exact | 1.263 ± 0.083 | 0.973 ± 0.132 | 0.18 ± 0.122 | 0.547 ± 0.062 | 0.614 ± 0.115 | 1.263 ± 0.083 |
| cold_drug | bias | 0.863 ± 0.137 | 1.327 ± 0.166 | 0.233 ± 0.052 | 0.66 ± 0.029 | 0.726 ± 0.049 | 0.863 ± 0.137 |
| cold_drug | mean | 0.913 ± 0.151 | 1.441 ± 0.179 | nan | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.913 ± 0.151 |
| cold_drug | ridge | 0.855 ± 0.11 | 1.26 ± 0.126 | 0.195 ± 0.086 | 0.678 ± 0.044 | 0.74 ± 0.041 | 0.856 ± 0.11 |
| cold_drug | ridge_exact | 1.206 ± 0.067 | 1.057 ± 0.083 | 0.183 ± 0.028 | 0.603 ± 0.06 | 0.679 ± 0.052 | 1.206 ± 0.067 |
| cold_drug | xgb | 0.824 ± 0.121 | 1.259 ± 0.115 | 0.325 ± 0.073 | 0.69 ± 0.042 | 0.766 ± 0.051 | 0.825 ± 0.121 |
| cold_drug | xgb_aft | 0.868 ± 0.106 | 1.403 ± 0.067 | 0.314 ± 0.092 | 0.696 ± 0.048 | 0.775 ± 0.042 | 0.91 ± 0.097 |
| cold_drug | xgb_exact | 1.158 ± 0.068 | 0.969 ± 0.071 | 0.335 ± 0.081 | 0.621 ± 0.059 | 0.722 ± 0.068 | 1.158 ± 0.068 |
| cold_protein | bias | 0.807 ± 0.074 | 1.342 ± 0.104 | 0.206 ± 0.069 | 0.741 ± 0.018 | 0.743 ± 0.043 | 0.807 ± 0.074 |
| cold_protein | mean | 0.896 ± 0.087 | 1.511 ± 0.1 | nan | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.896 ± 0.087 |
| cold_protein | ridge | 0.824 ± 0.056 | 1.332 ± 0.056 | 0.225 ± 0.072 | 0.723 ± 0.016 | 0.759 ± 0.028 | 0.831 ± 0.056 |
| cold_protein | ridge_exact | 1.196 ± 0.05 | 1.093 ± 0.074 | 0.223 ± 0.084 | 0.618 ± 0.029 | 0.676 ± 0.047 | 1.197 ± 0.05 |
| cold_protein | xgb | 0.786 ± 0.07 | 1.309 ± 0.094 | 0.269 ± 0.062 | 0.76 ± 0.012 | 0.793 ± 0.026 | 0.786 ± 0.07 |
| cold_protein | xgb_aft | 0.835 ± 0.082 | 1.467 ± 0.104 | 0.252 ± 0.074 | 0.766 ± 0.019 | 0.788 ± 0.032 | 0.901 ± 0.09 |
| cold_protein | xgb_exact | 1.197 ± 0.056 | 1.01 ± 0.058 | 0.324 ± 0.061 | 0.645 ± 0.032 | 0.735 ± 0.042 | 1.197 ± 0.056 |
| random_pair | bias | 0.73 ± 0.011 | 1.143 ± 0.019 | 0.41 ± 0.013 | 0.793 ± 0.006 | 0.862 ± 0.008 | 0.733 ± 0.011 |
| random_pair | mean | 0.898 ± 0.015 | 1.475 ± 0.019 | nan | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.898 ± 0.015 |
| random_pair | ridge | 0.728 ± 0.011 | 1.137 ± 0.02 | 0.41 ± 0.011 | 0.796 ± 0.006 | 0.862 ± 0.007 | 0.731 ± 0.011 |
| random_pair | ridge_exact | 1.19 ± 0.015 | 0.935 ± 0.01 | 0.456 ± 0.011 | 0.665 ± 0.006 | 0.8 ± 0.008 | 1.191 ± 0.015 |
| random_pair | xgb | 0.548 ± 0.009 | 0.857 ± 0.02 | 0.701 ± 0.008 | 0.864 ± 0.004 | 0.945 ± 0.004 | 0.549 ± 0.008 |
| random_pair | xgb_aft | 0.595 ± 0.017 | 1.018 ± 0.031 | 0.674 ± 0.015 | 0.876 ± 0.007 | 0.943 ± 0.007 | 0.963 ± 0.023 |
| random_pair | xgb_exact | 1.027 ± 0.018 | 0.757 ± 0.01 | 0.694 ± 0.009 | 0.704 ± 0.008 | 0.891 ± 0.009 | 1.027 ± 0.018 |
| scaffold | bias | 0.832 ± 0.059 | 1.312 ± 0.092 | 0.204 ± 0.147 | 0.638 ± 0.028 | 0.683 ± 0.085 | 0.832 ± 0.059 |
| scaffold | mean | 0.858 ± 0.079 | 1.405 ± 0.098 | nan | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.858 ± 0.079 |
| scaffold | ridge | 0.822 ± 0.075 | 1.275 ± 0.069 | 0.204 ± 0.133 | 0.681 ± 0.06 | 0.74 ± 0.084 | 0.822 ± 0.075 |
| scaffold | ridge_exact | 1.217 ± 0.05 | 1.034 ± 0.051 | 0.192 ± 0.105 | 0.618 ± 0.064 | 0.693 ± 0.083 | 1.217 ± 0.05 |
| scaffold | xgb | 0.786 ± 0.035 | 1.217 ± 0.049 | 0.307 ± 0.181 | 0.666 ± 0.071 | 0.742 ± 0.097 | 0.786 ± 0.035 |
| scaffold | xgb_aft | 0.862 ± 0.084 | 1.465 ± 0.113 | 0.309 ± 0.158 | 0.69 ± 0.057 | 0.759 ± 0.085 | 0.911 ± 0.098 |
| scaffold | xgb_exact | 1.195 ± 0.073 | 0.949 ± 0.029 | 0.318 ± 0.12 | 0.624 ± 0.048 | 0.725 ± 0.069 | 1.195 ± 0.073 |


## What the numbers do and do not say

* **Entity propensity explains a large share of the signal.** On `random_pair`, additive bias
  (c_rmse 0.730) already beats the mean (0.898); XGBoost (0.548) adds a real interaction signal on
  top. On cold splits the gap to bias shrinks sharply (cold_protein 0.786 vs 0.807; cold_drug
  0.824 vs 0.863), so most of the `random_pair` advantage does not transfer to unseen entities.
* **Cold-both**: bias equals mean by construction (both entities unseen). It has the fewest
  validation pairs and the widest spread; treat it as exploratory.
* **Scaffold ≈ cold_drug** on Davis (68 drugs, 68 scaffolds); not independent evidence. The two
  designs use different fold assignments, but both evaluate held-out subsets of the same 68 drugs,
  so they should not be treated as independent evidence.
* **Label treatments are not interchangeable.** `xgb_exact` has the best `exact_rmse` (it only
  optimises that) but the worst `c_rmse`, since it never sees a ceiling pair and predicts well above
  5.0 for them. Comparing it to `xgb` on a single number would be meaningless.
* **The AFT row did not beat plain XGBoost on `c_rmse`** (e.g. random_pair 0.595 vs 0.548), which is
  also the selection metric and mildly favours models trained to output ≤ 5.0 for the ceiling.
  AFT is slightly ahead on `censor_ci` in random_pair (0.876 vs 0.864) and level elsewhere. Only
  two scales were tried and the log-normal assumption is untested, so this is "no demonstrated
  gain", not evidence that censoring-aware training cannot help.
* No claim is made about unseen-drug or unseen-protein generalisation beyond these validation
  splits until the Phase 8 test evaluation.

## Reproduce

```
affinitylens data prepare
affinitylens train baselines --dataset davis      # ~35 min on 16 CPUs; resumable
affinitylens train report --dataset davis
```

Per-fold JSON: `runs/results/davis/<row>/<split>_fold<k>.json`; models: `runs/models/...`;
MLflow: `runs/mlflow.db` (git-ignored).

# KIBA classical baselines (Phase 4)

**Scope.** Validation splits only; test folds sealed. KIBA is evaluated as **continuous regression
only**: the transformation constant is unrecoverable (STATUS, DATA_AUDIT), so no binding threshold
(12.1 or otherwise) and no classification metric is used or implied. Same rows, features, grids,
seed and selection protocol as Davis, with selection on validation RMSE; there is no censoring
treatment because no censoring evidence exists for the file.

Validation results, mean ± sd over 5 folds of one seed (descriptive, not a confidence interval):

EXIT 0
| split | row | rmse | mae | pearson | spearman | ci |
|---|---|---|---|---|---|---|
| cold_both | bias | 0.809 ± 0.066 | 0.59 ± 0.031 | nan | nan | 0.5 ± 0.0 |
| cold_both | mean | 0.809 ± 0.066 | 0.59 ± 0.031 | nan | nan | 0.5 ± 0.0 |
| cold_both | ridge | 0.911 ± 0.047 | 0.694 ± 0.043 | 0.288 ± 0.019 | 0.262 ± 0.018 | 0.595 ± 0.005 |
| cold_both | xgb | 0.738 ± 0.055 | 0.54 ± 0.039 | 0.405 ± 0.04 | 0.365 ± 0.033 | 0.636 ± 0.013 |
| cold_drug | bias | 0.788 ± 0.047 | 0.515 ± 0.025 | 0.334 ± 0.017 | 0.438 ± 0.02 | 0.662 ± 0.008 |
| cold_drug | mean | 0.836 ± 0.045 | 0.588 ± 0.024 | nan | nan | 0.5 ± 0.0 |
| cold_drug | ridge | 0.9 ± 0.034 | 0.662 ± 0.022 | 0.389 ± 0.012 | 0.421 ± 0.021 | 0.654 ± 0.008 |
| cold_drug | xgb | 0.595 ± 0.025 | 0.379 ± 0.011 | 0.703 ± 0.018 | 0.694 ± 0.016 | 0.776 ± 0.007 |
| cold_protein | bias | 0.663 ± 0.036 | 0.477 ± 0.025 | 0.57 ± 0.035 | 0.478 ± 0.017 | 0.683 ± 0.008 |
| cold_protein | mean | 0.807 ± 0.034 | 0.576 ± 0.023 | nan | nan | 0.5 ± 0.0 |
| cold_protein | ridge | 0.724 ± 0.04 | 0.524 ± 0.03 | 0.475 ± 0.054 | 0.431 ± 0.042 | 0.662 ± 0.017 |
| cold_protein | xgb | 0.657 ± 0.038 | 0.467 ± 0.022 | 0.578 ± 0.042 | 0.483 ± 0.039 | 0.684 ± 0.018 |
| random_pair | bias | 0.61 ± 0.006 | 0.406 ± 0.003 | 0.683 ± 0.006 | 0.686 ± 0.005 | 0.77 ± 0.002 |
| random_pair | mean | 0.835 ± 0.003 | 0.591 ± 0.001 | nan | nan | 0.5 ± 0.0 |
| random_pair | ridge | 0.626 ± 0.007 | 0.424 ± 0.004 | 0.663 ± 0.006 | 0.677 ± 0.005 | 0.765 ± 0.003 |
| random_pair | xgb | 0.44 ± 0.004 | 0.282 ± 0.002 | 0.851 ± 0.003 | 0.833 ± 0.003 | 0.848 ± 0.001 |
| scaffold | bias | 0.82 ± 0.065 | 0.533 ± 0.041 | 0.323 ± 0.017 | 0.43 ± 0.028 | 0.658 ± 0.011 |
| scaffold | mean | 0.866 ± 0.063 | 0.601 ± 0.038 | nan | nan | 0.5 ± 0.0 |
| scaffold | ridge | 1.017 ± 0.053 | 0.749 ± 0.05 | 0.284 ± 0.027 | 0.331 ± 0.034 | 0.619 ± 0.013 |
| scaffold | xgb | 0.687 ± 0.042 | 0.449 ± 0.022 | 0.606 ± 0.057 | 0.617 ± 0.027 | 0.738 ± 0.013 |


* **Interaction signal is real but split-dependent.** `random_pair` XGBoost RMSE 0.440 vs bias 0.610.
  On `cold_protein` it falls to 0.657 vs 0.663, i.e. **no demonstrated gain over the bias baseline
  for unseen protein clusters** with these features; only `cold_drug` and `scaffold` retain a clear
  gap (0.595 vs 0.788; 0.687 vs 0.820).
* **`cold_drug` is more optimistic than `scaffold`** (0.595 vs 0.687): KIBA holds many close
  analogues with different InChIKey connectivity blocks, so a connectivity split still leaves
  structural neighbours in training. Scaffold generalisation is the more defensible claim here.
* **Ridge underperforms the bias baseline on three of five designs** (e.g. cold_drug 0.900 vs
  0.788): a linear model on 1.6k standardised features overfits drug identity.
* Cold-both: bias equals mean by construction; small, exploratory.

```
affinitylens train baselines --dataset kiba      # ~55 min on 16 CPUs; resumable
affinitylens train report --dataset kiba
```
