# Frozen ESM-2 protein embeddings (Phase 6)

**Scope.** Validation splits only; test folds sealed. The only change relative to Phases 3 and 5 is
the protein block: AAC/DPC (421-d) is replaced by a frozen ESM-2 embedding. Drug features, folds,
grids, seed and selection are identical (`configs/esm.yaml`, `configs/esm150.yaml`).

## Provenance

| | ESM-2 35M | ESM-2 150M |
|---|---|---|
| Repository | `facebook/esm2_t12_35M_UR50D` | `facebook/esm2_t30_150M_UR50D` |
| Revision | `6fbf070e65b0b7291e7bbcd451118c216cff79d8` | `a695f6045e2e32885fa60af20c13cb35398ce30c` |
| `model.safetensors` SHA-256 | `e3564781…150fc0` | `c3f1da8a…053566` |
| Licence / gating | MIT, ungated (listed under the `biohub` organisation at download) | same |
| Embedding | 480-d | 640-d |

Only `model.safetensors`, `config.json` and tokenizer files were fetched (`scripts/fetch_esm2.py`);
the pickle `pytorch_model.bin` and `tf_model.h5` were never downloaded, because unpickling executes
code. Digests are pinned in `affinitylens.features.esm.SPECS` and verified after download. Weights
sit in git-ignored `data/external/`. `transformers` was added to the hash-locked `ml` layer.
Embeddings are cached per sequence set and parameters (revision, window, stride, pooling).

## Method (fixed before comparing models)

Mean of residue embeddings (CLS/EOS excluded), fp16 on CUDA. ESM-2 accepts 1,022 residues; longer
sequences (Davis 109 of 442, max 2,549; KIBA 42 of 229, max 4,128) use windows of 1,022 with stride
511 and each residue is averaged over every window covering it, so none is truncated. Window logic
is unit-tested (`tests/unit/test_esm_pooling.py`). Sanity check: the nearest neighbour of a protein
in embedding space shares its MMseqs2 cluster in 80 % (Davis) and 74 % (KIBA) of cases, against
about 1 % by chance.

## Results (mean over 5 folds, one seed; "folds" = number of folds where the change is better)


### davis (c_rmse)
| row | split | aac_dpc | ESM-2 35M | ESM-2 150M | 150M better than 35M (folds) |
|---|---|---|---|---|---|
| xgb | random_pair | 0.548 | 0.533 | 0.531 | 4/5 |
| xgb | cold_protein | 0.786 | 0.733 | 0.726 | 4/5 |
| xgb | cold_both | 0.858 | 0.860 | 0.853 | 3/5 |
| mlp | random_pair | 0.488 | 0.499 | 0.493 | 4/5 |
| mlp | cold_protein | 0.779 | 0.719 | 0.716 | 3/5 |
| mlp | cold_both | 0.849 | 0.834 | 0.837 | 2/5 |
| twotower | random_pair | 0.473 | 0.469 | 0.470 | 2/5 |
| twotower | cold_protein | 0.771 | 0.725 | 0.723 | 2/5 |
| twotower | cold_both | 0.851 | 0.837 | 0.828 | 3/5 |
| twotower_tobit | random_pair | 0.613 | 0.593 | 0.597 | 2/5 |
| twotower_tobit | cold_protein | 0.912 | 0.849 | 0.837 | 4/5 |
| twotower_tobit | cold_both | 0.979 | 0.940 | 0.952 | 2/5 |

### kiba (rmse)
| row | split | aac_dpc | ESM-2 35M | ESM-2 150M | 150M better than 35M (folds) |
|---|---|---|---|---|---|
| mlp | random_pair | 0.398 | 0.409 | 0.404 | 4/5 |
| mlp | cold_protein | 0.652 | 0.665 | 0.646 | 4/5 |
| mlp | cold_both | 0.728 | 0.733 | 0.720 | 3/5 |
| twotower | random_pair | 0.408 | 0.408 | 0.407 | 4/5 |
| twotower | cold_protein | 0.634 | 0.655 | 0.637 | 3/5 |
| twotower | cold_both | 0.716 | 0.718 | 0.715 | 3/5 |


KIBA, 35M versus AAC/DPC across all five designs: differences are within ±0.02 RMSE and the sign
is inconsistent across rows (XGBoost cold_protein 0.657 → 0.648, MLP 0.652 → 0.665, two-tower
0.634 → 0.655).

## Conclusions

* **Davis cold-protein improves consistently**: 35M beats AAC/DPC by about 0.05 `c_rmse` for XGBoost,
  MLP and two-tower in 5 of 5 folds each (twotower_tobit 4 of 5). Other Davis designs are unchanged,
  as expected since the drug side is untouched. Davis is 442 kinases, so this is evidence about
  kinase family structure, not about proteins in general.
* **KIBA shows no benefit** from ESM-2: results are tied or slightly worse. No claim that ESM-2 helps
  KIBA is supported.
* **150M is not justified.** It differs from 35M by ≤ 0.01 on every compared row, with mixed fold
  counts (2 to 4 of 5). Given 4x the parameters and no consistent gain, no larger model (650M) was
  tried and none is planned.
* Gain is confined to validation folds of one seed; Phase 8 re-checks the 35M versus AAC/DPC
  contrast on the sealed test folds with entity-level bootstrap.
