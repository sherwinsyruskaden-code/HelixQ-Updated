# GNN gate (Phase 7)

**Outcome: the gate failed on both datasets. The GNN is not carried into Phase 8 and no claim is
made that a GNN helps here.** Protocol and gate were fixed in
[ADR 0008](decisions/0008-gnn-gate-and-implementation.md) before any GNN result existed.

## What was built

A GIN-style message-passing network in plain PyTorch (no torch-geometric, which does not import
under torch 2.16): 27 atom features, 3 layers of width 96, sum+mean readout, concatenated with a
protein tower on frozen ESM-2 35M embeddings. 255,812 parameters. The comparator is the two-tower
fingerprint network (Morgan counts + RDKit descriptors drug tower) with the same protein features,
folds, grid (dropout 0.1/0.3), seed and selection, width 128: **245,377 parameters (4 % smaller)**.
Validation only; test folds sealed.

## Gate result (validation, mean over 5 folds; GNN better in n of 5 folds)

| Dataset (metric) | Split | GNN | Matched two-tower | GNN better |
|---|---|---|---|---|
| Davis (`c_rmse`) | cold_drug | 0.836 | 0.779 | 0/5 |
| Davis | scaffold | 0.797 | 0.774 | 1/5 |
| Davis | random_pair (informative only) | 0.556 | 0.494 | 0/5 |
| KIBA (RMSE) | cold_drug | 0.643 | 0.618 | 0/5 |
| KIBA | scaffold | 0.717 | 0.711 | 1/5 |

The gate required at least 4 of 5 folds on both cold_drug and scaffold; the GNN reached 0 and 1 on
both datasets. KIBA random_pair was not run to completion (the run was stopped once the two
gate splits were done, to limit GPU load; it is not part of the gate).

## Interpretation and limits

* Under matched capacity, matched protein features and this protocol, the graph encoder is worse
  than fingerprints, including on the unseen-chemotype splits where it was expected to help.
* This is **not** evidence about GNNs in general. This network is small, edge-agnostic (no bond
  types), has no pretraining and was tuned over two dropout values; Davis has only 68 drugs.
  The hypothesis "a stronger or pretrained GNN improves unseen-drug prediction" is **untested**.
* The GNN code, tests and results remain in the repository for transparency; the GNN rows are
  excluded from the frozen evaluation row set (`train/evaluate.py`).
