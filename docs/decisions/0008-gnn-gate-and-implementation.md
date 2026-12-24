# 0008. GNN: pure-PyTorch implementation, pre-registered validation gate

* Status: accepted (Phase 7), written **before** any GNN result existed
* Decision:
  * **No torch-geometric.** PyG 2.8.1 does not import under torch 2.16 (ADR 0003 / ENVIRONMENT).
    Rather than downgrade the verified CUDA torch, the GNN is a small GIN-style message-passing
    network written in plain PyTorch (`index_add_` aggregation) over RDKit molecular graphs.
    Atom features only (no bond types), 3 layers, sum+mean readout.
  * **Comparator**: the two-tower fingerprint network with the *same* protein features
    (ESM-2 35M), the same towers' head, the same folds, grids, seed and selection, and a
    parameter count within 25 % of the GNN's; both counts are recorded per run.
  * **Gate** (validation only): the GNN advances to Phase 8 for a dataset only if it beats the
    comparator on the dataset's selection metric in at least 4 of 5 folds on **both** `cold_drug`
    and `scaffold`. Otherwise the report says "GNN not demonstrated to help" and Phase 8 does not
    evaluate it. The gate is not changed after seeing results.
* Why: the GNN's claimed advantage is structure generalisation; unseen-drug splits are where it
  would show. A fair test needs matched capacity and matched protein features.
* Consequences: Davis has 68 drugs, so GNN training there is data-starved and a failed gate is
  informative but not conclusive about GNNs in general. An edge-aware or pretrained GNN is out of
  scope.
