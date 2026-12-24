# Reproducibility audit (Phase 10)

Performed on 2026-12-25 against commit `5329d52` (Phase 9) on the development machine
(WSL2 Ubuntu 24.04, RTX 4060 Laptop, the locked environment).

## Procedure

1. `git clone` of the local repository into a fresh directory (no `runs/`, no `data/processed`).
2. Raw data and the ESM-2 35M weights copied in (their digests are verified by `affinitylens data verify`
   and `scripts/fetch_esm2.py`).
3. `affinitylens data prepare`, then SHA-256 over every split file, and byte comparison of
   `interactions.parquet`, against the original working tree.
4. Re-fit five rows on one fold each from scratch in the fresh clone: `mean`, `bias`, `xgb` (Davis
   cold-drug fold 0), `twotower` (GPU, bf16; Davis random-pair fold 0), `xgb_esm` (Davis
   cold-protein fold 0), and compare the selected hyperparameters and every validation metric with
   the original run.

## Result

| Check | Outcome |
|---|---|
| 10 raw files verified against the pinned registry | pass |
| Combined SHA-256 of all 50 split definitions | **identical** (`eeb10525…f07859`) |
| `interactions.parquet`, Davis and KIBA | **byte-identical** |
| Re-fit rows: selected hyperparameters | identical for all five |
| Re-fit rows: validation metrics | **max absolute difference 0.0** for all five, including the GPU two-tower |

## What this does and does not show

* Splits, curated tables and the tested rows are reproducible on this machine from the locked
  environment, including GPU training with fixed seeds, in this run.
* Not tested: a different GPU or driver, a different CPU thread count, other rows or folds, or an
  independent machine. bf16 `index_add_` on GPU (used by the GNN) is known not to be bit-exact.
* The sealed test evaluation is protected by `runs/evaluation_lock.json` (local, git-ignored). Its
  digests and row set are summarised in `docs/FINAL_RESULTS.md`; the committed outputs are
  `reports/final/*.json`.
* The environment (conda explicit lock, hash-pinned pip layers) is linux-64 only.
* The full training pipeline takes several hours (Davis classical ~35 min, KIBA classical ~55 min,
  neural ~40 min, ESM rows ~1 h, GNN gate ~40 min); it was not re-run end to end in a clean clone,
  only the spot checks above.
