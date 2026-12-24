"""Final test-set statistics from the predictions written under the evaluation lock."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from affinitylens.data.prepare import LABEL_COLUMN, load_prepared
from affinitylens.metrics.censored import davis_report
from affinitylens.metrics.regression import regression_report
from affinitylens.stats import crossed_bootstrap, pair_losses, paired_difference
from affinitylens.train.runner import SPLIT_DESIGNS
from affinitylens.uncertainty import coverage_report

#: Pre-specified contrasts: (name, A, B); the reported difference is rmse(A) - rmse(B).
CONTRASTS = [
    ("interaction signal: xgb vs additive bias", "xgb", "bias"),
    ("interaction signal: twotower vs additive bias", "twotower", "bias"),
    ("neural vs tree: twotower vs xgb", "twotower", "xgb"),
    ("ESM-2 35M vs AAC/DPC: xgb", "xgb_esm", "xgb"),
    ("ESM-2 35M vs AAC/DPC: mlp", "mlp_esm", "mlp"),
    ("ESM-2 35M vs AAC/DPC: twotower", "twotower_esm", "twotower"),
]
PRIMARY = {"davis": "c_rmse", "kiba": "rmse"}


def _load(dataset: str, data_dir: Path, runs_dir: Path, row: str, split: str):
    path = runs_dir / "predictions" / dataset / f"{row}__{split}.parquet"
    return pd.read_parquet(path) if path.is_file() else None


def evaluate_dataset(
    dataset: str, rows: list[str], *, data_dir: Path, runs_dir: Path, n_boot: int = 2000
) -> dict:
    prepared = load_prepared(dataset, data_dir / "processed")
    inter = prepared.interactions
    label = inter[LABEL_COLUMN[dataset]].to_numpy(dtype=float)
    censored = inter["censored"].to_numpy(bool) if dataset == "davis" else None
    drug_g = inter["drug_group"].to_numpy()
    prot_g = inter["protein_group"].to_numpy()
    primary = PRIMARY[dataset]
    out: dict = {"dataset": dataset, "primary_metric": primary, "n_boot": n_boot, "splits": {}}
    for split in SPLIT_DESIGNS:
        entry: dict = {"rows": {}, "contrasts": {}}
        loss_cache: dict[str, dict] = {}
        ref = None
        for row in rows:
            pred_df = _load(dataset, data_dir, runs_dir, row, split)
            if pred_df is None:
                continue
            test = pred_df[pred_df.part == "test"].sort_values("row_idx")
            idx = test.row_idx.to_numpy()
            pred = test.pred.to_numpy()
            y = label[idx]
            c = censored[idx] if censored is not None else None
            d_codes = pd.factorize(drug_g[idx])[0]
            p_codes = pd.factorize(prot_g[idx])[0]
            metrics = davis_report(y, c, pred) if dataset == "davis" else regression_report(y, pred)
            losses = pair_losses(y, pred, c)
            key = "c_sq" if dataset == "davis" else "sq"
            ci = crossed_bootstrap(losses[key], d_codes, p_codes, n_boot=n_boot)
            record = {"metrics": metrics, "primary_ci": [ci.estimate, ci.low, ci.high]}
            if dataset == "davis":
                ex = crossed_bootstrap(
                    losses["sq"], d_codes, p_codes, mask=losses["exact_mask"], n_boot=n_boot
                )
                record["exact_rmse_ci"] = [ex.estimate, ex.low, ex.high]
            # Conformal: calibrate on this row's validation predictions, fold by fold.
            val = pred_df[pred_df.part == "val"]
            covs = []
            for fold in sorted(pred_df.fold.unique()):
                v = val[val.fold == fold]
                t = pred_df[(pred_df.part == "test") & (pred_df.fold == fold)]
                vy, ty = label[v.row_idx], label[t.row_idx]
                vp, tp = v.pred.to_numpy(), t.pred.to_numpy()
                if censored is not None:  # exact pairs only: a censored label is a bound
                    vk, tk = ~censored[v.row_idx], ~censored[t.row_idx]
                    vy, vp, ty, tp = vy[vk], vp[vk], ty[tk], tp[tk]
                if len(vy) and len(ty):
                    covs.append(coverage_report(vy, vp, ty, tp, alpha=0.1))
            if covs:
                record["conformal_alpha0.1"] = {
                    "empirical_coverage_by_fold": [c_["empirical_coverage"] for c_ in covs],
                    "mean_empirical_coverage": float(
                        np.average(
                            [c_["empirical_coverage"] for c_ in covs],
                            weights=[c_["n_test"] for c_ in covs],
                        )
                    ),
                    "mean_half_width": float(np.mean([c_["interval_half_width"] for c_ in covs])),
                }
            entry["rows"][row] = record
            loss_cache[row] = {"loss": losses[key], "d": d_codes, "p": p_codes, "idx": idx}
            ref = ref or row
        for name, a, b in CONTRASTS:
            if a in loss_cache and b in loss_cache:
                la, lb = loss_cache[a], loss_cache[b]
                if not np.array_equal(la["idx"], lb["idx"]):
                    continue
                diff = paired_difference(la["loss"], lb["loss"], la["d"], la["p"], n_boot=n_boot)
                entry["contrasts"][name] = {
                    "a": a,
                    "b": b,
                    "rmse_a_minus_b": [diff.estimate, diff.low, diff.high],
                    "interval_excludes_zero": bool(diff.high < 0 or diff.low > 0),
                }
        out["splits"][split] = entry
    return out


def write_report(result: dict, directory: Path) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{result['dataset']}_test_results.json"
    path.write_text(json.dumps(result, indent=2, sort_keys=True), encoding="utf-8")
    return path
