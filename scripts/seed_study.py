"""Training-seed replication of the Phase 8 two-tower comparison (v2 Phase 5).

Seed 0 is the original v1.0 run (``runs/``). Seeds 1..4 retrain the *same* two-tower grid with a
different initialisation/shuffling seed (splits are unchanged) into ``runs/seeds/seed{s}``;
hyperparameters are chosen on validation within each seed. Evaluation reports, per design, the
spread of the pooled test metric across seeds, the paired contrast with the additive-bias baseline
for each seed (crossed entity bootstrap), and the mean-of-seeds ensemble. No quantity here is used
to select anything; the seed-ensemble rule (plain mean) is fixed in advance.

    python scripts/seed_study.py train --dataset davis --seeds 1 2 3 4
    python scripts/seed_study.py evaluate --dataset davis --seeds 1 2 3 4
"""

from __future__ import annotations

import argparse
import dataclasses
import json
from pathlib import Path

import numpy as np
import pandas as pd

from affinitylens import device
from affinitylens.data.prepare import LABEL_COLUMN, load_prepared, load_split
from affinitylens.models import MODEL_FAMILIES
from affinitylens.stats.bootstrap import crossed_bootstrap, pair_losses, paired_difference
from affinitylens.train.experiment import load_experiment
from affinitylens.train.runner import SPLIT_DESIGNS, build_task, run_baselines

ROOT = Path(__file__).resolve().parents[1]
ROW = "twotower"
PRIMARY = {"davis": "c_sq", "kiba": "sq"}


def seed_dir(seed: int) -> Path:
    return ROOT / "runs" if seed == 0 else ROOT / "runs" / "seeds" / f"seed{seed}"


def train(dataset: str, seeds: list[int]) -> None:
    base = load_experiment(ROOT / "configs" / "neural.yaml")
    for s in seeds:
        device.wait_until_cool(80.0)  # pacing between sequential runs; never touches clocks or fans
        cfg = dataclasses.replace(base, seed=s, name=f"seed{s}")
        run_baselines(
            dataset, cfg, data_dir=ROOT / "data", runs_dir=seed_dir(s), rows=[ROW],
            phase=f"seed{s}",
        )  # fmt: skip
        print(f"{dataset} seed {s} trained", flush=True)


def predictions(dataset: str, seed: int, split: str, task) -> pd.DataFrame:
    """Out-of-fold test predictions of the two-tower for one seed and design."""
    plan = load_split(dataset, split, ROOT / "data" / "processed")
    family = MODEL_FAMILIES["twotower"]
    frames = []
    for entry in plan["fold_indices"]:
        fold = int(entry["fold"])
        model = family.load(seed_dir(seed) / "models" / dataset / ROW / f"{split}_fold{fold}")
        idx = np.asarray(entry["test"], dtype=np.int64)
        frames.append(pd.DataFrame({"row_idx": idx, "pred": model.predict(task, idx)}))
    return pd.concat(frames).sort_values("row_idx").reset_index(drop=True)


def evaluate(dataset: str, seeds: list[int], n_boot: int) -> dict:
    cfg = load_experiment(ROOT / "configs" / "neural.yaml")
    task = build_task(dataset, ROOT / "data", cfg)
    prep = load_prepared(dataset, ROOT / "data" / "processed")
    inter = prep.interactions
    y_all = inter[LABEL_COLUMN[dataset]].to_numpy(float)
    cens = inter["censored"].to_numpy(bool) if dataset == "davis" else None
    key = PRIMARY[dataset]
    out: dict = {"dataset": dataset, "seeds": seeds, "n_boot": n_boot, "splits": {}}
    for split in SPLIT_DESIGNS:
        bias = pd.read_parquet(ROOT / "runs" / "predictions" / dataset / f"bias__{split}.parquet")
        bias = bias[bias.part == "test"].sort_values("row_idx").reset_index(drop=True)
        idx = bias.row_idx.to_numpy()
        y, c = y_all[idx], (cens[idx] if cens is not None else None)
        d = pd.factorize(inter["drug_group"].to_numpy()[idx])[0]
        p = pd.factorize(inter["protein_group"].to_numpy()[idx])[0]
        bias_loss = pair_losses(y, bias.pred.to_numpy(), c)[key]
        per_seed, preds = {}, []
        for s in seeds:
            pr = predictions(dataset, s, split, task)
            assert np.array_equal(pr.row_idx.to_numpy(), idx)
            preds.append(pr.pred.to_numpy())
            loss = pair_losses(y, preds[-1], c)[key]
            diff = paired_difference(loss, bias_loss, d, p, n_boot=n_boot)
            per_seed[str(s)] = {
                "estimate": float(np.sqrt(loss.mean())),
                "vs_bias": [diff.estimate, diff.low, diff.high],
                "excludes_zero": bool(diff.high < 0 or diff.low > 0),
            }
        ens = np.mean(preds, axis=0)
        ens_loss = pair_losses(y, ens, c)[key]
        ci = crossed_bootstrap(ens_loss, d, p, n_boot=n_boot)
        diff = paired_difference(ens_loss, bias_loss, d, p, n_boot=n_boot)
        est = np.array([v["estimate"] for v in per_seed.values()])
        out["splits"][split] = {
            "per_seed": per_seed,
            "mean": float(est.mean()),
            "sd_across_seeds": float(est.std(ddof=1)),
            "min": float(est.min()),
            "max": float(est.max()),
            "seeds_excluding_zero_vs_bias": int(sum(v["excludes_zero"] for v in per_seed.values())),
            "seed_ensemble": [ci.estimate, ci.low, ci.high],
            "seed_ensemble_vs_bias": [diff.estimate, diff.low, diff.high],
            "bias": float(np.sqrt(bias_loss.mean())),
        }
        print(dataset, split, "done", flush=True)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=["train", "evaluate"])
    ap.add_argument("--dataset", choices=["davis", "kiba"], required=True)
    ap.add_argument("--seeds", type=int, nargs="+", required=True)
    ap.add_argument("--n-boot", type=int, default=1000)
    args = ap.parse_args()
    if args.command == "train":
        train(args.dataset, [s for s in args.seeds if s != 0])
    else:
        seeds = sorted(set(args.seeds) | {0})
        res = evaluate(args.dataset, seeds, args.n_boot)
        path = ROOT / "reports" / "v2" / f"seed_study_{args.dataset}.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(res, indent=2))
        print("wrote", path)


if __name__ == "__main__":
    main()
