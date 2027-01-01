"""Is Monte-Carlo dropout a better per-pair uncertainty than the five-seed disagreement? (v2)

Uses the *existing* seed-0 two-tower checkpoints; nothing is retrained. For each held-out pair the
dropout sd (T samples, dropout on) is compared with the absolute error of the dropout mean, by
Spearman correlation with a crossed drug-group by protein-group bootstrap interval, next to the
five-seed disagreement from ``reports/v2/uncertainty_study.json``. Also reported: whether the
dropout mean changes accuracy against the deterministic prediction. Davis: uncensored pairs only.

    python scripts/mc_dropout_study.py --dataset davis kiba
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ss, us = _load("seed_study"), _load("uncertainty_study")


def run(dataset: str, n_samples: int, n_boot: int) -> dict:
    from affinitylens.data.prepare import LABEL_COLUMN, load_prepared, load_split
    from affinitylens.models import MODEL_FAMILIES
    from affinitylens.train.experiment import load_experiment
    from affinitylens.train.runner import SPLIT_DESIGNS, build_task

    cfg = load_experiment(ROOT / "configs" / "neural.yaml")
    task = build_task(dataset, ROOT / "data", cfg)
    inter = load_prepared(dataset, ROOT / "data" / "processed").interactions
    y_all = inter[LABEL_COLUMN[dataset]].to_numpy(float)
    cens = inter["censored"].to_numpy(bool) if dataset == "davis" else np.zeros(len(inter), bool)
    family = MODEL_FAMILIES["twotower"]
    prior = json.loads((ROOT / "reports/v2/uncertainty_study.json").read_text())[dataset]
    out = {"dataset": dataset, "n_samples": n_samples, "n_boot": n_boot, "splits": {}}
    for split in SPLIT_DESIGNS:
        plan = load_split(dataset, split, ROOT / "data" / "processed")
        idx_parts, det_parts, mc_mean_parts, mc_sd_parts = [], [], [], []
        for entry in plan["fold_indices"]:
            fold = int(entry["fold"])
            model = family.load(
                ROOT / "runs" / "models" / dataset / "twotower" / f"{split}_fold{fold}"
            )
            idx = np.asarray(entry["test"], dtype=np.int64)
            draws = model.predict_mc(task, idx, n_samples=n_samples, seed=fold)
            idx_parts.append(idx)
            det_parts.append(model.predict(task, idx))
            mc_mean_parts.append(draws.mean(0))
            mc_sd_parts.append(draws.std(0, ddof=1))
        idx = np.concatenate(idx_parts)
        order = np.argsort(idx)
        idx = idx[order]
        det = np.concatenate(det_parts)[order]
        mc_mean = np.concatenate(mc_mean_parts)[order]
        mc_sd = np.concatenate(mc_sd_parts)[order]
        keep = ~cens[idx]
        y = y_all[idx]
        d = pd.factorize(inter["drug_group"].to_numpy()[idx][keep])[0]
        p = pd.factorize(inter["protein_group"].to_numpy()[idx][keep])[0]
        err = np.abs(y - mc_mean)[keep]
        r, lo, hi = us.crossed_rank_corr(mc_sd[keep], err, d, p, n_boot)
        out["splits"][split] = {
            "n_pairs": int(keep.sum()),
            "mc_spearman": [r, lo, hi],
            "five_seed_spearman": prior["splits"][split]["spearman"],
            "rmse_deterministic": float(np.sqrt(((y - det)[keep] ** 2).mean())),
            "rmse_mc_mean": float(np.sqrt(((y - mc_mean)[keep] ** 2).mean())),
            "mean_mc_sd": float(mc_sd[keep].mean()),
        }
        s = out["splits"][split]
        print(
            dataset,
            split,
            f"mc rho={r:.3f} [{lo:.3f},{hi:.3f}] "
            f"5seed rho={s['five_seed_spearman'][0]:.3f} "
            f"rmse det={s['rmse_deterministic']:.3f} mc={s['rmse_mc_mean']:.3f}",
            flush=True,
        )
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", nargs="+", default=["davis", "kiba"])
    ap.add_argument("--samples", type=int, default=30)
    ap.add_argument("--n-boot", type=int, default=500)
    a = ap.parse_args()
    result = {ds: run(ds, a.samples, a.n_boot) for ds in a.dataset}
    (ROOT / "reports/v2/mc_dropout_study.json").write_text(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
