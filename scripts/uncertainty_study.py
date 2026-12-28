"""Does five-seed ensemble disagreement track the ensemble's actual error? (v2 uncertainty study)

For each dataset and design, the two-tower predictions of seeds 0..4 (``scripts/seed_study.py``)
give, per held-out pair, a disagreement (sd across seeds) and the error of the seed-mean. Reported:
the rank correlation between disagreement and absolute error, with a crossed drug-group by
protein-group bootstrap interval, and RMSE by disagreement decile. Davis uses uncensored pairs
only (a censored label is a bound, not a value). Nothing here selects a model or a threshold.

    python scripts/uncertainty_study.py --dataset davis kiba
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("seed_study", ROOT / "scripts" / "seed_study.py")
ss = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ss)


def weighted_corr(x: np.ndarray, y: np.ndarray, w: np.ndarray) -> float:
    w = w / w.sum()
    mx, my = (w * x).sum(), (w * y).sum()
    cov = (w * (x - mx) * (y - my)).sum()
    return float(cov / np.sqrt((w * (x - mx) ** 2).sum() * (w * (y - my) ** 2).sum()))


def crossed_rank_corr(sd, err, d, p, n_boot: int, seed: int = 0) -> tuple[float, float, float]:
    """Spearman point estimate and crossed-bootstrap 95 % interval (ranks fixed from the sample)."""
    rx, ry = rankdata(sd), rankdata(err)
    point = weighted_corr(rx, ry, np.ones(len(rx)))
    rng = np.random.default_rng(seed)
    nd, npr = d.max() + 1, p.max() + 1
    reps = []
    for _ in range(n_boot):
        cd = np.bincount(rng.integers(0, nd, nd), minlength=nd)
        cp = np.bincount(rng.integers(0, npr, npr), minlength=npr)
        w = (cd[d] * cp[p]).astype(float)
        if w.sum() > 0:
            reps.append(weighted_corr(rx, ry, w))
    lo, hi = np.percentile(reps, [2.5, 97.5])
    return point, float(lo), float(hi)


def run(dataset: str, seeds: list[int], n_boot: int) -> dict:
    from affinitylens.data.prepare import LABEL_COLUMN, load_prepared
    from affinitylens.train.experiment import load_experiment
    from affinitylens.train.runner import SPLIT_DESIGNS, build_task

    cfg = load_experiment(ROOT / "configs" / "neural.yaml")
    task = build_task(dataset, ROOT / "data", cfg)
    inter = load_prepared(dataset, ROOT / "data" / "processed").interactions
    y_all = inter[LABEL_COLUMN[dataset]].to_numpy(float)
    cens = inter["censored"].to_numpy(bool) if dataset == "davis" else np.zeros(len(inter), bool)
    out = {"dataset": dataset, "seeds": seeds, "n_boot": n_boot, "splits": {}}
    for split in SPLIT_DESIGNS:
        preds = []
        for s in seeds:
            pr = ss.predictions(dataset, s, split, task)
            idx = pr.row_idx.to_numpy()
            preds.append(pr.pred.to_numpy())
        stack = np.vstack(preds)
        mean, sd = stack.mean(0), stack.std(0, ddof=1)
        keep = ~cens[idx]
        err = np.abs(y_all[idx] - mean)
        d = pd.factorize(inter["drug_group"].to_numpy()[idx][keep])[0]
        p = pd.factorize(inter["protein_group"].to_numpy()[idx][keep])[0]
        r, lo, hi = crossed_rank_corr(sd[keep], err[keep], d, p, n_boot)
        deciles = pd.qcut(sd[keep], 10, labels=False, duplicates="drop")
        table = (
            pd.DataFrame({"decile": deciles, "err2": err[keep] ** 2, "sd": sd[keep]})
            .groupby("decile")
            .agg(
                rmse=("err2", lambda v: float(np.sqrt(v.mean()))),
                mean_sd=("sd", "mean"),
                n=("sd", "size"),
            )
            .reset_index()
        )
        out["splits"][split] = {
            "n_pairs": int(keep.sum()),
            "spearman": [r, lo, hi],
            "rmse_all": float(np.sqrt((err[keep] ** 2).mean())),
            "rmse_lowest_half": float(
                np.sqrt((err[keep][sd[keep] <= np.median(sd[keep])] ** 2).mean())
            ),
            "rmse_highest_half": float(
                np.sqrt((err[keep][sd[keep] > np.median(sd[keep])] ** 2).mean())
            ),
            "deciles": table.to_dict(orient="records"),
        }
        print(dataset, split, f"rho={r:.3f} [{lo:.3f},{hi:.3f}]", flush=True)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", nargs="+", default=["davis", "kiba"])
    ap.add_argument("--seeds", nargs="+", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--n-boot", type=int, default=500)
    a = ap.parse_args()
    result = {ds: run(ds, a.seeds, a.n_boot) for ds in a.dataset}
    (ROOT / "reports/v2/uncertainty_study.json").write_text(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
