"""Benchmark candidate selectors (v2 Phase 7).

Parameters are fixed *before* running and are not tuned on any evaluation data:
    k = 10 % of the pool, lam = 1.0, tau = 0.4, kappa = 0 (kappa = 1 reported as sensitivity).

A. Retrospective cold-drug screening. For each sampled target protein the pool is every drug
   measured against it. Scores are the sealed cold-drug out-of-fold *test* predictions of two
   heterogeneous models (two-tower and XGBoost): mu is their mean and sigma half their gap. The
   selected subset is then scored against the *measured* values. No hyperparameter is chosen on
   these data; this is an evaluation of the selectors, not of the predictors.
B. Synthetic scaling with real Morgan similarity structure (random drugs, random scores).
C. Trade-off sweep over lam on the retrospective pools.

Usage: python scripts/benchmark_qubo.py [--out reports/v2]
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from affinitylens.data.prepare import load_prepared
from affinitylens.optimize import CandidatePool, compare_selectors, tanimoto_matrix

ROOT = Path(__file__).resolve().parents[1]
LAM, TAU, KAPPA, FRACTION = 1.0, 0.4, 0.0, 0.10
MODELS = ("twotower", "xgb")
SELECTORS = (
    "random",
    "top_k",
    "mmr_greedy",
    "greedy_objective",
    "swap_local_search",
    "simulated_annealing",
    "simulated_annealing_swap",
    "simulated_quantum_annealing",
    "milp_exact",
)


def pools(dataset: str, n_proteins: int, cap: int, seed: int):
    prep = load_prepared(dataset, ROOT / "data" / "processed")
    label = "pkd" if dataset == "davis" else "kiba_score"
    preds = []
    for model in MODELS:
        p = pd.read_parquet(ROOT / "runs" / "predictions" / dataset / f"{model}__cold_drug.parquet")
        p = p[p.part == "test"].set_index("row_idx")["pred"].rename(model)
        preds.append(p)
    frame = prep.interactions.join(pd.concat(preds, axis=1), how="inner")
    smiles = prep.drugs.set_index("drug_id")["smiles_canonical"]
    counts = frame.groupby("protein_id").size()
    eligible = counts[counts >= 40].index.to_numpy()
    rng = np.random.default_rng(seed)
    chosen = rng.choice(eligible, size=min(n_proteins, len(eligible)), replace=False)
    for pid in sorted(chosen):
        sub = frame[frame.protein_id == pid]
        if len(sub) > cap:
            sub = sub.sample(cap, random_state=seed)
        mu = sub[list(MODELS)].mean(axis=1).to_numpy()
        sigma = (sub[list(MODELS)].max(axis=1) - sub[list(MODELS)].min(axis=1)).to_numpy() / 2
        sim = tanimoto_matrix(smiles.loc[sub.drug_id].tolist())
        yield pid, CandidatePool(sub.drug_id.tolist(), mu, sigma, sim, sub[label].to_numpy(float))


DETERMINISTIC = ("top_k", "mmr_greedy", "greedy_objective", "swap_local_search", "milp_exact")
STOCHASTIC = (
    "random",
    "simulated_annealing",
    "simulated_annealing_swap",
    "simulated_quantum_annealing",
)


def retrospective(dataset: str, n_proteins: int, cap: int, seed: int, kappa: float, lam: float):
    rows = []
    for pid, pool in pools(dataset, n_proteins, cap, seed):
        k = max(5, round(FRACTION * len(pool.ids)))
        runs = [(0, DETERMINISTIC), *[(s, STOCHASTIC) for s in range(5)]]
        for rseed, include in runs:  # deterministic solvers once, stochastic ones on 5 seeds
            _, table, _ = compare_selectors(
                pool, k, kappa=kappa, lam=lam, tau=TAU, seed=rseed, include=include,
                milp_time_limit=15.0,
            )  # fmt: skip
            table.insert(0, "seed", rseed)
            table.insert(0, "n_pool", len(pool.ids))
            table.insert(0, "protein", pid)
            rows.append(table)
    return pd.concat(rows, ignore_index=True)


def scaling(sizes, seeds, dataset="kiba"):
    prep = load_prepared(dataset, ROOT / "data" / "processed")
    smiles = prep.drugs["smiles_canonical"].tolist()
    out = []
    for n in sizes:
        for s in range(seeds):
            rng = np.random.default_rng(1000 * n + s)
            idx = rng.choice(len(smiles), n, replace=False)
            sim = tanimoto_matrix([smiles[i] for i in idx])
            mu = rng.normal(0, 1, n)
            pool = CandidatePool([str(i) for i in idx], mu, np.abs(rng.normal(0.3, 0.1, n)), sim)
            k = max(3, round(FRACTION * n))
            _qubo, table, _sols = compare_selectors(
                pool, k, lam=LAM, tau=TAU, seed=s, include=SELECTORS, milp_time_limit=60.0
            )
            table.insert(0, "seed", s)
            table.insert(0, "n", n)
            out.append(table)
    return pd.concat(out, ignore_index=True)


def tradeoff(dataset: str, n_proteins: int, cap: int, seed: int):
    rows = []
    for pid, pool in pools(dataset, n_proteins, cap, seed):
        k = max(5, round(FRACTION * len(pool.ids)))
        for lam in (0.0, 0.25, 0.5, 1.0, 2.0, 4.0):
            _, table, _ = compare_selectors(
                pool, k, lam=lam, tau=TAU, seed=0,
                include=("top_k", "greedy_objective", "simulated_annealing", "milp_exact"),
                milp_time_limit=15.0,
            )  # fmt: skip
            table.insert(0, "lam", lam)
            table.insert(0, "protein", pid)
            rows.append(table)
    return pd.concat(rows, ignore_index=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "reports" / "v2"))
    ap.add_argument("--proteins", type=int, default=25)
    ap.add_argument("--cap", type=int, default=150)
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    n_prot = 4 if args.quick else args.proteins
    t0 = time.time()
    results = {}
    for ds in ("davis", "kiba"):
        results[f"retro_{ds}"] = retrospective(ds, n_prot, args.cap, 0, KAPPA, LAM)
        results[f"retro_{ds}_kappa1"] = retrospective(
            ds, max(2, n_prot // 2), args.cap, 0, 1.0, LAM
        )
        results[f"tradeoff_{ds}"] = tradeoff(ds, max(2, n_prot // 2), args.cap, 0)
        print(ds, "done", round(time.time() - t0), "s", flush=True)
    results["scaling"] = scaling(
        (20, 40) if args.quick else (20, 40, 80, 160, 320), 2 if args.quick else 5
    )
    print("scaling done", round(time.time() - t0), "s", flush=True)
    for name, df in results.items():
        df.to_csv(out / f"qubo_{name}.csv", index=False)
    meta = {
        "lam": LAM, "tau": TAU, "kappa": KAPPA, "k_fraction": FRACTION, "models": MODELS,
        "n_proteins": n_prot, "pool_cap": args.cap, "seconds": round(time.time() - t0),
    }  # fmt: skip
    (out / "qubo_meta.json").write_text(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
