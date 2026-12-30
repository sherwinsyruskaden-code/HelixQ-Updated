# ruff: noqa: N803, N806
"""Compare uncertainty methods for the per-target discovery models on held-out scaffolds.

Protocol (nested, so no calibration compound is ever a test compound):

* outer: scaffold-grouped 5-fold split; every fold is a test set once.
* inner: scaffold-grouped 3-fold split of the outer training set gives out-of-fold predictions that
  calibrate each interval method.
* members: ``--members`` XGBoost models per ensemble (production uses 5; 3 keeps this affordable).

Ensembles:  ``seed``  members differ only in random seed/subsampling (the production setup);
            ``boot``  members are also fitted on bootstrap resamples of the training rows.
Intervals:  ``A`` constant half-width (split conformal, the production method),
            ``B`` locally adaptive: half-width proportional to the ensemble spread,
            ``C`` applicability-domain-aware: separate half-widths for compounds whose nearest
                training neighbour is above or below Tanimoto 0.35.

Pre-set adoption rule (written before running): a variant replaces the production method only if,
pooled over targets, |coverage - 0.90| is no larger, mean width is at most 5 % larger, and the
coverage gap between in-domain and out-of-domain compounds is smaller.
Outputs ``reports/v3/uncertainty_discovery.json`` and ``.md``.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import DataStructs
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
from xgboost import XGBRegressor

from affinitylens.discovery import targetmodel as tm

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "v3"
ALPHA = 0.10
AD = tm.AD_MIN_SIMILARITY


def fit(X, y, n, seed, boot):
    rng = np.random.default_rng(seed)
    out = []
    for i in range(n):
        idx = rng.integers(0, len(y), len(y)) if boot else np.arange(len(y))
        m = XGBRegressor(random_state=seed * 100 + i, **tm.XGB)
        out.append(m.fit(X[idx], y[idx]))
    return out


def max_sim(fps, train_fps):
    return np.array([max(DataStructs.BulkTanimotoSimilarity(f, train_fps)) for f in fps])


def qhat(scores, alpha=ALPHA):
    n = len(scores)
    return float(np.quantile(scores, min(1.0, (1 - alpha) * (n + 1) / n)))


def predict(members, X):
    P = np.vstack([m.predict(X) for m in members])
    return P.mean(0), P.std(0)


def intervals(cal, test):
    """Half-widths of methods A, B, C for the test compounds."""
    r, sd, sim = cal["r"], cal["sd"], cal["sim"]
    out = {"A": np.full(len(test["sd"]), qhat(r))}
    eps = max(1e-3, 0.1 * float(np.median(sd)))
    out["B"] = qhat(r / (sd + eps)) * (test["sd"] + eps)
    hw = np.empty(len(test["sd"]))
    for inside in (True, False):
        cmask, tmask = (sim >= AD) == inside, (test["sim"] >= AD) == inside
        q = qhat(r[cmask]) if cmask.sum() >= 30 else qhat(r)
        hw[tmask] = q
    out["C"] = hw
    return out


def run_target(key, members, seed, say):
    df = pd.read_parquet(ROOT / "data" / "processed" / "targets" / f"{key}.parquet")
    smiles, y = df.smiles.tolist(), df.pact.to_numpy(float)
    X, fps = tm.featurise(smiles), tm.bit_fps(smiles)
    groups = np.array(tm.scaffolds(smiles))
    rows = {f"{e}{m}": [] for e in ("seed", "boot") for m in "ABC"}
    extra = {"seed": {"rmse": [], "rho": []}, "boot": {"rmse": [], "rho": []}}
    for f, (tr, te) in enumerate(GroupKFold(5).split(X, y, groups)):
        t0 = time.time()
        for ens in ("seed", "boot"):
            boot = ens == "boot"
            cal_r, cal_sd, cal_sim = [], [], []
            for itr, ite in GroupKFold(3).split(X[tr], y[tr], groups[tr]):
                a, b = tr[itr], tr[ite]
                mu, sd = predict(fit(X[a], y[a], members, seed, boot), X[b])
                cal_r.append(np.abs(mu - y[b]))
                cal_sd.append(sd)
                cal_sim.append(max_sim([fps[i] for i in b], [fps[i] for i in a]))
            cal = {
                k: np.concatenate(v)
                for k, v in zip(("r", "sd", "sim"), (cal_r, cal_sd, cal_sim), strict=True)
            }
            mu, sd = predict(fit(X[tr], y[tr], members, seed, boot), X[te])
            test = {"sd": sd, "sim": max_sim([fps[i] for i in te], [fps[i] for i in tr])}
            err = np.abs(mu - y[te])
            extra[ens]["rmse"].append(float(np.sqrt(np.mean((mu - y[te]) ** 2))))
            extra[ens]["rho"].append(float(spearmanr(sd, err).statistic))
            ind = test["sim"] >= AD
            for m, hw in intervals(cal, test).items():
                hit = err <= hw
                rows[f"{ens}{m}"].append(
                    {"n": len(te), "cov": float(hit.mean()), "width": float(2 * hw.mean()),
                     "n_in": int(ind.sum()), "cov_in": float(hit[ind].mean()) if ind.any() else None,
                     "n_out": int((~ind).sum()),
                     "cov_out": float(hit[~ind].mean()) if (~ind).any() else None}
                )  # fmt: skip
        say(f"{key} fold {f + 1}/5 done in {time.time() - t0:.0f}s")
    return rows, extra


def pooled(rows):
    n = np.array([r["n"] for r in rows])
    w = n / n.sum()

    def wavg(k, wk="n"):
        vals = [(r[k], r[wk]) for r in rows if r[k] is not None and r[wk]]
        return float(sum(v * c for v, c in vals) / sum(c for _, c in vals)) if vals else None

    return {
        "coverage": float((np.array([r["cov"] for r in rows]) * w).sum()),
        "coverage_min_fold": float(min(r["cov"] for r in rows)),
        "width": float((np.array([r["width"] for r in rows]) * w).sum()),
        "coverage_in_domain": wavg("cov_in", "n_in"), "coverage_out_of_domain": wavg("cov_out", "n_out"),
        "share_out_of_domain": float(sum(r["n_out"] for r in rows) / n.sum()),
    }  # fmt: skip


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--targets",
        nargs="+",
        default=["covid19_mpro", "hiv_protease", "alzheimers_ache", "cancer_egfr"],
    )
    ap.add_argument("--members", type=int, default=3)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    result: dict = {"members": a.members, "alpha": ALPHA, "ad_threshold": AD, "targets": {}}
    for key in a.targets:
        rows, extra = run_target(key, a.members, a.seed, lambda s: print(s, flush=True))
        result["targets"][key] = {
            "intervals": {k: pooled(v) for k, v in rows.items()},
            "ensembles": {e: {"rmse": float(np.mean(v["rmse"])), "spread_vs_error_spearman": float(np.mean(v["rho"]))} for e, v in extra.items()},
        }  # fmt: skip
        (OUT / "uncertainty_discovery.json").write_text(json.dumps(result, indent=1))
    # pool across targets (equal weight per target)
    names = next(iter(result["targets"].values()))["intervals"].keys()
    summary = {}
    for n in names:
        parts = [t["intervals"][n] for t in result["targets"].values()]
        summary[n] = {
            k: float(np.mean([p[k] for p in parts if p[k] is not None])) for k in parts[0]
        }
    result["pooled"] = summary
    base = summary["seedA"]
    gap = lambda s: abs((s["coverage_in_domain"] or 0) - (s["coverage_out_of_domain"] or 0))  # noqa: E731
    verdict = {}
    for n, s in summary.items():
        if n == "seedA":
            continue
        verdict[n] = bool(
            abs(s["coverage"] - 0.9) <= abs(base["coverage"] - 0.9)
            and s["width"] <= 1.05 * base["width"]
            and gap(s) < gap(base)
        )
    result["adopt"] = verdict
    (OUT / "uncertainty_discovery.json").write_text(json.dumps(result, indent=1))
    lines = ["# Discovery-model uncertainty evaluation", "", f"Members per ensemble: {a.members}. Nominal coverage 90 %.", "",
             "### Pooled over targets, equal weight per target",
             "| variant | coverage | worst fold | width | in-domain | out-of-domain | adopt |", "|---|---|---|---|---|---|---|"]  # fmt: skip
    for n, s in summary.items():
        lines.append(
            f"| {n} | {s['coverage']:.3f} | {s['coverage_min_fold']:.3f} | {s['width']:.2f} | "
            f"{s['coverage_in_domain']:.3f} | {s['coverage_out_of_domain']:.3f} | {verdict.get(n, 'baseline')} |"
        )
    (OUT / "uncertainty_discovery.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
