"""Transparent ranking and QUBO shortlist selection.

Score (higher is better, in pActivity units, all weights configurable and shown to the user):

    score = predicted - kappa * spread - warn_penalty * (structural warnings) - ad_penalty * (outside domain)

Feasibility failures never reach this stage: a high prediction cannot rescue a rejected structure.
The QUBO (``affinitylens.optimize``) then picks a varied subset of ``k`` from the scored pool; it
chooses *among* candidates and does not create them or predict anything.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
import pandas as pd

from affinitylens.optimize import CandidatePool, compare_selectors, tanimoto_matrix


@dataclass
class RankConfig:
    k: int = 10
    kappa: float = 1.0
    lam: float = 1.0
    tau: float = 0.4
    warn_penalty: float = 0.2
    ad_penalty: float = 0.5
    solver: str = "milp_exact"
    milp_seconds: float = 20.0

    def as_dict(self) -> dict:
        return asdict(self)


def score(df: pd.DataFrame, cfg: RankConfig) -> pd.Series:
    return (
        df["pred"]
        - cfg.kappa * df["spread"]
        - cfg.warn_penalty * df["n_warnings"]
        - cfg.ad_penalty * (~df["in_domain"]).astype(float)
    )


def select(df: pd.DataFrame, cfg: RankConfig) -> tuple[pd.DataFrame, dict]:
    """Pick up to ``cfg.k`` varied, high-scoring rows. Returns (selected, comparison info)."""
    df = df.reset_index(drop=True).copy()
    df["score"] = score(df, cfg)
    k = min(cfg.k, len(df))
    info: dict = {"k": k, "pool": len(df), "config": cfg.as_dict()}
    if k == 0:
        return df.iloc[0:0], info
    sim = tanimoto_matrix(df.smiles.tolist())
    pool = CandidatePool(df.candidate_id.tolist(), df.score.to_numpy(), df.spread.to_numpy(), sim)
    include = tuple(dict.fromkeys([cfg.solver, "top_k", "mmr_greedy", "swap_local_search"]))
    _qubo, res, sols = compare_selectors(
        pool, k, kappa=0.0, lam=cfg.lam, tau=cfg.tau, include=include,
        milp_time_limit=cfg.milp_seconds,
    )  # fmt: skip
    ok = res[res.feasible]
    chosen = (
        cfg.solver if cfg.solver in set(ok.selector) else ok.loc[ok.objective.idxmin(), "selector"]
    )
    idx = sols[chosen].selected
    info |= {
        "solver": chosen,
        "proved_optimal": bool(res.set_index("selector").loc[chosen, "proved_optimal"]),
        "comparison": res[
            ["selector", "seconds", "proved_optimal", "objective", "mean_predicted",
             "mean_pairwise_similarity", "n_redundant_pairs"]
        ].to_dict("records"),
    }  # fmt: skip
    sel = df.iloc[idx].sort_values("score", ascending=False).reset_index(drop=True)
    sel.insert(0, "rank", np.arange(1, len(sel) + 1))
    s = sim[np.ix_(idx, idx)] - np.eye(len(idx))
    ids = df.candidate_id.to_numpy()[idx]
    near = (
        {ids[i]: (float(s[i].max()), ids[int(s[i].argmax())]) for i in range(len(idx))}
        if len(idx) > 1
        else {}
    )
    sel["nearest_shortlisted_similarity"] = [near.get(c, (np.nan, ""))[0] for c in sel.candidate_id]
    sel["nearest_shortlisted_id"] = [near.get(c, (np.nan, ""))[1] for c in sel.candidate_id]
    return sel, info


def explain(row: pd.Series, floor: float, unit: str = "pActivity") -> str:
    """One plain-language sentence per reason, built only from the row's own numbers."""
    parts = [
        f"Predicted {unit} {row.pred:.1f} (interval {row.low:.1f} to {row.high:.1f}), "
        f"{'above' if row.pred >= floor else 'below'} the median known active ({floor:.1f})."
    ]
    if row.spread > 0.5:
        parts.append("The models disagree noticeably, so treat the number as rough.")
    if not row.in_domain:
        parts.append(
            "It is unlike every compound the model learned from, so the estimate is weaker."
        )
    if row.n_warnings:
        parts.append("Structural warnings: " + "; ".join(row.warnings) + ".")
    else:
        parts.append(
            f"No structural warnings; synthetic accessibility score {row.sa_score:.1f} of 10."
        )
    sim = row.get("nearest_shortlisted_similarity")
    if sim is not None and not np.isnan(sim):
        parts.append(
            f"Kept alongside {row.nearest_shortlisted_id}: structural similarity only {sim:.2f}, "
            "so the shortlist stays varied."
        )
    return " ".join(parts)
