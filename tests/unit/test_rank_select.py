"""rank.select: prediction, ranking and QUBO selection are separate and the QUBO earns its keep."""

from __future__ import annotations

import numpy as np
import pandas as pd

from affinitylens.discovery import chemcheck, rank

# one tight series of near-identical top scorers, then structurally unrelated, slightly weaker ones
SERIES = [f"O=C(c1ccccc1)N{x}" for x in ("c1ccccc1", "c1ccc(C)cc1", "c1ccc(F)cc1", "c1ccc(Cl)cc1",
                                          "c1ccc(OC)cc1", "c1ccc(CC)cc1")]  # fmt: skip
OTHERS = ["CC(C)CC1CCC(O)CC1", "c1ccc2[nH]ccc2c1CCN", "O=C1CCCN1CC#N", "CCCCCCOC(=O)C1CC1",
          "COC1=CC=C(S1)C(=O)NCC", "N#Cc1cnc(N)nc1Cl"]  # fmt: skip


def _pool(top: float = 8.0, gap: float = 0.3) -> pd.DataFrame:
    smiles = SERIES + OTHERS
    pred = [top - 0.01 * i for i in range(len(SERIES))] + [
        top - gap - 0.01 * i for i in range(len(OTHERS))
    ]
    df = pd.DataFrame(
        {"candidate_id": [f"C{i}" for i in range(len(smiles))],
         "smiles": [chemcheck.standardise(s).smiles for s in smiles], "pred": pred,
         "spread": 0.1, "n_warnings": 0, "in_domain": True, "low": 0.0, "high": 0.0,
         "sa_score": 2.0, "warnings": [[] for _ in smiles]}
    )  # fmt: skip
    return df


def test_qubo_avoids_a_redundant_series_that_top_k_would_take() -> None:
    cfg = rank.RankConfig(k=4, lam=1.0, tau=0.3, kappa=0.0, milp_seconds=5)
    sel, info = rank.select(_pool(), cfg)
    rows = {r["selector"]: r for r in info["comparison"]}
    chosen_series = sum(i < len(SERIES) for i in sel.candidate_id.str[1:].astype(int))
    assert len(sel) == 4
    assert rows["top_k"]["n_redundant_pairs"] > rows["milp_exact"]["n_redundant_pairs"]
    assert (
        rows["top_k"]["mean_pairwise_similarity"] > rows["milp_exact"]["mean_pairwise_similarity"]
    )
    assert chosen_series < 4  # top-k takes all four from the series
    assert rows["milp_exact"]["objective"] < rows["top_k"]["objective"]  # better on the QUBO itself
    assert (
        rows["milp_exact"]["mean_predicted"] <= rows["top_k"]["mean_predicted"] + 1e-9
    )  # no potency claim


def test_with_no_similarity_penalty_the_selection_is_the_top_scores() -> None:
    cfg = rank.RankConfig(k=4, lam=0.0, tau=0.3, kappa=0.0, milp_seconds=5)
    sel, _ = rank.select(_pool(), cfg)
    assert set(sel.candidate_id) == {"C0", "C1", "C2", "C3"}


def test_kappa_acts_on_the_score_before_selection() -> None:
    df = _pool()
    df.loc[0, "spread"] = 2.0  # the best-predicted compound is also the one the models disagree on
    s0 = rank.score(df, rank.RankConfig(kappa=0.0))
    s1 = rank.score(df, rank.RankConfig(kappa=1.0))
    assert s0[0] > s0[1] and s1[0] < s1[1]
    assert np.allclose(
        s0[2:], s1[2:] + 0.1
    )  # equal spread of 0.1 elsewhere shifts all by kappa*0.1


def test_requested_size_is_enforced_or_the_pool_is_returned() -> None:
    df = _pool()
    for k in (1, 5, 12):
        sel, _ = rank.select(df, rank.RankConfig(k=k, milp_seconds=5))
        assert len(sel) == min(k, len(df)) and sel.candidate_id.is_unique
    sel, info = rank.select(df, rank.RankConfig(k=20, milp_seconds=5))
    assert len(sel) == len(df) and info["k"] == len(df)


def test_selection_keeps_its_optimisation_record() -> None:
    sel, info = rank.select(_pool(), rank.RankConfig(k=4, milp_seconds=5))
    assert info["solver"] == "milp_exact" and info["proved_optimal"] and info["pool"] == 12
    assert {"milp_exact", "top_k", "mmr_greedy", "swap_local_search"} <= {
        c["selector"] for c in info["comparison"]
    }
    assert {"nearest_shortlisted_similarity", "nearest_shortlisted_id", "score", "rank"} <= set(
        sel.columns
    )


def test_selection_is_reproducible_for_every_solver() -> None:
    for solver in (
        "milp_exact",
        "simulated_annealing",
        "simulated_annealing_swap",
        "simulated_quantum_annealing",
    ):
        cfg = rank.RankConfig(k=4, solver=solver, milp_seconds=5.0)
        a, _ = rank.select(_pool(), cfg)
        b, _ = rank.select(_pool(), cfg)
        assert a.candidate_id.tolist() == b.candidate_id.tolist(), solver


def test_similarity_comes_from_real_fingerprints_and_size_is_met() -> None:
    from affinitylens.optimize.pool import tanimoto_matrix

    pool = _pool()
    sim = tanimoto_matrix(pool.smiles.tolist())
    assert sim.shape == (len(pool), len(pool)) and np.allclose(np.diag(sim), 1.0)
    assert sim[0, 1] > 0.3 > sim[0, len(SERIES)]  # the series is related, the outsiders are not
    sel, info = rank.select(pool, rank.RankConfig(k=5, milp_seconds=5.0))
    assert len(sel) == 5 and sel.candidate_id.is_unique
    worst = tanimoto_matrix(sel.smiles.tolist())
    np.fill_diagonal(worst, 0)
    assert worst.max() < 0.99 and info["k"] == 5
