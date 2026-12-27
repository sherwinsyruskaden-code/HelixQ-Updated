"""Candidate pools: similarity, selection metrics and a one-call comparison of all selectors."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from affinitylens.optimize import solvers
from affinitylens.optimize.qubo import Qubo, build_qubo, utility


def tanimoto_matrix(smiles: list[str], radius: int = 2, n_bits: int = 2048) -> np.ndarray:
    """Pairwise Tanimoto similarity of Morgan bit fingerprints (RDKit)."""
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import rdFingerprintGenerator

    RDLogger.DisableLog("rdApp.*")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
    fps = []
    for s in smiles:
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            raise ValueError(f"RDKit cannot parse SMILES: {s!r}")
        fps.append(gen.GetFingerprint(mol))
    sim = np.vstack([DataStructs.BulkTanimotoSimilarity(f, fps) for f in fps])
    np.fill_diagonal(sim, 1.0)
    return sim


@dataclass(slots=True)
class CandidatePool:
    """Candidates with predicted score (higher is better), uncertainty and similarity."""

    ids: list[str]
    mu: np.ndarray
    sigma: np.ndarray
    similarity: np.ndarray
    truth: np.ndarray | None = None  # measured values, only for retrospective benchmarks
    extra: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        n = len(self.ids)
        if not (len(self.mu) == len(self.sigma) == n and self.similarity.shape == (n, n)):
            raise ValueError("pool arrays have inconsistent sizes")
        if not np.all(np.isfinite(self.mu)) or not np.all(np.isfinite(self.sigma)):
            raise ValueError("predictions and uncertainties must be finite")
        if np.any(self.sigma < 0):
            raise ValueError("uncertainty must be non-negative")


def selection_metrics(
    pool: CandidatePool, x: np.ndarray, qubo: Qubo, tau: float, top_fraction: float = 0.1
) -> dict:
    idx = np.flatnonzero(x)
    sub = pool.similarity[np.ix_(idx, idx)]
    pairs = sub[np.triu_indices(len(idx), 1)]
    out = {
        "n_selected": len(idx),
        "feasible": bool(len(idx) == qubo.k),
        "objective": qubo.base_objective(x),
        "mean_predicted": float(pool.mu[idx].mean()),
        "mean_sigma": float(pool.sigma[idx].mean()),
        "mean_pairwise_similarity": float(pairs.mean()) if len(pairs) else 0.0,
        "n_redundant_pairs": int((pairs > tau).sum()),
    }
    if pool.truth is not None:
        cut = np.quantile(pool.truth, 1 - top_fraction)
        out["mean_measured"] = float(pool.truth[idx].mean())
        out["top_decile_hits"] = int((pool.truth[idx] >= cut).sum())
    return out


SOLVER_ORDER = (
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


def compare_selectors(
    pool: CandidatePool,
    k: int,
    *,
    kappa: float = 0.0,
    lam: float = 1.0,
    tau: float = 0.4,
    seed: int = 0,
    include: tuple[str, ...] = SOLVER_ORDER,
    milp_time_limit: float = 30.0,
    sa_sweeps: int = 600,
    sqa_sweeps: int = 120,
) -> tuple[Qubo, pd.DataFrame, dict[str, solvers.Solution]]:
    """Run every requested selector on the same QUBO and tabulate the results."""
    a = utility(pool.mu, pool.sigma, kappa)
    qubo = build_qubo(a, pool.similarity, k, lam=lam, tau=tau)
    runners = {
        "random": lambda: solvers.random_selection(qubo, seed),
        "top_k": lambda: solvers.top_k(qubo),
        "mmr_greedy": lambda: solvers.mmr_greedy(qubo, pool.similarity),
        "greedy_objective": lambda: solvers.greedy_objective(qubo),
        "swap_local_search": lambda: solvers.swap_local_search(qubo),
        "simulated_annealing": lambda: solvers.simulated_annealing(
            qubo, sweeps=sa_sweeps, seed=seed
        ),
        "simulated_annealing_swap": lambda: solvers.simulated_annealing_swap(qubo, seed=seed),
        "simulated_quantum_annealing": lambda: solvers.simulated_quantum_annealing(
            qubo, sweeps=sqa_sweeps, seed=seed
        ),
        "milp_exact": lambda: solvers.milp_exact(qubo, milp_time_limit),
    }
    sols, rows = {}, []
    for name in include:
        sol = runners[name]()
        sols[name] = sol
        rows.append(
            {
                "selector": name,
                "seconds": sol.seconds,
                "proved_optimal": sol.optimal,
                **selection_metrics(pool, sol.x, qubo, tau),
            }
        )
    return qubo, pd.DataFrame(rows), sols
