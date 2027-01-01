"""QUBO construction and solver correctness against exhaustive search."""

from __future__ import annotations

import itertools

import numpy as np
import pytest

from affinitylens.optimize import (
    CandidatePool,
    build_qubo,
    compare_selectors,
    redundancy_weights,
    safe_penalty,
    solvers,
    utility,
)


def random_instance(n: int, seed: int, density: float = 0.5):
    rng = np.random.default_rng(seed)
    a = rng.random(n)
    s = rng.random((n, n)) * (rng.random((n, n)) < density)
    s = np.triu(s, 1)
    s = s + s.T
    np.fill_diagonal(s, 1.0)
    return a, s


def test_utility_scaling_and_uncertainty_penalty():
    mu, sigma = np.array([5.0, 7.0, 6.0]), np.array([0.0, 2.0, 0.0])
    assert utility(mu, None).tolist() == [0.0, 1.0, 0.5]
    risk = utility(mu, sigma, kappa=1.0)  # 5, 5, 6 -> candidate 2 best
    assert risk.argmax() == 2
    assert risk.min() == 0.0
    assert risk.max() == 1.0
    assert utility(np.ones(4), None).tolist() == [0.0] * 4  # constant pool, no divide by zero


def test_redundancy_weights_threshold_and_symmetry():
    s = np.array([[1, 0.9, 0.2], [0.9, 1, 0.5], [0.2, 0.5, 1]])
    w = redundancy_weights(s, tau=0.4)
    assert np.allclose(w, w.T)
    assert np.allclose(np.diag(w), 0)
    assert w[0, 2] == 0.0  # below threshold: not penalised
    assert w[0, 1] == pytest.approx((0.9 - 0.4) / 0.6)
    with pytest.raises(ValueError, match="tau"):
        redundancy_weights(s, tau=1.0)


@pytest.mark.parametrize("seed", range(6))
def test_matrix_form_matches_the_written_objective(seed):
    a, s = random_instance(9, seed)
    q = build_qubo(a, s, k=4, lam=0.8, tau=0.3)
    rng = np.random.default_rng(seed)
    for _ in range(25):
        x = (rng.random(9) < 0.5).astype(float)
        explicit = (
            -a @ x
            + 0.8 * sum(q.w[i, j] * x[i] * x[j] for i in range(9) for j in range(i + 1, 9))
            + q.penalty * (x.sum() - 4) ** 2
        )
        assert q.energy(x) == pytest.approx(explicit)
    assert np.allclose(np.tril(q.Q, -1), 0)  # upper triangular


@pytest.mark.parametrize("seed", range(8))
@pytest.mark.parametrize("lam", [0.0, 0.5, 3.0])
def test_safe_penalty_forces_the_cardinality_constraint(seed, lam):
    """Every QUBO minimiser selects exactly k and equals the best size-k subset."""
    n, k = 12, 5
    a, s = random_instance(n, seed)
    q = build_qubo(a, s, k, lam=lam, tau=0.2)
    brute = solvers.exact_enumeration(q)
    best_k = solvers.exact_k_subsets(q)
    assert brute.x.sum() == k
    assert brute.energy == pytest.approx(best_k.energy)
    assert q.base_objective(brute.x) == pytest.approx(q.base_objective(best_k.x))


def test_negative_control_without_penalty_the_constraint_breaks():
    a, s = random_instance(12, 0)
    q = build_qubo(a, s, 5, lam=0.5, tau=0.2, penalty=0.0)
    assert solvers.exact_enumeration(q).x.sum() != 5  # penalty 0 -> unconstrained optimum


def test_safe_penalty_values_for_a_hand_computed_case():
    a = np.array([0.2, 1.0, 0.5])
    w = np.array([[0, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0]])
    # k = 2: add-side bound uses the single largest entry per row (0.5) -> 2.0 * 0.5 = 1.0 = max a
    assert safe_penalty(a, w, lam=2.0, k=2) == pytest.approx(1.05)
    # whole-row sums (k=None) give the looser bound 2.0 * 1.0
    assert safe_penalty(a, w, lam=2.0) == pytest.approx(2.1)


def test_exact_enumeration_agrees_with_hand_computed_instance():
    # Two near-duplicates (0, 1) with the best scores and one distinct candidate (2).
    a = np.array([1.0, 0.95, 0.6])
    s = np.array([[1, 0.95, 0.1], [0.95, 1, 0.1], [0.1, 0.1, 1]])
    q = build_qubo(a, s, k=2, lam=2.0, tau=0.4)
    best = solvers.exact_enumeration(q)
    assert sorted(best.selected) == [0, 2]  # diversity beats the redundant pair
    assert sorted(solvers.top_k(q).selected) == [0, 1]  # plain ranking takes the duplicates
    assert q.base_objective(best.x) < q.base_objective(solvers.top_k(q).x)


@pytest.mark.parametrize("seed", range(4))
def test_milp_matches_exhaustive_search(seed):
    a, s = random_instance(14, seed + 10)
    q = build_qubo(a, s, 5, lam=1.2, tau=0.25)
    ref = solvers.exact_k_subsets(q)
    got = solvers.milp_exact(q)
    assert got.optimal
    assert got.x.sum() == 5
    assert q.base_objective(got.x) == pytest.approx(q.base_objective(ref.x), abs=1e-7)


@pytest.mark.parametrize("seed", range(3))
def test_simulated_annealing_reaches_the_optimum_on_small_instances(seed):
    a, s = random_instance(14, seed + 20)
    q = build_qubo(a, s, 5, lam=1.0, tau=0.25)
    ref = solvers.exact_enumeration(q)
    sa = solvers.simulated_annealing(q, sweeps=600, restarts=6, seed=seed)
    assert sa.energy == pytest.approx(ref.energy, abs=1e-6)


def test_simulated_quantum_annealing_is_valid_and_close_on_a_small_instance():
    a, s = random_instance(12, 31)
    q = build_qubo(a, s, 4, lam=1.0, tau=0.25)
    ref = solvers.exact_enumeration(q)
    sqa = solvers.simulated_quantum_annealing(q, sweeps=80, slices=8, seed=0)
    assert sqa.energy >= ref.energy - 1e-9  # can never beat the exact optimum
    assert sqa.energy <= ref.energy + 0.5  # and is not wildly off


def test_baselines_are_feasible_and_never_beat_the_optimum():
    a, s = random_instance(16, 5)
    q = build_qubo(a, s, 6, lam=1.0, tau=0.3)
    opt = q.base_objective(solvers.exact_k_subsets(q).x)
    for sol in (
        solvers.random_selection(q, 1),
        solvers.top_k(q),
        solvers.greedy_objective(q),
        solvers.mmr_greedy(q, s),
        solvers.swap_local_search(q),
    ):
        assert sol.x.sum() == 6
        assert q.base_objective(sol.x) >= opt - 1e-9, sol.solver


def test_swap_local_search_never_worsens_its_start():
    a, s = random_instance(20, 8)
    q = build_qubo(a, s, 7, lam=1.0, tau=0.3)
    start = solvers.top_k(q)
    assert q.base_objective(solvers.swap_local_search(q, start).x) <= q.base_objective(start.x)


def test_enumeration_refuses_large_instances():
    a, s = random_instance(30, 0)
    with pytest.raises(ValueError, match="limited"):
        solvers.exact_enumeration(build_qubo(a, s, 5))


def test_invalid_inputs_are_rejected():
    a, s = random_instance(6, 0)
    with pytest.raises(ValueError, match="k must"):
        build_qubo(a, s, 0)
    with pytest.raises(ValueError, match="k must"):
        build_qubo(a, s, 7)
    with pytest.raises(ValueError, match="n x n"):
        build_qubo(a, s[:5, :5], 2)
    with pytest.raises(ValueError, match="lam"):
        build_qubo(a, s, 2, lam=-1.0)
    with pytest.raises(ValueError, match="finite"):
        CandidatePool(["a", "b"], np.array([1.0, np.nan]), np.zeros(2), np.eye(2))
    with pytest.raises(ValueError, match="non-negative"):
        CandidatePool(["a", "b"], np.ones(2), -np.ones(2), np.eye(2))


def test_compare_selectors_end_to_end_with_truth_metrics():
    rng = np.random.default_rng(0)
    n = 18
    _, s = random_instance(n, 3)
    truth = rng.normal(6, 1, n)
    pool = CandidatePool(
        [f"c{i}" for i in range(n)], truth + rng.normal(0, 0.3, n), np.full(n, 0.2), s, truth
    )
    _, table, sols = compare_selectors(
        pool, k=5, lam=1.0, tau=0.3, include=("random", "top_k", "greedy_objective", "milp_exact")
    )
    assert set(table.selector) == {"random", "top_k", "greedy_objective", "milp_exact"}
    assert table["feasible"].all()
    assert {"mean_measured", "top_decile_hits"} <= set(table.columns)
    best = table.set_index("selector")["objective"]
    assert best["milp_exact"] <= best.min() + 1e-9
    assert all(len(list(itertools.combinations(sol.selected, 2))) == 10 for sol in sols.values())


@pytest.mark.parametrize("seed", range(3))
def test_swap_annealing_keeps_cardinality_and_reaches_the_optimum(seed):
    a, s = random_instance(14, seed + 40)
    q = build_qubo(a, s, 5, lam=1.0, tau=0.25)
    ref = solvers.exact_k_subsets(q)
    sol = solvers.simulated_annealing_swap(q, seed=seed)
    assert sol.x.sum() == 5
    assert q.base_objective(sol.x) == pytest.approx(q.base_objective(ref.x), abs=1e-6)
