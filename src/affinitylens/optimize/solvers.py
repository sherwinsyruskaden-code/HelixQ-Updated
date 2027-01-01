"""Solvers for :class:`~affinitylens.optimize.qubo.Qubo` and classical selection baselines.

Everything is NumPy/SciPy and runs on the CPU. ``simulated_quantum_annealing`` is a *classical
simulation* (path-integral Monte Carlo) of a transverse-field model; no quantum hardware is used and
nothing here is evidence of quantum advantage.
"""

from __future__ import annotations

import itertools
import time
from dataclasses import dataclass

import numpy as np

from affinitylens.optimize.qubo import Qubo


@dataclass(frozen=True, slots=True)
class Solution:
    x: np.ndarray
    energy: float
    seconds: float
    solver: str
    optimal: bool = False

    @property
    def selected(self) -> np.ndarray:
        return np.flatnonzero(self.x)


def _finish(qubo: Qubo, x: np.ndarray, t0: float, name: str, optimal: bool = False) -> Solution:
    x = np.asarray(x, dtype=np.int8)
    return Solution(x, qubo.energy(x), time.perf_counter() - t0, name, optimal)


def _indicator(n: int, idx) -> np.ndarray:
    x = np.zeros(n, dtype=np.int8)
    x[list(idx)] = 1
    return x


# --------------------------------------------------------------------------- exact solvers


def exact_enumeration(qubo: Qubo, max_n: int = 24) -> Solution:
    """Minimise ``E`` over all ``2^n`` states (chunked, vectorised). Exact; ``n <= max_n``."""
    t0, n = time.perf_counter(), qubo.n
    if n > max_n:
        raise ValueError(f"exhaustive enumeration limited to n <= {max_n}")
    best_e, best_x = np.inf, None
    chunk_bits = min(n, 16)
    low = ((np.arange(1 << chunk_bits)[:, None] >> np.arange(chunk_bits)) & 1).astype(float)
    for high in range(1 << (n - chunk_bits)):
        hi_bits = ((high >> np.arange(n - chunk_bits)) & 1).astype(float)
        block = np.hstack([low, np.broadcast_to(hi_bits, (low.shape[0], n - chunk_bits))])
        e = np.einsum("ij,jk,ik->i", block, qubo.Q, block) + qubo.offset
        i = int(np.argmin(e))
        if e[i] < best_e - 1e-12:
            best_e, best_x = float(e[i]), block[i]
    return _finish(qubo, best_x, t0, "exact_enumeration", optimal=True)


def exact_k_subsets(qubo: Qubo, max_n: int = 26) -> Solution:
    """Best size-``k`` subset by the base objective (the problem the penalty is meant to encode)."""
    t0, n = time.perf_counter(), qubo.n
    if n > max_n:
        raise ValueError(f"subset enumeration limited to n <= {max_n}")
    best_v, best = np.inf, None
    for idx in itertools.combinations(range(n), qubo.k):
        v = qubo.base_objective(_indicator(n, idx))
        if v < best_v - 1e-12:
            best_v, best = v, idx
    return _finish(qubo, _indicator(n, best), t0, "exact_k_subsets", optimal=True)


def milp_exact(qubo: Qubo, time_limit: float = 60.0) -> Solution:
    """Exact solution of the constrained problem as a MILP (HiGHS via SciPy).

    The product ``x_i x_j`` is replaced by ``y_ij >= x_i + x_j - 1, y_ij >= 0``; because the
    redundancy weights are non-negative and the objective is minimised, ``y_ij`` equals the product
    at the optimum, so the linearisation is exact. ``optimal`` is reported only if HiGHS proves it.
    """
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import coo_matrix

    t0, n = time.perf_counter(), qubo.n
    iu, ju = np.where(np.triu(qubo.w, 1) > 0)
    m = len(iu)
    c = np.concatenate([-qubo.a, qubo.lam * qubo.w[iu, ju]])
    rows, cols, vals = [], [], []
    for r in range(m):  # x_i + x_j - y_ij <= 1
        rows += [r, r, r]
        cols += [iu[r], ju[r], n + r]
        vals += [1.0, 1.0, -1.0]
    cons = [LinearConstraint(np.r_[np.ones(n), np.zeros(m)][None, :], qubo.k, qubo.k)]
    if m:
        cons.append(
            LinearConstraint(coo_matrix((vals, (rows, cols)), shape=(m, n + m)), -np.inf, 1)
        )
    res = milp(
        c,
        constraints=cons,
        integrality=np.r_[np.ones(n), np.zeros(m)],
        bounds=Bounds(0, 1),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0},
    )
    if res.x is None:
        raise RuntimeError(f"MILP found no solution: {res.message}")
    x = (res.x[:n] > 0.5).astype(np.int8)
    return _finish(qubo, x, t0, "milp_exact", optimal=bool(res.status == 0))


# --------------------------------------------------------------------------- annealing


def _temperature_range(qubo: Qubo, rng: np.random.Generator) -> tuple[float, float]:
    d, w = qubo.symmetric()
    deltas = []
    for _ in range(8):
        x = (rng.random(qubo.n) < qubo.k / qubo.n).astype(float)
        deltas.append(np.abs((1 - 2 * x) * (d + w @ x)))
    scale = float(np.percentile(np.concatenate(deltas), 90))
    return max(scale, 1e-6), max(scale * 1e-3, 1e-9)


def simulated_annealing(
    qubo: Qubo, *, sweeps: int = 600, restarts: int = 6, seed: int = 0
) -> Solution:
    """Single-flip Metropolis annealing with a geometric temperature schedule, best of restarts."""
    t0, n = time.perf_counter(), qubo.n
    rng = np.random.default_rng(seed)
    d, w = qubo.symmetric()
    hot, cold = _temperature_range(qubo, rng)
    temps = hot * (cold / hot) ** np.linspace(0.0, 1.0, sweeps)
    best_e, best_x = np.inf, None
    for _ in range(restarts):
        x = (rng.random(n) < qubo.k / n).astype(float)
        field = d + w @ x  # field_i = d_i + sum_j W_ij x_j
        e = float(d @ x + 0.5 * x @ w @ x)
        for temp in temps:
            order, u = rng.permutation(n), rng.random(n)
            for pos, i in enumerate(order):
                delta = (1.0 - 2.0 * x[i]) * field[i]
                if delta <= 0.0 or u[pos] < np.exp(-delta / temp):
                    s = 1.0 - 2.0 * x[i]
                    x[i] += s
                    field += s * w[i]
                    e += delta
            if e < best_e - 1e-12:
                best_e, best_x = e, x.copy()
    return _finish(qubo, best_x, t0, "simulated_annealing")


def simulated_annealing_swap(
    qubo: Qubo, *, sweeps: int = 400, restarts: int = 4, seed: int = 0
) -> Solution:
    """Annealing over size-``k`` subsets with swap moves (the constraint is never violated).

    This optimises the *base* objective directly instead of the penalised QUBO, so it is not a QUBO
    solver; it is the constraint-preserving classical comparator for the single-flip annealer.
    """
    t0, n, k = time.perf_counter(), qubo.n, qubo.k
    rng = np.random.default_rng(seed)
    a, w, lam = qubo.a, qubo.w, qubo.lam
    # Temperature range from the typical size of a random swap's objective change.
    probe = []
    for _ in range(64):
        sel = rng.choice(n, k, replace=False)
        i, j = sel[0], rng.choice(np.setdiff1d(np.arange(n), sel))
        probe.append(abs(a[i] - a[j] - lam * w[sel].sum(axis=1)[0] + lam * w[j, sel].sum()))
    hot = max(float(np.mean(probe)), 1e-6)
    temps = hot * (1e-2) ** np.linspace(0.0, 1.0, sweeps)
    best_h, best_x = np.inf, None
    for _ in range(restarts):
        x = np.zeros(n)
        x[rng.choice(n, k, replace=False)] = 1.0
        field = w @ x  # field_l = sum_{m in S} w_lm
        h = qubo.base_objective(x)
        for temp in temps:
            ins, outs = np.flatnonzero(x == 1), np.flatnonzero(x == 0)
            if len(outs) == 0:
                break
            ii, jj = rng.choice(ins, k), rng.choice(outs, k)
            u = rng.random(k)
            for step in range(k):
                i, j = ii[step], jj[step]
                if x[i] != 1 or x[j] != 0:
                    continue
                delta = a[i] - a[j] - lam * field[i] + lam * (field[j] - w[i, j])
                if delta <= 0.0 or u[step] < np.exp(-delta / temp):
                    x[i], x[j] = 0.0, 1.0
                    field += w[j] - w[i]
                    h += delta
            if h < best_h - 1e-12:
                best_h, best_x = h, x.copy()
    return _finish(qubo, best_x, t0, "simulated_annealing_swap")


def simulated_quantum_annealing(
    qubo: Qubo,
    *,
    sweeps: int = 200,
    slices: int = 12,
    gamma0: float = 3.0,
    beta_scale: float = 8.0,
    seed: int = 0,
) -> Solution:
    """Path-integral Monte Carlo simulation of transverse-field annealing (classical computer).

    ``slices`` Trotter replicas of the spin system are coupled along imaginary time with strength
    ``J = -(T / 2) ln tanh(Gamma / (P T))``; ``Gamma`` is ramped linearly to ~0. The best
    classical-energy replica seen is returned. ``beta_scale`` sets the inverse temperature relative
    to the typical single-flip energy change.
    """
    t0, n, p = time.perf_counter(), qubo.n, slices
    rng = np.random.default_rng(seed)
    d, w = qubo.symmetric()
    scale, _ = _temperature_range(qubo, rng)
    temp = scale / beta_scale
    x = (rng.random((p, n)) < qubo.k / n).astype(float)
    field = d[None, :] + x @ w  # w symmetric
    best_e, best_x = np.inf, None
    for step in range(sweeps):
        gamma = max(gamma0 * scale * (1.0 - step / sweeps), 1e-6 * scale)
        j_perp = -0.5 * temp * np.log(np.tanh(gamma / (p * temp)))
        for k in rng.permutation(p):
            up, down = x[(k + 1) % p], x[(k - 1) % p]
            u = rng.random(n)
            for i in rng.permutation(n):
                s = 2.0 * x[k, i] - 1.0
                classical = (1.0 - 2.0 * x[k, i]) * field[k, i] / p
                coupling = 2.0 * j_perp * s * ((2 * up[i] - 1) + (2 * down[i] - 1))
                delta = classical + coupling
                if delta <= 0.0 or u[i] < np.exp(-delta / temp):
                    flip = 1.0 - 2.0 * x[k, i]
                    x[k, i] += flip
                    field[k] += flip * w[i]
        energies = x @ d + 0.5 * np.einsum("ki,ij,kj->k", x, w, x)
        j = int(np.argmin(energies))
        if energies[j] < best_e - 1e-12:
            best_e, best_x = float(energies[j]), x[j].copy()
    return _finish(qubo, best_x, t0, "simulated_quantum_annealing")


# --------------------------------------------------------------------------- classical baselines


def random_selection(qubo: Qubo, seed: int = 0) -> Solution:
    t0 = time.perf_counter()
    idx = np.random.default_rng(seed).choice(qubo.n, qubo.k, replace=False)
    return _finish(qubo, _indicator(qubo.n, idx), t0, "random")


def top_k(qubo: Qubo) -> Solution:
    """Rank by utility and take the best ``k`` (ignores redundancy)."""
    t0 = time.perf_counter()
    return _finish(qubo, _indicator(qubo.n, np.argsort(-qubo.a)[: qubo.k]), t0, "top_k")


def greedy_objective(qubo: Qubo) -> Solution:
    """Add the candidate with the best marginal change of the base objective, ``k`` times."""
    t0, n = time.perf_counter(), qubo.n
    chosen: list[int] = []
    penalty = np.zeros(n)
    for _ in range(qubo.k):
        gain = qubo.a - qubo.lam * penalty
        gain[chosen] = -np.inf
        i = int(np.argmax(gain))
        chosen.append(i)
        penalty += qubo.w[i]
    return _finish(qubo, _indicator(n, chosen), t0, "greedy_objective")


def mmr_greedy(qubo: Qubo, similarity: np.ndarray, trade_off: float = 0.7) -> Solution:
    """Maximal marginal relevance: ``trade_off * a_i - (1 - trade_off) * max_{j in S} S_ij``."""
    t0, n = time.perf_counter(), qubo.n
    chosen: list[int] = [int(np.argmax(qubo.a))]
    while len(chosen) < qubo.k:
        redundancy = similarity[:, chosen].max(axis=1)
        score = trade_off * qubo.a - (1 - trade_off) * redundancy
        score[chosen] = -np.inf
        chosen.append(int(np.argmax(score)))
    return _finish(qubo, _indicator(n, chosen), t0, "mmr_greedy")


def swap_local_search(qubo: Qubo, start: Solution | None = None, max_passes: int = 50) -> Solution:
    """Best-improvement 1-swap hill climbing on the base objective at fixed cardinality."""
    t0 = time.perf_counter()
    x = (start or greedy_objective(qubo)).x.astype(float).copy()
    cur = qubo.base_objective(x)
    for _ in range(max_passes):
        improved = False
        inside, outside = np.flatnonzero(x == 1), np.flatnonzero(x == 0)
        best = (cur, None)
        for i in inside:
            for j in outside:
                x[i], x[j] = 0.0, 1.0
                v = qubo.base_objective(x)
                x[i], x[j] = 1.0, 0.0
                if v < best[0] - 1e-12:
                    best = (v, (i, j))
        if best[1] is not None:
            i, j = best[1]
            x[i], x[j], cur, improved = 0.0, 1.0, best[0], True
        if not improved:
            break
    return _finish(qubo, x, t0, "swap_local_search")
