"""QUBO formulation of cardinality-constrained, diversity-aware candidate selection.

Decision variable ``x_i in {0, 1}``: candidate ``i`` is selected. Minimise

    E(x) = - sum_i a_i x_i                      (candidate quality)
           + lam * sum_{i<j} w_ij x_i x_j       (redundancy of similar candidates)
           + P * (sum_i x_i - k)^2              (select exactly k)

with, for a pool of predicted affinities ``mu`` and uncertainties ``sigma``:

* ``a_i`` is the risk-adjusted utility ``mu_i - kappa * sigma_i`` min-max scaled over the pool
  to [0, 1], so ``lam`` and ``P`` are on a pool-independent scale;
* ``w_ij = max(0, S_ij - tau) / (1 - tau)`` in [0, 1], where ``S`` is the Tanimoto similarity;
  pairs below the threshold ``tau`` are not penalised;
* ``P`` is chosen by :func:`safe_penalty` so that every minimiser satisfies the cardinality
  constraint (proved in docs/QUBO.md and verified against exhaustive search in the tests).

Expanding the square with ``x_i^2 = x_i`` gives the upper-triangular matrix ``Q`` with
``Q_ii = -a_i + P (1 - 2k)`` and ``Q_ij = lam w_ij + 2 P`` for ``i < j``, and the constant
``P k^2``; then ``E(x) = x^T Q x + P k^2``.

The optimum is optimal only relative to this encoded objective. Nothing here establishes that
the selected compounds are biologically best.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def utility(mu: np.ndarray, sigma: np.ndarray | None, kappa: float = 0.0) -> np.ndarray:
    """Risk-adjusted score ``mu - kappa * sigma`` min-max scaled to [0, 1] over the pool."""
    mu = np.asarray(mu, dtype=float)
    raw = mu - (kappa * np.asarray(sigma, dtype=float) if sigma is not None else 0.0)
    span = raw.max() - raw.min()
    if not np.isfinite(span) or span <= 0:
        return np.zeros_like(raw)
    return (raw - raw.min()) / span


def redundancy_weights(similarity: np.ndarray, tau: float) -> np.ndarray:
    """Pairwise penalty weights in [0, 1] with a zero diagonal."""
    if not 0.0 <= tau < 1.0:
        raise ValueError("tau must be in [0, 1)")
    w = np.clip((np.asarray(similarity, dtype=float) - tau) / (1.0 - tau), 0.0, 1.0)
    np.fill_diagonal(w, 0.0)
    return (w + w.T) / 2.0


def safe_penalty(a: np.ndarray, w: np.ndarray, lam: float, k: int | None = None) -> float:
    """A cardinality penalty that makes every minimiser select exactly ``k`` candidates.

    Let ``s = |S|`` be the number selected. If ``s > k``, removing any selected ``i`` changes the
    base objective by ``a_i - lam * sum_{j in S} w_ij <= a_i`` while the penalty falls by
    ``P (2 (s - k) - 1) >= P``; so ``P > max a`` rules out ``s > k``. If ``s < k``, adding any
    unselected ``i`` changes the base objective by at most ``lam * sum_{j in S} w_ij`` (at most
    ``k - 1`` entries of row ``i``, so at most ``T_i``, the sum of its ``k - 1`` largest) while
    the penalty falls by ``P (2 (k - s) - 1) >= P``; so ``P > lam * max_i T_i`` rules out ``s < k``.
    Hence ``P = 1.05 * max(max a, lam * max_i T_i)`` is sufficient (``k = None`` uses the whole row,
    which is looser). Verified against exhaustive search in tests/unit/test_qubo.py.
    """
    n = w.shape[0]
    take = n - 1 if k is None else min(max(k - 1, 0), n - 1)
    top = np.sort(w, axis=1)[:, ::-1][:, :take].sum(axis=1) if take else np.zeros(n)
    bound = float(max(np.max(a, initial=0.0), lam * np.max(top, initial=0.0)))
    return 1.05 * bound + 1e-9


@dataclass(frozen=True, slots=True)
class Qubo:
    """``E(x) = x^T Q x + offset`` with ``Q`` upper triangular, and its base ingredients."""

    Q: np.ndarray
    offset: float
    k: int
    penalty: float
    a: np.ndarray
    w: np.ndarray
    lam: float

    @property
    def n(self) -> int:
        return self.Q.shape[0]

    def energy(self, x: np.ndarray) -> float:
        x = np.asarray(x, dtype=float)
        return float(x @ self.Q @ x + self.offset)

    def base_objective(self, x: np.ndarray) -> float:
        """Quality and redundancy only, without the cardinality penalty."""
        x = np.asarray(x, dtype=float)
        return float(-self.a @ x + self.lam * 0.5 * x @ self.w @ x)

    def symmetric(self) -> tuple[np.ndarray, np.ndarray]:
        """``(d, W)`` with ``E(x) = d.x + sum_{i<j} W_ij x_i x_j + offset`` and ``W`` symmetric."""
        d = np.diag(self.Q).copy()
        upper = np.triu(self.Q, 1)
        return d, upper + upper.T


def build_qubo(
    a: np.ndarray,
    similarity: np.ndarray,
    k: int,
    *,
    lam: float = 1.0,
    tau: float = 0.4,
    penalty: float | None = None,
) -> Qubo:
    a = np.asarray(a, dtype=float)
    n = a.shape[0]
    if similarity.shape != (n, n):
        raise ValueError("similarity must be n x n")
    if not 1 <= k <= n:
        raise ValueError("k must satisfy 1 <= k <= n")
    if lam < 0:
        raise ValueError("lam must be non-negative")
    w = redundancy_weights(similarity, tau)
    pen = safe_penalty(a, w, lam, k) if penalty is None else float(penalty)
    q = np.triu(lam * w + 2.0 * pen, 1)
    q[np.diag_indices(n)] = -a + pen * (1.0 - 2.0 * k)
    return Qubo(q, pen * k * k, k, pen, a, w, lam)
