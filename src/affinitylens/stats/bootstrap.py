"""Crossed entity bootstrap over drug groups and protein groups.

Pairs are not independent: one drug appears in many pairs and so does one protein, and folds share
entities. Resampling pairs would therefore understate uncertainty. Here each replicate draws
multinomial counts over *drug groups* and, independently, over *protein groups* (the same keys the
splits hold out: InChIKey connectivity block, MMseqs2 cluster), and weights each pair by the
product of its two counts. This is the standard two-way (pigeonhole) bootstrap; it is
conservative-leaning for crossed designs but does not treat pairs, folds or seeds as independent.

Metrics are RMSE-type (square root of a weighted mean of a per-pair loss), so a replicate costs
one vector product.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

CENSORING_BOUND_PKD = 5.0


@dataclass(frozen=True, slots=True)
class BootstrapResult:
    estimate: float
    low: float
    high: float
    n_boot: int

    def fmt(self, digits: int = 3) -> str:
        return f"{self.estimate:.{digits}f} [{self.low:.{digits}f}, {self.high:.{digits}f}]"


def pair_losses(y: np.ndarray, pred: np.ndarray, censored: np.ndarray | None = None) -> dict:
    """Per-pair squared losses: ``rmse`` on exact pairs, ``c_rmse`` over all (Davis)."""
    out = {"sq": (y - pred) ** 2}
    if censored is not None:
        c_loss = np.where(
            censored, np.maximum(pred - CENSORING_BOUND_PKD, 0.0) ** 2, (y - pred) ** 2
        )
        out["c_sq"] = c_loss
        out["exact_mask"] = ~censored
    return out


def _weights(
    drug_codes: np.ndarray, protein_codes: np.ndarray, rng: np.random.Generator
) -> np.ndarray:
    n_d, n_p = drug_codes.max() + 1, protein_codes.max() + 1
    cd = rng.multinomial(n_d, np.full(n_d, 1.0 / n_d))
    cp = rng.multinomial(n_p, np.full(n_p, 1.0 / n_p))
    return (cd[drug_codes] * cp[protein_codes]).astype(np.float64)


def _root_wmean(loss: np.ndarray, w: np.ndarray) -> float:
    total = w.sum()
    return float(np.sqrt((w * loss).sum() / total)) if total > 0 else float("nan")


def crossed_bootstrap(
    loss: np.ndarray,
    drug_codes: np.ndarray,
    protein_codes: np.ndarray,
    *,
    mask: np.ndarray | None = None,
    n_boot: int = 2000,
    seed: int = 0,
) -> BootstrapResult:
    """CI for ``sqrt(mean(loss))`` over the (optionally masked) pairs."""
    loss, d, p = loss, drug_codes, protein_codes
    if mask is not None:
        loss, d, p = loss[mask], d[mask], p[mask]
    rng = np.random.default_rng(seed)
    reps = np.array([_root_wmean(loss, _weights(d, p, rng)) for _ in range(n_boot)])
    low, high = np.nanpercentile(reps, [2.5, 97.5])
    return BootstrapResult(float(np.sqrt(loss.mean())), float(low), float(high), n_boot)


def paired_difference(
    loss_a: np.ndarray,
    loss_b: np.ndarray,
    drug_codes: np.ndarray,
    protein_codes: np.ndarray,
    *,
    mask: np.ndarray | None = None,
    n_boot: int = 2000,
    seed: int = 0,
) -> BootstrapResult:
    """CI for ``rmse(a) - rmse(b)`` on the same pairs and the same resampled weights.

    Negative means ``a`` is better. The interval is on the *difference*, so a shared easy or hard
    entity cancels instead of widening it.
    """
    a, b, d, p = loss_a, loss_b, drug_codes, protein_codes
    if mask is not None:
        a, b, d, p = a[mask], b[mask], d[mask], p[mask]
    rng = np.random.default_rng(seed)
    reps = np.empty(n_boot)
    for i in range(n_boot):
        w = _weights(d, p, rng)
        reps[i] = _root_wmean(a, w) - _root_wmean(b, w)
    low, high = np.nanpercentile(reps, [2.5, 97.5])
    return BootstrapResult(
        float(np.sqrt(a.mean()) - np.sqrt(b.mean())), float(low), float(high), n_boot
    )
