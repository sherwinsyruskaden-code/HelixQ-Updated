"""Plain regression metrics, each defined here once and tested against hand-computed values."""

from __future__ import annotations

import numpy as np
from scipy import stats


def _arrays(y_true, y_pred) -> tuple[np.ndarray, np.ndarray]:
    true = np.asarray(y_true, dtype=float)
    pred = np.asarray(y_pred, dtype=float)
    if true.shape != pred.shape or true.ndim != 1:
        raise ValueError(f"expected two 1-D arrays of equal length, got {true.shape}, {pred.shape}")
    if true.size == 0:
        raise ValueError("cannot compute a metric on an empty set")
    if not (np.isfinite(true).all() and np.isfinite(pred).all()):
        raise ValueError("metrics require finite values; found nan or inf")
    return true, pred


def rmse(y_true, y_pred) -> float:
    true, pred = _arrays(y_true, y_pred)
    return float(np.sqrt(np.mean((true - pred) ** 2)))


def mae(y_true, y_pred) -> float:
    true, pred = _arrays(y_true, y_pred)
    return float(np.mean(np.abs(true - pred)))


def pearson(y_true, y_pred) -> float:
    """Pearson correlation; ``nan`` when either side is constant (undefined, not zero)."""
    true, pred = _arrays(y_true, y_pred)
    if true.size < 2 or np.ptp(true) == 0 or np.ptp(pred) == 0:
        return float("nan")
    return float(np.corrcoef(true, pred)[0, 1])


def spearman(y_true, y_pred) -> float:
    true, pred = _arrays(y_true, y_pred)
    if true.size < 2 or np.ptp(true) == 0 or np.ptp(pred) == 0:
        return float("nan")
    return float(stats.spearmanr(true, pred).statistic)


def concordance_index(y_true, y_pred, *, block: int = 1024) -> float:
    """Harrell-style concordance over every pair with distinct true values.

    A pair is concordant when the prediction orders it as the truth does; tied predictions score
    one half. Computed in row blocks so a 24,000-row test fold needs a few MB, not 4 GB.
    """
    true, pred = _arrays(y_true, y_pred)
    concordant = 0.0
    comparable = 0
    for start in range(0, true.size, block):
        t_i = true[start : start + block, None]
        p_i = pred[start : start + block, None]
        higher = t_i > true[None, :]
        comparable += int(higher.sum())
        concordant += float((higher & (p_i > pred[None, :])).sum())
        concordant += 0.5 * float((higher & (p_i == pred[None, :])).sum())
    if comparable == 0:
        return float("nan")
    return concordant / comparable


def regression_report(y_true, y_pred) -> dict[str, float]:
    """The standard continuous-regression metric set."""
    return {
        "rmse": rmse(y_true, y_pred),
        "mae": mae(y_true, y_pred),
        "pearson": pearson(y_true, y_pred),
        "spearman": spearman(y_true, y_pred),
        "ci": concordance_index(y_true, y_pred),
        "n": float(np.asarray(y_true).size),
    }
