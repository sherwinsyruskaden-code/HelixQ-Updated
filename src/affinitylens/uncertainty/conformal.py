"""Split-conformal absolute-residual intervals, calibrated on the *validation* split.

Calibration rows come from the same grouping design as the test rows (a cold-drug validation set
is held out by drug group exactly like the test set), which is the closest available analogue of
group-aware calibration. Exchangeability between validation and test groups is **assumed, not
shown**: groups differ in difficulty, so the coverage guarantee is not formally valid. The
deliverable is therefore *empirical* coverage on the sealed test folds, per design, never a
claimed guarantee.
"""

from __future__ import annotations

import numpy as np


def conformal_quantile(abs_residuals: np.ndarray, alpha: float = 0.1) -> float:
    """The ceil((n+1)(1-alpha))-th smallest calibration residual (infinite if that exceeds n)."""
    n = len(abs_residuals)
    if n == 0:
        raise ValueError("no calibration residuals")
    k = int(np.ceil((n + 1) * (1 - alpha)))
    if k > n:  # too few calibration points for this alpha: the only valid interval is unbounded
        return float("inf")
    return float(np.sort(abs_residuals)[k - 1])


def coverage_report(
    cal_y: np.ndarray,
    cal_pred: np.ndarray,
    test_y: np.ndarray,
    test_pred: np.ndarray,
    alpha: float = 0.1,
) -> dict[str, float]:
    q = conformal_quantile(np.abs(cal_y - cal_pred), alpha)
    covered = np.abs(test_y - test_pred) <= q
    return {
        "target_coverage": 1 - alpha,
        "empirical_coverage": float(covered.mean()),
        "interval_half_width": q,
        "n_calibration": float(len(cal_y)),
        "n_test": float(len(test_y)),
    }
