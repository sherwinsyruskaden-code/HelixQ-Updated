"""Evaluation metrics: plain regression metrics and the Davis censoring-aware protocols.

Status: IMPLEMENTED (Phase 3). Every Davis metric carries its protocol in its name; none is ever
reported bare. ``c_rmse`` is a project-defined metric, not a complete measure of censored
prediction quality (see ``docs/METHODOLOGY.md``).
"""

from affinitylens.metrics.censored import (
    BINDER_PKD,
    CENSORING_BOUND_PKD,
    binder_report,
    c_rmse,
    censor_aware_ci,
    davis_report,
)
from affinitylens.metrics.regression import (
    concordance_index,
    mae,
    pearson,
    regression_report,
    rmse,
    spearman,
)

__all__ = [
    "BINDER_PKD",
    "CENSORING_BOUND_PKD",
    "binder_report",
    "c_rmse",
    "censor_aware_ci",
    "concordance_index",
    "davis_report",
    "mae",
    "pearson",
    "regression_report",
    "rmse",
    "spearman",
]
