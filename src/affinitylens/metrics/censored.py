"""Davis evaluation protocols, kept distinct on purpose.

Davis labels are mixed: 9,125 exact pKd values and 20,931 *censored* pairs whose true pKd is
strictly below 5.0 (ChEMBL records them as ``Kd > 10 uM``; see docs/SPLITS.md). No single number
summarises that honestly, so this module returns separately named protocols and the report never
collapses them:

``exact_*``     metrics on the exact pairs only. Conditional on a pair having a measurable Kd, so
                it says nothing about how well non-binders are recognised.
``c_rmse``      **project-defined, not a literature metric, and not a complete measure of censored
                prediction quality.** Exact pairs contribute the usual squared error; a censored
                pair contributes ``max(pred - 5, 0)**2``, i.e. it is penalised only for predicting
                *above* the censoring bound, because the truth is known only to lie below it.
``censor_ci``   concordance over the pairs whose true ordering is actually known: exact-vs-exact
                with different values, and exact-vs-censored (every exact pKd exceeds every
                censored one). Censored-vs-censored pairs are excluded as unorderable.
``binder_*``    all-pair classification at pKd >= 7, a literature convention (Kd <= 100 nM) rather
                than a derived threshold. Every pair has a known label at this cut, because
                censored pairs are < 5 < 7, so no pair needs excluding.
``legacy_*``    the historical protocol that treats the ceiling as an exact pKd = 5.0. Reported only
                so results can be compared with prior work, and always labelled legacy.
"""

from __future__ import annotations

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score

from affinitylens.metrics.regression import regression_report, rmse

#: pKd at the censoring point: censored pairs have a true pKd strictly below this.
CENSORING_BOUND_PKD = 5.0

#: Binder cut-off (pKd >= 7 is Kd <= 100 nM), the convention used by the DTI literature.
BINDER_PKD = 7.0


def _prepare(pkd, censored, pred):
    y = np.asarray(pkd, dtype=float)
    c = np.asarray(censored, dtype=bool)
    p = np.asarray(pred, dtype=float)
    if not (y.shape == c.shape == p.shape and y.ndim == 1 and y.size):
        raise ValueError("pkd, censored and pred must be non-empty 1-D arrays of equal length")
    if not (np.isfinite(y).all() and np.isfinite(p).all()):
        raise ValueError("pkd and pred must be finite")
    return y, c, p


def c_rmse(pkd, censored, pred) -> float:
    """Project-defined censored RMSE. See the module docstring for what it does *not* measure."""
    y, c, p = _prepare(pkd, censored, pred)
    error = np.where(c, np.maximum(p - CENSORING_BOUND_PKD, 0.0), p - y)
    return float(np.sqrt(np.mean(error**2)))


def censor_aware_ci(pkd, censored, pred, *, block: int = 1024) -> float:
    """Concordance over pairs whose true ordering is determined (see module docstring)."""
    y, c, p = _prepare(pkd, censored, pred)
    exact = ~c
    concordant = 0.0
    comparable = 0
    for start in range(0, y.size, block):
        sl = slice(start, start + block)
        e_i = exact[sl, None]
        y_i = y[sl, None]
        p_i = p[sl, None]
        # i is the higher one: exact, and either exact-and-larger or censored.
        higher = e_i & ((exact[None, :] & (y_i > y[None, :])) | c[None, :])
        comparable += int(higher.sum())
        concordant += float((higher & (p_i > p[None, :])).sum())
        concordant += 0.5 * float((higher & (p_i == p[None, :])).sum())
    return float("nan") if comparable == 0 else concordant / comparable


def binder_report(pkd, censored, pred) -> dict[str, float]:
    """All-pair classification at pKd >= 7, scored with the predicted pKd itself."""
    y, c, p = _prepare(pkd, censored, pred)
    label = (~c) & (y >= BINDER_PKD)
    prevalence = float(label.mean())
    if label.all() or not label.any():
        return {"binder_auroc": float("nan"), "binder_aupr": float("nan"),
                "binder_prevalence": prevalence}  # fmt: skip
    return {
        "binder_auroc": float(roc_auc_score(label, p)),
        "binder_aupr": float(average_precision_score(label, p)),
        "binder_prevalence": prevalence,
    }


def davis_report(pkd, censored, pred) -> dict[str, float]:
    """Every Davis protocol, with the protocol in each key so none can be quoted bare."""
    y, c, p = _prepare(pkd, censored, pred)
    exact = ~c
    report: dict[str, float] = {}
    if exact.any():
        for key, value in regression_report(y[exact], p[exact]).items():
            report[f"exact_{key}"] = value
    report["c_rmse"] = c_rmse(y, c, p)
    report["censor_ci"] = censor_aware_ci(y, c, p)
    report.update(binder_report(y, c, p))
    # Legacy protocol: the ceiling treated as an exact pKd of 5.0.
    legacy_true = np.where(c, CENSORING_BOUND_PKD, y)
    report["legacy_rmse"] = rmse(legacy_true, p)
    report["n_total"] = float(y.size)
    report["n_censored"] = float(c.sum())
    return report
