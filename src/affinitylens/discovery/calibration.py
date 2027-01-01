"""Interval calibration experiment on stored independent measurements.

The production intervals come from scaffold-grouped cross-validation on the training data. On
measurements from other publications they can cover less than their nominal 90 % (BACE1: 84 %).
This module asks whether a width calibrated on independent measurements would cover more, and it
does so without ever scoring an interval on data that fixed its width:

* the independent records are grouped by publication (records sharing a publication are one group);
* many random splits assign whole groups to a calibration half or an evaluation half;
* a split-conformal half-width is computed on the calibration half only and scored on the other;
* the production intervals are scored on the same evaluation halves for comparison.

Nothing here changes a model. The result is a stored experiment (``<key>.calibration.json``) that
says whether external calibration is worth adopting, and its limits.
"""

from __future__ import annotations

import hashlib
import json
import math
from typing import Any

import numpy as np

from . import external, targetmodel

ALPHA = 0.10
MIN_GROUPS = 20  # publication groups needed for a split in two halves to mean anything
MAX_TOP_SHARE = (
    0.4  # one publication holding more than this makes a half-and-half split meaningless
)
MIN_RECORDS = 60
SPLITS = 300


def path(key: str):
    return external.DATA / f"{key}.calibration.json"


def load(key: str) -> dict[str, Any] | None:
    try:
        return json.loads(path(key).read_text(encoding="utf8"))
    except (OSError, json.JSONDecodeError):
        return None


def publication_groups(pubs: list[list[str]]) -> np.ndarray:
    """Group id per record: its first listed publication.

    A record lists several publications only when identical measurements of one compound from
    different publications were merged (under 1 % of records), so the first one stands for it.
    """
    first = [(ps or ["none"])[0] for ps in pubs]
    index = {p: i for i, p in enumerate(sorted(set(first)))}
    return np.array([index[p] for p in first])


def conformal_width(resid: np.ndarray, alpha: float = ALPHA) -> float:
    """Split-conformal half-width: the ceil((n+1)(1-alpha))/n empirical quantile of |residual|."""
    n = len(resid)
    if n == 0:
        return float("nan")
    level = min(1.0, math.ceil((n + 1) * (1 - alpha)) / n)
    return float(np.quantile(np.abs(resid), level, method="higher"))


def _covered(resid: np.ndarray, hw: np.ndarray | float) -> np.ndarray:
    return np.abs(resid) <= hw


def evaluate(
    y: np.ndarray,
    pred: np.ndarray,
    sd: np.ndarray,
    sim: np.ndarray,
    hw0: np.ndarray,
    groups: np.ndarray,
    *,
    splits: int = SPLITS,
    seed: int = 0,
) -> dict[str, Any]:
    """Repeated publication-group splits: calibrate on one half, score both methods on the other."""
    resid = y - pred
    ug = np.unique(groups)
    rng = np.random.default_rng(seed)
    scale = np.maximum(sd, np.quantile(sd, 0.05) if np.ptp(sd) > 0 else 1.0)
    rows = []
    cond_hits = {"below 0.50": [], "0.50 and above": []}
    cond_n = dict.fromkeys(cond_hits, 0)
    for _ in range(splits):
        cal_g = set(rng.permutation(ug)[: len(ug) // 2].tolist())
        cal = np.array([g in cal_g for g in groups])
        ev = ~cal
        if cal.sum() < 10 or ev.sum() < 10:
            continue
        q = conformal_width(resid[cal])
        qs = conformal_width(resid[cal] / scale[cal])  # difficulty-scaled variant
        cov_new = float(_covered(resid[ev], q).mean())
        cov_scaled = float(_covered(resid[ev], qs * scale[ev]).mean())
        cov_old = float(_covered(resid[ev], hw0[ev]).mean())
        rows.append(
            (
                cov_old,
                cov_new,
                cov_scaled,
                float(np.mean(hw0[ev]) * 2),
                2 * q,
                float(np.mean(qs * scale[ev]) * 2),
            )
        )
        for name, m in (("below 0.50", sim < 0.5), ("0.50 and above", sim >= 0.5)):
            mm = ev & m
            if mm.sum():
                cond_hits[name].append(float(_covered(resid[mm], q).mean()))
                cond_n[name] += int(mm.sum())
    R = np.array(rows)
    if not len(R):
        return {"splits_used": 0}

    def summ(col: int) -> dict[str, float]:
        v = R[:, col]
        return {
            "mean": round(float(v.mean()), 3),
            "p5": round(float(np.percentile(v, 5)), 3),
            "p95": round(float(np.percentile(v, 95)), 3),
        }

    return {
        "splits_used": len(R),
        "production_intervals": {"coverage": summ(0), "mean_width": summ(3)},
        "calibrated_constant_width": {"coverage": summ(1), "mean_width": summ(4)},
        "calibrated_scaled_by_ensemble_spread": {"coverage": summ(2), "mean_width": summ(5)},
        "calibrated_constant_width_by_similarity": {
            k: {
                "mean_coverage": round(float(np.mean(v)), 3) if v else None,
                "evaluation_records": cond_n[k],
            }
            for k, v in cond_hits.items()
        },
    }


def source_analysis(
    y: np.ndarray, pred: np.ndarray, groups: np.ndarray, hw0: np.ndarray
) -> dict[str, Any]:
    """How much of the independent evidence comes from a few publications, and what the numbers
    look like without the largest one."""
    from scipy.stats import spearmanr

    counts = np.bincount(groups)
    order = np.argsort(counts)[::-1]
    top = int(order[0])
    rest = groups != top
    out: dict[str, Any] = {
        "publication_groups": len(counts),
        "largest_group_share": round(float(counts[top] / len(y)), 3),
        "two_largest_share": round(float(counts[order[:2]].sum() / len(y)), 3),
    }
    if rest.sum() >= 10 and np.ptp(y[rest]) > 0 and np.ptp(pred[rest]) > 0:
        r = y[rest] - pred[rest]
        out["without_largest_group"] = {
            "n": int(rest.sum()),
            "spearman": round(float(spearmanr(pred[rest], y[rest]).statistic), 3),
            "rmse": round(float(np.sqrt(np.mean(r**2))), 3),
            "interval_coverage": round(float(np.mean(np.abs(r) <= hw0[rest])), 3),
        }
    return out


def run(key: str, *, splits: int = SPLITS) -> dict[str, Any]:
    """Run the experiment for a target that has a stored independent-validation report."""
    rep = external.load(key)
    if not rep or not rep.get("records"):
        return _store(
            key,
            {
                "target": key,
                "status": "unavailable",
                "reason": "No independent-validation records are stored for this target.",
            },
        )
    recs = rep["records"]
    if len(recs) < int(rep.get("n") or 0):
        return _store(
            key,
            {
                "target": key,
                "status": "unavailable",
                "reason": f"Only {len(recs)} of the {rep['n']} independent records are stored, so an analysis of them would not describe the validation. Run the independent validation again.",
            },
        )
    groups = publication_groups([r.get("publications") or [] for r in recs])
    n_groups = len(np.unique(groups))
    model = targetmodel.load(key)
    if model is None:
        return _store(key, {"target": key, "status": "unavailable", "reason": "No trained model."})
    pr = model.predict([r["smiles"] for r in recs])
    y = np.array([r["measured"] for r in recs], float)
    pred = pr["pred"].to_numpy(float)
    sd = pr["spread"].to_numpy(float)
    sim = pr["nearest_training_similarity"].to_numpy(float)
    hw0 = pr["half_width"].to_numpy(float)
    src = source_analysis(y, pred, groups, hw0)
    if (
        len(recs) < MIN_RECORDS
        or n_groups < MIN_GROUPS
        or src["largest_group_share"] > MAX_TOP_SHARE
    ):
        return _store(
            key,
            {
                "target": key,
                "status": "insufficient_data",
                "records": len(recs),
                "source_analysis": src,
                "reason": (
                    f"Calibrating on one half and testing on the other needs at least {MIN_RECORDS} "
                    f"records from {MIN_GROUPS} publications with none holding more than "
                    f"{MAX_TOP_SHARE:.0%} of them. Here: {len(recs)} records, {n_groups} "
                    f"publications, the largest holding {src['largest_group_share']:.0%}."
                ),
            },
        )
    res = evaluate(y, pred, sd, sim, hw0, groups, splits=splits)
    full_q = conformal_width(y - pred)
    out = {
        "target": key,
        "status": "experimental",
        "alpha": ALPHA,
        "records": len(recs),
        "source_analysis": src,
        "model_dataset_sha256": rep.get("model", {}).get("dataset_sha256"),
        "external_sha256": rep.get("external_sha256"),
        "production_half_width_in_domain": round(float(np.median(hw0)), 3),
        "calibrated_half_width_all_records": round(full_q, 3),
        "method": "Split conformal on random halves of publication groups, repeated; the width is fitted on one half and scored on the other. Production intervals are scored on the same evaluation halves.",
        "results": res,
        "limits": [
            "The calibration data are the same independent records that were used to validate the model, so a width fitted on all of them has no held-out check; only the split results above are held-out.",
            "Coverage holds on average for new publications that resemble these; it is not guaranteed for a new target, a new assay type or a very different chemical series.",
            "Publication groups differ in size and assay conditions, so a single split is noisy; the spread across splits is reported.",
            "This is an experiment. No model has been changed and no interval shown in the application was replaced.",
        ],
        "records_sha256": hashlib.sha256(
            json.dumps([r["smiles"] for r in recs]).encode()
        ).hexdigest(),
    }
    return _store(key, out)


def _store(key: str, doc: dict[str, Any]) -> dict[str, Any]:
    p = path(key)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(doc, indent=1), encoding="utf8")
    tmp.replace(p)
    return doc
