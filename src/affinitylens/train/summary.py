"""Collect per-fold validation results into a table (descriptive: folds are not independent)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

DAVIS_METRICS = (
    "c_rmse",
    "exact_rmse",
    "exact_pearson",
    "censor_ci",
    "binder_auroc",
    "legacy_rmse",
)
KIBA_METRICS = ("rmse", "mae", "pearson", "spearman", "ci")


def collect(runs_dir: Path, dataset: str) -> pd.DataFrame:
    """One row per (row, split, fold) with the selected hyperparameters' validation metrics."""
    records = []
    for path in sorted((runs_dir / "results" / dataset).glob("*/*.json")):
        rec = json.loads(path.read_text(encoding="utf-8"))
        records.append(
            {
                "row": rec["row"],
                "split": rec["split"],
                "fold": rec["fold"],
                "selected": json.dumps(rec["selected"], sort_keys=True),
                **rec["val_selected"],
            }
        )
    return pd.DataFrame(records)


def summarise(frame: pd.DataFrame, dataset: str) -> pd.DataFrame:
    """Mean and standard deviation over the 5 folds of one seed, per (split, row)."""
    metrics = [m for m in (DAVIS_METRICS if dataset == "davis" else KIBA_METRICS) if m in frame]
    grouped = frame.groupby(["split", "row"])[metrics]
    out = grouped.mean().round(3).astype(str) + " ± " + grouped.std().round(3).astype(str)
    return out.reset_index()


def to_markdown(summary: pd.DataFrame) -> str:
    cols = list(summary.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(str(v) for v in row) + " |" for row in summary.to_numpy()]
    return "\n".join(lines)
