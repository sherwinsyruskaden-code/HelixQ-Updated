"""Experiment definition and nested hyperparameter selection for one (row, split, fold).

Hyperparameters are chosen on the validation split only. This module never reads a test row: it
returns a fitted model and its validation scores, and the frozen-test evaluation (Phase 8) is a
separate step that loads the saved model.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from affinitylens.metrics.censored import davis_report
from affinitylens.metrics.regression import regression_report
from affinitylens.models import MODEL_FAMILIES, Model, TaskData

#: Metrics where a lower value is better.
_LOWER_IS_BETTER = {"rmse", "c_rmse", "mae"}


@dataclass(frozen=True, slots=True)
class RowSpec:
    """One comparison row: a model family, a label treatment and its hyperparameter grid."""

    name: str
    family: str
    label_mode: str
    grid: tuple[dict[str, Any], ...]
    datasets: tuple[str, ...] = ("davis", "kiba")


@dataclass(frozen=True, slots=True)
class ExperimentConfig:
    seed: int
    drug_features: tuple[str, ...]
    protein_features: tuple[str, ...]
    selection: dict[str, str]
    rows: dict[str, RowSpec] = field(default_factory=dict)
    name: str = "classical"

    def digest(self, row: str, dataset: str) -> str:
        """Hash of everything that determines a row's result, for resumability."""
        spec = self.rows[row]
        payload = {
            "seed": self.seed,
            "features": [self.drug_features, self.protein_features],
            "selection": self.selection[dataset],
            "row": [spec.family, spec.label_mode, spec.grid],
            "dataset": dataset,
        }
        blob = json.dumps(payload, sort_keys=True, default=list).encode()
        return hashlib.sha256(blob).hexdigest()[:16]


def load_experiment(path: Path) -> ExperimentConfig:
    raw = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    rows: dict[str, RowSpec] = {}
    for name, body in raw["rows"].items():
        if body["family"] not in MODEL_FAMILIES:
            raise ValueError(f"row {name!r}: unknown model family {body['family']!r}")
        rows[name] = RowSpec(
            name=name,
            family=body["family"],
            label_mode=body["label_mode"],
            grid=tuple(dict(g) for g in body["grid"]),
            datasets=tuple(body.get("datasets", ("davis", "kiba"))),
        )
    return ExperimentConfig(
        seed=int(raw["seed"]),
        drug_features=tuple(raw["features"]["drug"]),
        protein_features=tuple(raw["features"]["protein"]),
        selection=dict(raw["selection"]),
        rows=rows,
        name=str(raw.get("experiment", "classical")),
    )


def score(task: TaskData, dataset: str, rows: np.ndarray, pred: np.ndarray) -> dict[str, float]:
    """All reportable metrics for a set of rows (Davis: every named protocol)."""
    y = task.labels(rows)
    if dataset == "davis":
        return davis_report(y, task.censored(rows), pred)
    return regression_report(y, pred)


def select_and_fit(
    spec: RowSpec,
    task: TaskData,
    dataset: str,
    selection_metric: str,
    train: np.ndarray,
    val: np.ndarray,
    seed: int,
) -> tuple[Model, dict[str, Any]]:
    """Fit each grid point on ``train``, score on ``val``, keep the best by the metric."""
    family = MODEL_FAMILIES[spec.family]
    trials: list[dict[str, Any]] = []
    best: tuple[float, Model, dict[str, Any]] | None = None
    sign = 1.0 if selection_metric in _LOWER_IS_BETTER else -1.0
    for point in spec.grid:
        hparams = dict(point)
        if spec.family in ("xgboost", "mlp", "twotower", "gnn"):
            hparams.setdefault("seed", seed)
        model = family(spec.label_mode, **hparams).fit(task, train, val)
        metrics = score(task, dataset, val, model.predict(task, val))
        trial: dict[str, Any] = {"hparams": hparams, "val": metrics}
        n_params = getattr(model, "n_params", None)
        if n_params is not None:
            trial["n_params"] = n_params
        best_iter = getattr(model, "best_iteration_", None)
        if best_iter is not None:
            trial["best_iteration"] = best_iter
        trials.append(trial)
        value = sign * metrics[selection_metric]
        if np.isfinite(value) and (best is None or value < best[0]):
            best = (value, model, trial)
    if best is None:
        raise RuntimeError(f"row {spec.name}: no grid point produced a finite validation score")
    return best[1], {
        "selection_metric": selection_metric,
        "selected": best[2]["hparams"],
        "val_selected": best[2]["val"],
        "trials": trials,
    }
