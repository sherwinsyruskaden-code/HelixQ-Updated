"""Run classical baseline rows over splits and folds: validation only, resumable, MLflow-logged."""

from __future__ import annotations

import json
import logging
import time
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import numpy as np

from affinitylens.data.prepare import LABEL_COLUMN, load_prepared, load_split
from affinitylens.features.store import build_pair_features
from affinitylens.models.base import TaskData
from affinitylens.train.experiment import ExperimentConfig, select_and_fit

log = logging.getLogger(__name__)

SPLIT_DESIGNS = ("random_pair", "cold_drug", "scaffold", "cold_protein", "cold_both")


def build_task(dataset: str, data_dir: Path, config: ExperimentConfig) -> TaskData:
    prepared = load_prepared(dataset, data_dir / "processed")
    features = build_pair_features(
        prepared.interactions,
        prepared.drugs,
        prepared.proteins,
        drug_kinds=config.drug_features,
        protein_kinds=config.protein_features,
        cache_dir=data_dir / "processed" / "features" / dataset,
    )
    davis = dataset == "davis"
    return TaskData(
        interactions=prepared.interactions,
        features=features,
        label_column=LABEL_COLUMN[dataset],
        censored_column="censored" if davis else None,
        kd_column="kd_nm" if davis else None,
        drug_smiles=tuple(prepared.drugs["smiles_canonical"].tolist()),
    )


def _log_mlflow(tracking_uri: str, experiment: str, record: dict[str, Any]) -> None:
    import mlflow

    mlflow.set_tracking_uri(tracking_uri)
    mlflow.set_experiment(experiment)
    with mlflow.start_run(
        run_name=f"{record['dataset']}/{record['row']}/{record['split']}/f{record['fold']}"
    ):
        mlflow.set_tags({k: str(record[k]) for k in ("dataset", "row", "split", "fold", "phase")})
        mlflow.log_param("config_digest", record["config_digest"])
        mlflow.log_params({f"hp_{k}": v for k, v in record["selected"].items()})
        mlflow.log_metrics(
            {f"val_{k}": v for k, v in record["val_selected"].items() if np.isfinite(v)}
        )
        mlflow.log_metric("fit_seconds", record["fit_seconds"])


def run_baselines(
    dataset: str,
    config: ExperimentConfig,
    *,
    data_dir: Path,
    runs_dir: Path,
    rows: Iterable[str] | None = None,
    splits: Iterable[str] = SPLIT_DESIGNS,
    folds: Iterable[int] | None = None,
    tracking_uri: str | None = None,
    phase: str | None = None,
) -> list[Path]:
    """Fit and validate rows. Test indices are never passed to any model or metric here."""
    task = build_task(dataset, data_dir, config)
    names = [r for r in (rows or config.rows) if dataset in config.rows[r].datasets]
    written: list[Path] = []
    for split in splits:
        plan = load_split(dataset, split, data_dir / "processed")
        for fold_entry in plan["fold_indices"]:
            fold = int(fold_entry["fold"])
            if folds is not None and fold not in set(folds):
                continue
            train = np.asarray(fold_entry["train"], dtype=np.int64)
            val = np.asarray(fold_entry["val"], dtype=np.int64)
            for name in names:
                spec = config.rows[name]
                digest = config.digest(name, dataset)
                out = runs_dir / "results" / dataset / name / f"{split}_fold{fold}.json"
                if out.is_file() and json.loads(out.read_text())["config_digest"] == digest:
                    written.append(out)
                    continue
                started = time.perf_counter()
                model, selection = select_and_fit(
                    spec, task, dataset, config.selection[dataset], train, val, config.seed
                )
                record = {
                    "phase": phase or config.name,
                    "dataset": dataset,
                    "row": name,
                    "family": spec.family,
                    "label_mode": spec.label_mode,
                    "split": split,
                    "fold": fold,
                    "seed": config.seed,
                    "config_digest": digest,
                    "n_train": int(train.size),
                    "n_val": int(val.size),
                    "fit_seconds": round(time.perf_counter() - started, 2),
                    "evaluated_on": "validation",
                    **selection,
                }
                model.save(runs_dir / "models" / dataset / name / f"{split}_fold{fold}")
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_text(json.dumps(record, indent=2, sort_keys=True), encoding="utf-8")
                if tracking_uri:
                    _log_mlflow(tracking_uri, "affinitylens", record)
                log.info("%s %s %s fold%d done in %.1fs", dataset, name, split, fold,
                         record["fit_seconds"])  # fmt: skip
                written.append(out)
    return written
