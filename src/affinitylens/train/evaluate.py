"""The evaluation lock: the one place outer test rows are first predicted.

Development (Phases 3-7) never passed a test index to any model or metric. This module loads each
pre-specified row's *saved* per-fold checkpoint, which was selected on validation only, and writes
its validation and test predictions. Nothing is refit and no hyperparameter is revisited.

``runs/evaluation_lock.json`` records the pre-specified rows, the config digests and the git
commit at the moment of unsealing. A rerun is allowed only for the identical row set (it then
only fills in missing predictions); a different row set is refused, so the comparison set cannot be
changed after test results have been seen.
"""

from __future__ import annotations

import json
import subprocess
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from affinitylens.data.prepare import load_split
from affinitylens.models import MODEL_FAMILIES
from affinitylens.train.experiment import ExperimentConfig, load_experiment
from affinitylens.train.runner import SPLIT_DESIGNS, build_task

#: Feature configuration file for each ``record["phase"]`` value.
CONFIG_FILES = {
    "classical": "configs/classical.yaml",
    "phase3": "configs/classical.yaml",  # runs recorded before the tag used the config name
    "neural": "configs/neural.yaml",
    "esm2_35m": "configs/esm.yaml",
}

#: Rows pre-specified for the final evaluation (frozen here, before test results exist). The GNN
#: and the ESM-2 150M rows are deliberately absent: they are conditional and gated (ADR 0008,
#: docs/ESM2.md).
PRESPECIFIED_ROWS = {
    "davis": [
        "mean", "bias", "ridge", "ridge_exact", "xgb", "xgb_exact", "xgb_aft",
        "mlp", "twotower", "mlp_tobit", "twotower_tobit",
        "xgb_esm", "mlp_esm", "twotower_esm", "twotower_tobit_esm",
    ],
    "kiba": [
        "mean", "bias", "ridge", "xgb", "mlp", "twotower", "xgb_esm", "mlp_esm", "twotower_esm",
    ],
}  # fmt: skip


def _git_commit() -> str | None:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True
        )
        return out.stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def _row_phase(runs_dir: Path, dataset: str, row: str) -> str:
    first = next((runs_dir / "results" / dataset / row).glob("*.json"))
    return json.loads(first.read_text(encoding="utf-8"))["phase"]


def open_lock(runs_dir: Path, rows: dict[str, list[str]]) -> dict[str, object]:
    path = runs_dir / "evaluation_lock.json"
    if path.is_file():
        lock = json.loads(path.read_text(encoding="utf-8"))
        if lock["rows"] != rows:
            raise RuntimeError(
                "evaluation lock already opened with a different row set; the comparison set "
                "cannot change after test predictions exist"
            )
        return lock
    digests: dict[str, dict[str, str]] = {}
    for dataset, names in rows.items():
        digests[dataset] = {}
        for name in names:
            cfg = load_experiment(Path(CONFIG_FILES[_row_phase(runs_dir, dataset, name)]))
            digests[dataset][name] = cfg.digest(name, dataset)
    lock = {
        "opened_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "git_commit": _git_commit(),
        "rows": rows,
        "config_digests": digests,
    }
    path.write_text(json.dumps(lock, indent=2, sort_keys=True), encoding="utf-8")
    return lock


def predict_all(dataset: str, *, data_dir: Path, runs_dir: Path, rows: list[str]) -> list[Path]:
    """Write validation and test predictions for every (row, split, fold) of ``rows``."""
    tasks: dict[str, object] = {}
    written: list[Path] = []
    for name in rows:
        phase = _row_phase(runs_dir, dataset, name)
        config: ExperimentConfig = load_experiment(Path(CONFIG_FILES[phase]))
        if phase not in tasks:
            tasks[phase] = build_task(dataset, data_dir, config)
        task = tasks[phase]
        family = MODEL_FAMILIES[config.rows[name].family]
        for split in SPLIT_DESIGNS:
            out = runs_dir / "predictions" / dataset / f"{name}__{split}.parquet"
            if out.is_file():
                written.append(out)
                continue
            plan = load_split(dataset, split, data_dir / "processed")
            frames = []
            for fold_entry in plan["fold_indices"]:
                fold = int(fold_entry["fold"])
                model = family.load(runs_dir / "models" / dataset / name / f"{split}_fold{fold}")
                for part in ("val", "test"):
                    idx = np.asarray(fold_entry[part], dtype=np.int64)
                    frames.append(
                        pd.DataFrame(
                            {
                                "fold": fold,
                                "part": part,
                                "row_idx": idx,
                                "pred": model.predict(task, idx),
                            }
                        )
                    )
            out.parent.mkdir(parents=True, exist_ok=True)
            pd.concat(frames, ignore_index=True).to_parquet(out)
            written.append(out)
    return written
