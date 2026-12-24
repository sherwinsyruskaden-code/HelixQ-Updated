"""Phase 3 on real Davis data (marker ``data``): resumable validation-only baseline runs."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from affinitylens.data.prepare import load_split
from affinitylens.train.experiment import load_experiment
from affinitylens.train.runner import run_baselines

pytestmark = pytest.mark.data

PROCESSED = Path("data/processed")


@pytest.fixture(scope="module", autouse=True)
def _require_data() -> None:
    if not (PROCESSED / "davis" / "prepare_manifest.json").is_file():
        pytest.skip("run `affinitylens data prepare` first")


def test_run_is_validation_only_resumable_and_selects_on_validation(tmp_path):
    config = load_experiment(Path("configs/classical.yaml"))
    kwargs = {
        "data_dir": Path("data"),
        "runs_dir": tmp_path,
        "rows": ["mean", "bias"],
        "splits": ["cold_drug"],
        "folds": [0],
    }
    first = run_baselines("davis", config, **kwargs)
    assert len(first) == 2
    stamps = {p: p.stat().st_mtime_ns for p in first}
    again = run_baselines("davis", config, **kwargs)
    assert {p: p.stat().st_mtime_ns for p in again} == stamps  # resumed, not recomputed

    record = json.loads(next(p for p in first if p.parent.name == "bias").read_text())
    assert record["evaluated_on"] == "validation"
    assert record["selection_metric"] == "c_rmse"
    fold = load_split("davis", "cold_drug", PROCESSED)["fold_indices"][0]
    assert record["n_val"] == len(fold["val"])
    assert record["n_train"] == len(fold["train"])
    assert np.isfinite(record["val_selected"]["c_rmse"])
    # The bias row must beat the mean on validation for warm entities in random_pair.
    rp = run_baselines("davis", config, **{**kwargs, "splits": ["random_pair"]})
    scores = {p.parent.name: json.loads(p.read_text())["val_selected"]["c_rmse"] for p in rp}
    assert scores["bias"] < scores["mean"]
