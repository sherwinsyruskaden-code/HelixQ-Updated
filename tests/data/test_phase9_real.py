"""Phase 9 on real artefacts (marker ``data``): the app's predictor reproduces stored predictions."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from affinitylens.data.prepare import load_prepared, load_split
from affinitylens.infer import Predictor

pytestmark = pytest.mark.data

ROOT = Path(".")


@pytest.fixture(scope="module", autouse=True)
def _require() -> None:
    if not (ROOT / "reports/final/registry.json").is_file() or not (ROOT / "runs/models").is_dir():
        pytest.skip("run the pipeline and scripts/build_registry.py first")


def test_predictor_reproduces_stored_fold_prediction_for_a_known_pair():
    registry = json.loads((ROOT / "reports/final/registry.json").read_text())
    prepared = load_prepared("davis", ROOT / "data/processed")
    entry = registry["davis"]["random_pair"]
    fold0 = load_split("davis", "random_pair", ROOT / "data/processed")["fold_indices"][0]
    row = int(fold0["test"][0])
    inter = prepared.interactions.iloc[row]
    smiles = prepared.drugs.set_index("drug_id").loc[inter.drug_id, "smiles_canonical"]
    sequence = prepared.proteins.set_index("protein_id").loc[inter.protein_id, "sequence"]
    pred = Predictor(registry, ROOT / "runs", "davis").predict(
        smiles, sequence, drug_known=True, protein_known=True
    )
    stored = pd.read_parquet(
        ROOT / f"runs/predictions/davis/{entry['row']}__random_pair.parquet"
    ).query("part == 'test' and row_idx == @row")
    assert len(stored) == 1
    # Member 0 is the fold-0 checkpoint; GPU bf16 and descriptor round-trips allow small noise.
    assert pred.members[0] == pytest.approx(float(stored.pred.iloc[0]), abs=0.05)
    assert pred.design == "random_pair"
    assert pred.low < pred.value < pred.high
    assert np.isfinite(pred.disagreement)


def test_streamlit_app_renders_and_predicts_without_exception():
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(
        str((ROOT / "app/streamlit_app.py").resolve()), default_timeout=180
    ).run()
    assert not at.exception
    at.button[0].click().run()
    assert not at.exception
    assert any("Predicted pKd" in m.label for m in at.metric)
