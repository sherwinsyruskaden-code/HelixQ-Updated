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


def test_cpu_and_cuda_predictions_agree():
    from affinitylens import device

    if not device.cuda_usable():
        pytest.skip("needs CUDA")
    registry = json.loads((ROOT / "reports/final/registry.json").read_text())
    prepared = load_prepared("davis", ROOT / "data/processed")
    smiles = str(prepared.drugs["smiles_canonical"].iloc[3])
    sequence = str(prepared.proteins["sequence"].iloc[7])
    before = device.get_default()
    out = {}
    try:
        for dev in ("cpu", "cuda"):
            device.set_default(dev)
            p = Predictor(registry, ROOT / "runs", "davis").predict(
                smiles, sequence, drug_known=True, protein_known=True
            )
            out[dev] = np.array(p.members)
    finally:
        device.set_default(before)
    # bf16 autocast on CUDA vs fp32 on CPU: agreement to a few hundredths of a pKd unit
    assert np.abs(out["cpu"] - out["cuda"]).max() < 0.1


def _page(name: str, timeout: int = 240):
    from streamlit.testing.v1 import AppTest

    return AppTest.from_file(
        str((ROOT / f"app/views/{name}.py").resolve()), default_timeout=timeout
    )


def test_predict_page_makes_a_real_prediction():
    at = _page("predict").run()
    assert not at.exception
    next(b for b in at.button if b.label == "Run prediction").click().run()
    assert not at.exception
    assert any("Predicted pKd" in m.value and "al-readout" in m.value for m in at.markdown)
    res = at.session_state["result"]
    assert 3.0 < res["pred"].value < 12.0
    assert res["pred"].low < res["pred"].value < res["pred"].high
    assert res["device"] in {"cpu", "cuda"}


def test_predict_page_explains_a_prediction():
    at = _page("predict").run()
    next(b for b in at.button if b.label == "Run prediction").click().run()
    next(b for b in at.button if b.label == "Compute explanation").click().run()
    assert not at.exception, [e.value for e in at.exception]
    ex = at.session_state["result"]["explain"]
    assert len(ex["effects"]) > 5
    assert len(ex["per"]) == len(at.session_state["result"]["sequence"])


@pytest.mark.parametrize("name", ["overview", "results", "methods", "candidates"])
def test_read_only_pages_render_from_real_reports(name):
    at = _page(name).run()
    assert not at.exception, [e.value for e in at.exception]
    assert not at.error


def test_optimiser_runs_every_solver_and_labels_optimality():
    at = _page("optimisation").run()
    assert not at.exception, [e.value for e in at.exception]
    next(b for b in at.button if b.label == "Run optimisation").click().run()
    assert not at.exception, [e.value for e in at.exception]
    out = at.session_state["opt_run"]
    assert {"milp_exact", "simulated_quantum_annealing", "top_k"} <= set(out["result"].selector)
    milp = out["result"].set_index("selector").loc["milp_exact"]
    assert bool(milp.proved_optimal)
    best = out["result"][out["result"].feasible].objective.min()
    assert milp.objective <= best + 1e-9  # the exact solver is never beaten by a feasible heuristic


def test_shortlist_page_selects_k_compounds_and_renders_3d():
    at = _page("shortlist").run()
    assert not at.exception, [e.value for e in at.exception]
    next(b for b in at.button if b.label == "Find the shortlist").click().run()
    assert not at.exception, [e.value for e in at.exception]
    out = at.session_state["shortlist"]
    assert len(out["idx"]) == 6
    assert out["proved"]


def test_pages_report_missing_artefacts_instead_of_inventing_output(tmp_path, monkeypatch):
    from affinitylens.ui import data

    monkeypatch.setattr(data, "FINAL", tmp_path / "none")
    monkeypatch.setattr(data, "V2", tmp_path / "none")
    with pytest.raises(data.MissingArtefactError, match="Missing"):
        data.primary_table("davis")
    assert data.artefacts_ready()[0] is False


def test_predict_many_matches_single_predictions_and_reports_bad_input():
    registry = json.loads((ROOT / "reports/final/registry.json").read_text())
    prepared = load_prepared("davis", ROOT / "data/processed")
    smiles = prepared.drugs["smiles_canonical"].iloc[:3].tolist()
    sequence = str(prepared.proteins["sequence"].iloc[0])
    predictor = Predictor(registry, ROOT / "runs", "davis")
    table, errors = predictor.predict_many(
        [*smiles, "not-a-smiles"], sequence, drug_known=[True] * 4, protein_known=True
    )
    assert list(errors) == [3]
    assert "RDKit" in errors[3]
    assert len(table) == 3
    for pos, smi in enumerate(smiles):
        one = predictor.predict(smi, sequence, drug_known=True, protein_known=True)
        assert table.predicted.iloc[pos] == pytest.approx(one.value, abs=0.05)
    assert (table.low < table.predicted).all()
    assert (table.predicted < table.high).all()
