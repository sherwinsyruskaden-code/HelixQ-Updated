import json

import numpy as np
import pytest

from affinitylens.infer.predict import QueryError, clean_inputs, regime_for
from affinitylens.registry import build_registry
from helpers.synthetic import make_task, split


def test_regime_mapping():
    assert regime_for(True, True) == "random_pair"
    assert regime_for(False, True) == "cold_drug"
    assert regime_for(True, False) == "cold_protein"
    assert regime_for(False, False) == "cold_both"


def test_clean_inputs_accepts_and_canonicalises():
    smi, seq = clean_inputs(" OCC ", "mk v\nlt")
    assert smi == "CCO"
    assert seq == "MKVLT"


@pytest.mark.parametrize(
    ("smiles", "seq", "msg"),
    [
        ("", "MKV", "SMILES"),
        ("not_a_smiles", "MKV", "parse"),
        ("CCO", "", "sequence"),
        ("CCO", "MK1V", "unsupported"),
        ("C" * 500, "MKV", "SMILES"),
    ],
)
def test_clean_inputs_rejects_bad_queries(smiles, seq, msg):
    with pytest.raises(QueryError, match=msg):
        clean_inputs(smiles, seq)


def _write_result(runs, dataset, row, design, fold, value):
    path = runs / "results" / dataset / row / f"{design}_fold{fold}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"val_selected": {"c_rmse": value, "rmse": value}}))


def test_registry_selects_on_validation_only_and_ignores_test(tmp_path):
    runs, reports = tmp_path / "runs", tmp_path / "reports"
    reports.mkdir()
    for ds in ("davis", "kiba"):
        splits = {}
        for design in ("random_pair", "cold_drug", "scaffold", "cold_protein", "cold_both"):
            for k in range(5):
                _write_result(runs, ds, "xgb", design, k, 0.5)
                _write_result(runs, ds, "twotower", design, k, 0.7)
                _write_result(runs, ds, "mean", design, k, 0.1)  # not an allowed row
            row = lambda v: {  # noqa: E731
                "primary_ci": [v, v - 0.1, v + 0.1],
                "conformal_alpha0.1": {"mean_half_width": 1.5, "mean_empirical_coverage": 0.9},
            }
            # Test results say twotower is far better; the registry must not care.
            splits[design] = {"rows": {"xgb": row(0.9), "twotower": row(0.1), "mean": row(0.0)}}
        (reports / f"{ds}_test_results.json").write_text(json.dumps({"splits": splits}))
    reg = build_registry(runs, reports)
    assert reg["davis"]["cold_drug"]["row"] == "xgb"
    assert reg["kiba"]["cold_both"]["checkpoints"][0] == "models/kiba/xgb/cold_both_fold0"
    assert reg["davis"]["random_pair"]["test_primary_ci"][0] == 0.9


def test_predictor_end_to_end_with_real_saved_models(tmp_path):
    from affinitylens.infer import Predictor
    from affinitylens.models import RidgeModel

    task = make_task()
    train, val = split(task)
    runs = tmp_path / "runs"
    for k in range(5):
        RidgeModel(alpha=1.0).fit(task, train, val).save(
            runs / "models" / "davis" / "ridge" / f"random_pair_fold{k}"
        )
    entry = {
        "row": "ridge",
        "checkpoints": [f"models/davis/ridge/random_pair_fold{k}" for k in range(5)],
        "conformal_half_width_90": 1.0,
        "conformal_empirical_coverage_90": 0.9,
        "test_primary_ci": [0.5, 0.4, 0.6],
    }
    # The synthetic models expect 4 drug + 3 protein features, which a real query would not
    # produce, so only the plumbing that precedes feature assembly is exercised here.
    predictor = Predictor({"davis": {"random_pair": entry}}, runs, "davis")
    ens_entry, models = predictor._ensemble("random_pair")
    assert len(models) == 5
    assert np.isfinite(models[0].predict(task, val)).all()
    assert ens_entry["row"] == "ridge"


def test_known_entities_uses_prepared_table_columns():
    import pandas as pd

    from affinitylens.infer.predict import drug_block, known_entities

    drugs = pd.DataFrame({"inchikey_block1": [drug_block("CCO")]})
    proteins = pd.DataFrame({"sequence": ["MKV"]})
    known_drugs, known_seqs = known_entities(drugs, proteins)
    assert drug_block("OCC") in known_drugs  # same molecule, different SMILES string
    assert "MKV" in known_seqs
