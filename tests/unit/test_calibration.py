"""Interval calibration experiment: publication-grouped splits, source concentration, honesty."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from affinitylens.discovery import calibration, external, targetmodel


def test_conformal_width_is_the_finite_sample_quantile() -> None:
    r = np.arange(1, 10) / 10  # |residual| 0.1 .. 0.9
    # n = 9, level ceil(10 * 0.9) / 9 = 1.0, so the largest residual
    assert calibration.conformal_width(r) == 0.9
    assert np.isnan(calibration.conformal_width(np.array([])))
    big = np.linspace(0, 1, 1001)
    assert abs(calibration.conformal_width(big) - 0.9) < 0.01


def test_groups_follow_the_first_publication() -> None:
    g = calibration.publication_groups([["a"], ["a", "b"], ["b"], [], ["c"]])
    assert g[0] == g[1] and g[0] != g[2] and len(set(g)) == 4


def _data(n=600, groups=30, shift=0.0, seed=1):
    rng = np.random.default_rng(seed)
    g = rng.integers(0, groups, n)
    offset = rng.normal(0, 0.6, groups)[g] * (
        1 + shift
    )  # each publication is off by its own amount
    pred = rng.uniform(5, 9, n)
    y = pred + offset + rng.normal(0, 0.5, n)
    sd = np.full(n, 0.3)
    return y, pred, sd, np.full(n, 0.7), np.full(n, 0.8), g


def test_calibrating_on_other_publications_restores_coverage_that_narrow_intervals_lack() -> None:
    y, pred, sd, sim, hw0, g = _data()
    res = calibration.evaluate(y, pred, sd, sim, hw0, g, splits=100)
    old = res["production_intervals"]["coverage"]["mean"]
    new = res["calibrated_constant_width"]["coverage"]["mean"]
    assert old < 0.8  # the shown width ignores the publication-to-publication offset
    assert 0.8 <= new <= 1.0  # a width fitted on other publications gets close to nominal
    assert (
        res["calibrated_constant_width"]["mean_width"]["mean"]
        > res["production_intervals"]["mean_width"]["mean"]
    )
    assert res["splits_used"] == 100


def test_splits_never_score_a_width_on_the_publications_that_fixed_it(monkeypatch) -> None:
    seen = []
    orig = calibration.conformal_width

    def spy(resid, alpha=calibration.ALPHA):
        seen.append(len(resid))
        return orig(resid, alpha)

    monkeypatch.setattr(calibration, "conformal_width", spy)
    y, pred, sd, sim, hw0, g = _data(n=200, groups=20)
    calibration.evaluate(y, pred, sd, sim, hw0, g, splits=5)
    assert seen and max(seen) < len(y)  # each fit used only part of the records


class Stub:
    def predict(self, smiles):
        n = len(smiles)
        return pd.DataFrame({"pred": np.linspace(6.0, 8.0, n), "spread": np.full(n, 0.3),
                             "nearest_training_similarity": np.full(n, 0.6), "half_width": np.full(n, 1.0)})  # fmt: skip


def _store(tmp_path, monkeypatch, groups):
    monkeypatch.setattr(external, "DATA", tmp_path)
    rng = np.random.default_rng(2)
    recs = [{"smiles": f"C{'C' * (i % 9)}O", "measured": float(7 + rng.normal(0, 1.2)),
             "predicted": 7.0, "publications": [f"pmid:{g}"]} for i, g in enumerate(groups)]  # fmt: skip
    (tmp_path / "t.external.json").write_text(json.dumps({"records": recs, "model": {"dataset_sha256": "x"}, "external_sha256": "y"}))  # fmt: skip
    monkeypatch.setattr(targetmodel, "load", lambda key: Stub())


def test_one_dominant_publication_blocks_the_experiment_and_is_reported(
    tmp_path, monkeypatch
) -> None:
    _store(tmp_path, monkeypatch, [1] * 150 + list(range(2, 30)))
    out = calibration.run("t", splits=10)
    assert out["status"] == "insufficient_data"
    assert out["source_analysis"]["largest_group_share"] > 0.7
    assert "largest holding" in out["reason"]
    assert out["source_analysis"]["without_largest_group"]["n"] == 28


def test_enough_independent_publications_give_a_stored_experiment(tmp_path, monkeypatch) -> None:
    _store(tmp_path, monkeypatch, [i % 30 for i in range(300)])
    out = calibration.run("t", splits=20)
    assert out["status"] == "experimental"
    assert calibration.load("t")["records"] == 300
    assert any("No model has been changed" in s for s in out["limits"])
    assert out["results"]["splits_used"] == 20
    assert calibration.run("nothing")["status"] == "unavailable"


def test_a_truncated_record_list_is_refused(tmp_path, monkeypatch) -> None:
    _store(tmp_path, monkeypatch, [i % 30 for i in range(300)])
    doc = json.loads((tmp_path / "t.external.json").read_text())
    doc["n"] = 5000  # the validation counted more compounds than were stored
    (tmp_path / "t.external.json").write_text(json.dumps(doc))
    out = calibration.run("t", splits=5)
    assert out["status"] == "unavailable" and "5000" in out["reason"]
