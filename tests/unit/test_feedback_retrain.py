"""Measurement import, controlled retraining, promotion and rollback (small synthetic target)."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest
from test_external import library

from affinitylens.discovery import chemcheck, evidence, feedback, retrain, targetmodel

HEADER = "compound_id,smiles,target,endpoint,value,unit,assay_id,source,publication,date,comments\n"


def fake_cv(df, seed=0, **_):
    y = df.pact.to_numpy(float)
    return {
        "status": "validated",
        "spearman": 0.70,
        "spearman_ci": [0.6, 0.8],
        "rmse": 0.80 - 0.0001 * len(y),
        "mae": 0.6,
        "r2": 0.4,
        "n_scaffold_groups": 30,
        "interval_coverage_pooled": 0.9,
        "conformal_half_width_90": 1.2,
    }


@pytest.fixture
def world(tmp_path, monkeypatch):
    monkeypatch.setattr(feedback, "DATA", tmp_path / "d")
    monkeypatch.setattr(retrain, "DATA", tmp_path / "d")
    monkeypatch.setattr(evidence, "DATA", tmp_path / "d")
    monkeypatch.setattr(feedback, "STORE", tmp_path / "fb")
    monkeypatch.setattr(targetmodel, "RUNS", tmp_path / "m")
    monkeypatch.setattr(targetmodel, "cross_validate", fake_cv)
    (tmp_path / "d").mkdir()
    mols = [chemcheck.standardise(s).smiles for s in library(160)]
    mols = [mols[i] for i in np.random.default_rng(3).permutation(len(mols))]
    train, extra = mols[:60], mols[60:]
    df = pd.DataFrame(
        {
            "inchikey": [chemcheck.standardise(s).inchikey for s in train],
            "smiles": train,
            "chembl_id": [f"C{i}" for i in range(60)],
            "pact": np.linspace(5, 8, 60),
            "n_measurements": 1,
            "spread": 0.0,
            "n_assays": 1,
        }
    )
    df.to_parquet(tmp_path / "d" / "t.parquet")
    (tmp_path / "d" / "t.report.json").write_text(
        json.dumps(
            {
                "accession": "P1",
                "measurement": "IC50",
                "chembl_target": "CHEMBL1",
                "compounds": 60,
                "retrieved_at": "2026-01-01T00:00:00+00:00",
                "dataset_sha256": targetmodel.data_hash(df),
            }
        )
    )
    model = targetmodel.train(df, key="t", info={"accession": "P1"})
    model.meta["n_compounds"] = 60
    targetmodel.save(model, "t")
    return {"train": train, "extra": extra, "df": df, "tmp": tmp_path}


def csv_of(rows):
    return HEADER + "".join(",".join(map(str, r)) + "\n" for r in rows)


def good(smi, i, value="100", unit="nM", **kw):
    return [
        f"X{i}",
        smi,
        kw.get("target", "P1"),
        kw.get("endpoint", "IC50"),
        value,
        unit,
        f"A{i}",
        "Lab A",
        "10.1/x",
        "2026-01-02",
        "",
    ]


def test_import_validates_converts_and_preserves(world):
    ex = world["extra"]
    rows = [
        good(ex[0], 0, "100", "nM"),
        good(ex[1], 1, "1", "uM"),
        good(ex[2], 2, "7.0", "pActivity"),
        good(ex[3], 3, endpoint="Ki"),
        good("not a smiles", 4),
        good(ex[5], 5, value=">10000"),
        good(ex[6], 6, target="Q9"),
        good(ex[7], 7, unit="furlongs"),
        good(ex[8], 8, value="-1"),
        ["X9", "", "P1", "IC50", "5", "nM", "", "Lab", "", "", ""],
    ]
    r = feedback.import_csv("t", csv_of(rows))
    assert r["accepted"] == 3 and r["n_rejected"] == 7
    reasons = " ".join(x["reason"] for x in r["rejected"])
    for frag in (
        "does not match",
        "cannot be parsed",
        "not an exact",
        "not this target",
        "cannot be converted",
        "missing",
    ):
        assert frag in reasons
    recs = feedback.load("t")
    by = {x["compound_id"]: x for x in recs}
    assert by["X0"]["pact"] == pytest.approx(7.0) and by["X1"]["pact"] == pytest.approx(6.0)
    assert by["X2"]["pact"] == 7.0
    x = by["X0"]
    for f in (
        "source",
        "imported_at",
        "original_value",
        "original_unit",
        "endpoint",
        "inchikey",
        "used_for_training",
        "original_row",
        "upload",
    ):
        assert f in x
    assert (
        x["independent"] is False
        and x["origin"] == "csv_import"
        and x["used_for_training"] is False
    )
    up = feedback.STORE / "t" / "uploads" / x["upload"]
    assert up.read_text() == csv_of(rows)  # original bytes preserved
    with pytest.raises(feedback.FeedbackError, match="already imported"):
        feedback.import_csv("t", csv_of(rows))


def test_duplicates_conflicts_and_known(world):
    ex, tr = world["extra"], world["train"]
    feedback.import_csv("t", csv_of([good(ex[0], 0, "100")]))
    r = feedback.import_csv("t", csv_of([good(ex[0], 0, "100"), good(ex[0], 9, "1000000", "nM")]))
    assert len(r["duplicates"]) == 1 and r["conflicts"] == 1  # second value is 4 log away
    r = feedback.import_csv("t", csv_of([good(tr[0], 20, "100000"), good(tr[1], 21, "10")]))
    assert r["known_compound"] + r["conflicts"] == 2 and r["accepted"] == 0
    assert {x["validation_status"] for x in feedback.load("t")} >= {"valid", "conflict"}
    assert feedback.eligible("t")[0]["compound_id"] == "X0"


def test_dry_run_changes_nothing_and_bad_files_fail(world):
    r = feedback.import_csv("t", csv_of([good(world["extra"][0], 0)]), dry_run=True)
    assert r["accepted"] == 1 and feedback.load("t") == []
    assert not (feedback.STORE / "t").exists()
    with pytest.raises(feedback.FeedbackError, match="Missing column"):
        feedback.import_csv("t", "smiles,value\nCC,1\n")
    with pytest.raises(feedback.FeedbackError, match="no data rows"):
        feedback.import_csv("t", HEADER)
    with pytest.raises(feedback.FeedbackError, match="no curated"):
        feedback.import_csv("nope", csv_of([good("CC", 0)]))


def test_review_submission_only_stores_numbers(world):
    ex = world["extra"]
    items = [
        {"id": "a", "smiles": ex[0], "outcome": "active", "measured": 6.5},
        {"id": "b", "smiles": ex[1], "outcome": "inactive", "measured": None},
        {"id": "c", "smiles": ex[2], "outcome": "active", "measured": 99},
    ]
    r = feedback.submit_review("t", "run1", 1, items)
    assert r["accepted"] == 1 and r["skipped_without_value"] == 2
    rec = feedback.load("t")[0]
    assert rec["origin"] == "manual_review" and rec["independent"] is False
    assert feedback.submit_review("t", "run1", 1, items)["duplicates"]  # no double submission


def import_new(world, n):
    ex = world["extra"]
    rows = [good(ex[i], i, str(10 ** (1 + (i % 4)))) for i in range(n)]
    return feedback.import_csv("t", csv_of(rows))


def test_plan_requires_enough_new_compounds(world):
    import_new(world, 5)
    assert not retrain.plan("t")["ready"]
    with pytest.raises(retrain.RetrainError, match="at least"):
        retrain.train_candidate("t")


def test_candidate_promote_and_rollback(world):
    import_new(world, 30)
    assert retrain.plan("t")["ready"]
    before = targetmodel.load("t")
    old_hash = before.meta["provenance"]["data_sha256"]
    rep = retrain.train_candidate("t")
    assert rep["state"] == "ready" and rep["n_total"] == 90 and rep["promotable"]
    assert targetmodel.load("t").meta["provenance"]["data_sha256"] == old_hash  # active untouched
    with pytest.raises(retrain.RetrainError, match="confirmation"):
        retrain.promote("t", rep["id"], confirm=False)
    ev = retrain.promote("t", rep["id"], confirm=True)
    new = targetmodel.load("t")
    assert new.meta["n_compounds"] == 90 and len(targetmodel.versions("t")) == 1
    ds = pd.read_parquet(world["tmp"] / "d" / "t.parquet")
    assert len(ds) == 90 and new.meta["provenance"]["data_sha256"] == targetmodel.data_hash(ds)
    assert json.loads((world["tmp"] / "d" / "t.report.json").read_text())["compounds"] == 90
    assert all(r["used_for_training"] for r in feedback.load("t"))
    assert retrain.plan("t")["new_compounds"] == 0  # a measurement is never trained on twice
    m = retrain.models("t")
    assert m["active"]["n_compounds"] == 90 and m["versions"][0]["n_compounds"] == 60
    assert [h["action"] for h in m["history"]][:2] == ["promote", "candidate"] and ev["n_new"] == 30
    with pytest.raises(retrain.RetrainError, match="already been promoted"):
        retrain.promote("t", rep["id"], confirm=True)

    vid = m["versions"][0]["id"]
    with pytest.raises(retrain.RetrainError, match="confirmation"):
        retrain.rollback("t", vid, confirm=False)
    retrain.rollback("t", vid, confirm=True)
    back = targetmodel.load("t")
    assert back.meta["provenance"]["data_sha256"] == old_hash
    assert len(pd.read_parquet(world["tmp"] / "d" / "t.parquet")) == 60
    assert not any(r["used_for_training"] for r in feedback.load("t"))
    assert len(targetmodel.versions("t")) == 2  # the promoted model is kept too
    assert retrain.history("t")[-1]["action"] == "rollback"


def test_non_promotable_candidate_refused(world, monkeypatch):
    import_new(world, 25)
    monkeypatch.setattr(
        targetmodel, "cross_validate", lambda df, seed=0, **_: fake_cv(df) | {"rmse": 1.5}
    )
    rep = retrain.train_candidate("t")
    assert not rep["promotable"] and any(not c["passed"] for c in rep["criteria"])
    with pytest.raises(retrain.RetrainError, match="criteria"):
        retrain.promote("t", rep["id"], confirm=True)
    assert targetmodel.load("t").meta["n_compounds"] == 60


def test_corrupt_and_incompatible_rollbacks_are_refused(world):
    import_new(world, 30)
    rep = retrain.train_candidate("t")
    retrain.promote("t", rep["id"], confirm=True)
    vid = targetmodel.versions("t")[0]
    active = targetmodel.load("t").meta["provenance"]["data_sha256"]
    f = targetmodel.RUNS / "t" / "versions" / vid / "model.joblib"
    good_bytes = f.read_bytes()
    f.write_bytes(good_bytes[: len(good_bytes) // 2])  # truncated
    with pytest.raises(retrain.RetrainError, match="cannot be read"):
        retrain.rollback("t", vid, confirm=True)
    assert targetmodel.load("t").meta["provenance"]["data_sha256"] == active
    f.write_bytes(good_bytes)
    # the dataset it needs has gone: refuse rather than restore a mismatched pair
    for p in (world["tmp"] / "d" / "t.history").rglob("*.parquet"):
        p.unlink()
    with pytest.raises(retrain.RetrainError, match="not available"):
        retrain.rollback("t", vid, confirm=True)
    with pytest.raises(retrain.RetrainError, match="Unknown version"):
        retrain.rollback("t", "../x", confirm=True)
    assert len(pd.read_parquet(world["tmp"] / "d" / "t.parquet")) == 90


def test_api_routes(world):
    from fastapi.testclient import TestClient

    from affinitylens.api import app as api_app

    c = TestClient(api_app.app)
    ex = world["extra"]
    text = csv_of([good(ex[i], i, str(10 ** (1 + (i % 4)))) for i in range(30)])
    assert c.get("/api/targets/../feedback").status_code in (404, 405)
    assert c.post("/api/targets/t/feedback/import", json={"text": "a,b\n1,2\n"}).status_code == 409
    r = c.post("/api/targets/t/feedback/import", json={"text": text, "dry_run": True})
    assert r.status_code == 200 and r.json()["accepted"] == 30
    assert c.post("/api/targets/t/feedback/import", json={"text": text}).json()["accepted"] == 30
    g = c.get("/api/targets/t/feedback").json()
    assert g["total"] == 30 and g["retrain"]["plan"]["ready"] and g["models"]["active"]
    rep = retrain.train_candidate("t")
    cid = rep["id"]
    url = f"/api/targets/t/models/candidates/{cid}/promote"
    assert c.post(url, json={}).status_code == 409
    assert c.post(url, json={"confirm": True}).status_code == 200
    vid = c.get("/api/targets/t/models").json()["versions"][0]["id"]
    rb = f"/api/targets/t/models/versions/{vid}/rollback"
    assert c.post(rb, json={"confirm": False}).status_code == 409
    assert c.post(rb, json={"confirm": True}).status_code == 200
    assert c.post("/api/targets/t/models/candidates/zz/discard").status_code == 409
    assert c.get("/api/targets/nope/models").json()["active"] is None


def test_independent_report_is_marked_stale_after_the_model_changes(world, monkeypatch) -> None:
    from affinitylens.api import service
    from affinitylens.discovery import external

    monkeypatch.setattr(external, "DATA", world["tmp"] / "d")
    sha = targetmodel.load("t").meta["provenance"]["data_sha256"]
    (world["tmp"] / "d" / "t.external.json").write_text(json.dumps({"status": "inconclusive", "model": {"dataset_sha256": sha}}))  # fmt: skip
    assert service.external_get("t")["stale"] is False
    import_new(world, 30)
    retrain.promote("t", retrain.train_candidate("t")["id"], confirm=True)
    assert service.external_get("t")["stale"] is True
