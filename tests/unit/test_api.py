"""Web API: input handling, error paths, and (when saved runs exist) the data and QUBO endpoints."""

import pytest
from fastapi.testclient import TestClient

from affinitylens.api import app as api_app
from affinitylens.api import service

client = TestClient(api_app.app)
HAS_RUNS = bool(service.run_dirs())


def test_health() -> None:
    assert client.get("/api/health").json() == {"ok": True}


def test_job_needs_a_known_target() -> None:
    assert client.post("/api/jobs", json={"target_key": "not_a_target"}).status_code == 400
    assert client.post("/api/jobs", json={}).status_code == 400


def test_unknown_run_is_404_and_paths_are_not_followed() -> None:
    assert client.get("/api/runs/nope-20200101-000000").status_code == 404
    assert client.post("/api/runs/..%2F..%2Fetc/rerank", json={}).status_code in (404, 405)


def test_unknown_job_is_404() -> None:
    assert client.get("/api/jobs/doesnotexist").status_code == 404


def test_predict_rejects_bad_smiles() -> None:
    r = client.post("/api/predict", json={"target_key": "covid19_mpro", "smiles": "not a molecule"})
    assert r.status_code == 200 and "not a valid SMILES" in r.json()["error"]


def test_identify_rejects_junk() -> None:
    r = client.post("/api/identify", json={"sequence": "12345"})
    assert r.status_code == 200 and r.json()["target"] is None and r.json()["problem"]


@pytest.mark.skipif(not HAS_RUNS, reason="no saved discovery runs in this checkout")
def test_rerank_respects_k() -> None:
    run = service.run_dirs()[-1].name
    r = client.post(f"/api/runs/{run}/rerank", json={"k": 5})
    assert r.status_code == 200
    body = r.json()
    assert len(body["candidates"]) <= 5 and body["config"]["k"] == 5


def test_benchmarks_tables():
    r = client.get("/api/benchmarks")
    assert r.status_code == 200
    b = r.json()
    assert set(b) == {"discovery", "uncertainty", "research"}
    assert b["discovery"] and all(
        r["architecture"] and r["validation"] and r["unit"] for r in b["discovery"]
    )
    for t in b["research"]["test_results"] + b["research"]["qubo"] + b["uncertainty"]:
        assert t["header"] and all(len(row) == len(t["header"]) for row in t["rows"])


@pytest.mark.skipif(not HAS_RUNS, reason="no saved discovery run")
def test_exports_carry_predictions_uncertainty_novelty_feasibility_and_selection() -> None:
    import csv
    import io

    run = service.all_entries()[0]["run"]
    r = client.get(f"/api/runs/{run}/export.csv")
    assert r.status_code == 200 and "attachment" in r.headers["content-disposition"]
    rows = list(csv.DictReader(io.StringIO(r.text)))
    assert rows and {"unit", "pred", "low", "high", "spread", "in_domain", "novelty", "novelty_matches",
                     "feasibility", "warnings", "score", "nearest_shortlisted_similarity"} <= set(rows[0])  # fmt: skip
    assert all(x["pred"] and x["low"] and x["high"] and x["unit"] for x in rows)
    d = client.get(f"/api/runs/{run}/export.json").json()
    assert {"support", "model", "selection", "novelty_summary", "note", "candidates"} <= set(d)
    assert d["selection"]["comparison"] and d["selection"]["config"]
    c = d["candidates"][0]
    assert "svg" not in c and "conformer" not in c and "novelty_evidence" in c


def test_cancel_unknown_job_is_409_and_job_list_is_a_list(tmp_path, monkeypatch) -> None:
    from affinitylens.api import jobstore

    monkeypatch.setattr(jobstore, "DB", tmp_path / "jobs.sqlite")
    assert client.post("/api/jobs/nope/cancel").status_code == 409
    assert client.get("/api/jobs").json() == []
