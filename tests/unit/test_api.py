"""Web API: input handling, error paths, and (when saved runs exist) the data and QUBO endpoints."""

import pytest
from fastapi.testclient import TestClient

from affinitylens.api import app as api_app
from affinitylens.api import service

client = TestClient(api_app.app)
HAS_RUNS = bool(service.run_dirs())
HAS_MODELS = any((service.ROOT / "runs" / "targets").glob("*/metrics.json"))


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
    if HAS_MODELS:  # trained models are git-ignored, so a fresh checkout has no discovery rows
        assert b["discovery"] and all(
            r["architecture"] and r["validation"] and r["unit"] for r in b["discovery"]
        )
    else:
        assert b["discovery"] == []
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


def test_every_api_path_the_front_end_calls_is_a_route() -> None:
    import re
    from pathlib import Path

    js = Path(__file__).resolve().parents[2] / "frontend" / "app" / "js"
    called = set()
    for f in js.glob("*.js"):
        for m in re.findall(r"/api/[A-Za-z0-9_/${}.\-]*", f.read_text(encoding="utf-8")):
            called.add(re.sub(r"\$\{[^}]*\}", "X", m).rstrip("."))
    patterns = [
        re.sub(r"\{[^}]+\}", "[^/]+", r.path) for r in api_app.app.routes if hasattr(r, "path")
    ]
    for path in called:
        probe = path.replace("export.X", "export.csv")
        assert any(re.fullmatch(p, probe) for p in patterns), f"no route for {path}"


def test_bad_inputs_are_rejected_before_any_work() -> None:
    assert (
        client.post("/api/predict", json={"target_key": "../../x", "smiles": "C"}).status_code
        == 422
    )
    assert (
        client.post("/api/predict", json={"target_key": "t", "smiles": "C" * 5000}).status_code
        == 422
    )
    assert (
        client.post("/api/jobs", json={"target_key": "covid19_mpro", "k": 500}).status_code == 422
    )
    assert client.post("/api/runs/x/rerank", json={"kappa": -1}).status_code == 422
    assert (
        client.post("/api/runs/x/recheck-novelty", json={"mode": "everything"}).status_code == 422
    )
    assert client.get("/api/runs/a..b").status_code == 404


def test_identification_store_is_bounded() -> None:
    from affinitylens.discovery.targets import Target

    t = Target(key="k", disease="d", name="n", organism="o", accession="A", sequence="M" * 50)
    service._ident.clear()
    for i in range(260):
        service.remember(f"id{i}", t)
    assert len(service._ident) == 200 and "id259" in service._ident and "id0" not in service._ident


def test_identify_flow_and_background_similarity(monkeypatch) -> None:
    """A sequence with no identical entry starts a background search; its result is polled."""
    from affinitylens.discovery import resolve

    seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPIL"
    calls = []

    def fake(raw, *, similarity=True, chembl_target=None, organism=None, say=None):
        calls.append(similarity)
        if not similarity:
            return resolve.Resolved(
                None, "none identical", needs_similarity=True, match={"status": "none"}
            )
        say and say("waiting for NCBI")
        return resolve.Resolved(
            None,
            "Closest known protein: X",
            "A similar protein is not the same protein.",
            match={"status": "similar", "identity": 0.5, "coverage": 0.9, "evalue": 1e-9},
        )

    monkeypatch.setattr(resolve, "identify", fake)
    r = client.post("/api/identify", json={"sequence": seq}).json()
    assert r["pending"] and r["needs_similarity"] and r["target"] is None
    import time

    for _ in range(50):
        st = client.get(f"/api/identify/{r['pending']}").json()
        if st["state"] != "running":
            break
        time.sleep(0.05)
    assert st["state"] == "done" and st["result"]["match"]["status"] == "similar"
    assert "not the same protein" in st["result"]["problem"] and calls == [False, True]
    assert client.get("/api/identify/nope").status_code == 404


def test_invalid_sequences_are_explained(monkeypatch) -> None:
    r = client.post(
        "/api/identify", json={"sequence": "ATGGCGTACGATCGATCGGGCTAGCTAGCTAGGATCG"}
    ).json()
    assert r["target"] is None and "DNA or RNA" in r["problem"]
    r = client.post("/api/identify", json={"sequence": "MKTAYIAKQRQISFVKSHFSRQ" + "X" * 5}).json()
    assert "Unsupported" in r["problem"]
    assert (
        client.post(
            "/api/identify", json={"sequence": "M" * 30, "chembl_target": "evil"}
        ).status_code
        == 422
    )


def test_duplicate_job_requests_join_the_running_job(monkeypatch) -> None:
    from affinitylens.discovery.targets import Target

    t = Target(key="dupe_t", disease="", name="n", organism="o", accession="A", sequence="M" * 50)
    running = service.Job("j1", t, state="running")
    monkeypatch.setitem(service.JOBS, "j1", running)
    assert service.start_job(t, service.pipeline.DiscoveryConfig()) is running
    other = Target(
        key="other_t", disease="", name="n", organism="o", accession="B", sequence="M" * 50
    )
    with pytest.raises(RuntimeError, match="already running"):
        service.start_job(other, service.pipeline.DiscoveryConfig())


def test_low_memory_refuses_to_start_training(monkeypatch) -> None:
    from affinitylens.discovery.targets import Target

    monkeypatch.setattr(service, "JOBS", {})
    monkeypatch.setattr(service, "free_memory_mb", lambda: 500.0)
    t = Target(key="mem_t", disease="", name="n", organism="o", accession="A", sequence="M" * 50)
    with pytest.raises(RuntimeError, match="memory"):
        service.start_job(t, service.pipeline.DiscoveryConfig())


def test_prediction_is_refused_without_a_usable_model(monkeypatch) -> None:
    from affinitylens.discovery import targetmodel

    r = client.post("/api/predict", json={"target_key": "no_such_model", "smiles": "CCO"}).json()
    assert r["refused"] and "no trained model" in r["error"]

    def corrupt(key):
        raise targetmodel.ModelUnavailable("The saved model for x cannot be read.")

    monkeypatch.setattr(targetmodel, "load", corrupt)
    r = client.post("/api/predict", json={"target_key": "covid19_mpro", "smiles": "CCO"}).json()
    assert r["refused"] and "cannot be read" in r["error"]


def test_prediction_is_refused_when_the_data_cannot_support_it(monkeypatch) -> None:
    from affinitylens.discovery import targetmodel

    class Stub:
        meta = None  # no provenance needed here

    monkeypatch.setattr(targetmodel, "load", lambda k: Stub())
    monkeypatch.setattr(
        service,
        "_support_for",
        lambda k: {"tier": "insufficient_data", "summary": "Only 40 compounds."},
    )
    r = client.post("/api/predict", json={"target_key": "tiny", "smiles": "CCO"}).json()
    assert r["refused"] and "Only 40 compounds" in r["error"]


def test_review_routes_validate_input(monkeypatch) -> None:
    from affinitylens.api import app as appmod

    client = TestClient(appmod.app)
    assert client.get("/api/runs/..%2Fx/review").status_code == 404
    assert client.get("/api/runs/no-such-run/review").status_code == 404
    r = client.put("/api/runs/no-such-run/review/1/a", json={"status": "bogus"})
    assert r.status_code in (404, 422)


def test_run_listing_survives_a_stopped_run_with_an_empty_shortlist(tmp_path, monkeypatch) -> None:
    run = tmp_path / "abc-20260101-000000"
    run.mkdir()
    (run / "run.json").write_text('{"target": "abc", "created": "x", "stopped_at": 2}')
    (run / "shortlist.csv").write_text("")
    monkeypatch.setattr(service, "RUNS", tmp_path)
    assert client.get("/api/runs").json()[0]["candidates"] == 0
