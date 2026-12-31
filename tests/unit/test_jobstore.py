"""Job persistence, recovery after a restart, and cancellation."""

from __future__ import annotations

import time

import pytest

from affinitylens.api import jobstore, service


@pytest.fixture(autouse=True)
def db(tmp_path, monkeypatch):
    monkeypatch.setattr(jobstore, "DB", tmp_path / "jobs.sqlite")
    monkeypatch.setattr(service, "JOBS", {})


def _doc(i="a1", state="running"):
    return {"id": i, "state": state, "started": time.time(), "events": [{"i": 0}], "message": ""}


def test_save_load_and_update_roundtrip() -> None:
    jobstore.save(_doc())
    jobstore.save(_doc() | {"state": "done", "message": "ok"})
    got = jobstore.load("a1")
    assert got["state"] == "done" and got["message"] == "ok"
    assert jobstore.load("missing") is None


def test_unfinished_jobs_are_marked_interrupted_after_a_restart() -> None:
    jobstore.save(_doc("r", "running"))
    jobstore.save(_doc("q", "queued"))
    jobstore.save(_doc("d", "done"))
    assert service.recover() == 2
    assert (
        jobstore.load("r")["state"] == "interrupted" and "stopped" in jobstore.load("r")["message"]
    )
    assert jobstore.load("d")["state"] == "done"
    j = service.job_public("r")  # served from the store, with the stages list for the UI
    assert j["state"] == "interrupted" and j["stages"] and j["elapsed"] >= 0


def test_recent_jobs_lists_newest_first() -> None:
    jobstore.save(_doc("old") | {"started": 1.0})
    jobstore.save(_doc("new") | {"started": 2.0})
    assert [j["id"] for j in service.recent_jobs()] == ["new", "old"]


def test_cancel_stops_a_job_at_its_next_progress_report(monkeypatch) -> None:
    from affinitylens.discovery import evidence, pipeline, targets

    t = targets.Target(
        key="k", disease="d", name="n", organism="o", accession="A", sequence="M" * 30
    )
    gate = {"go": False}

    def fake_run(target, cfg, say):
        say(0, "Check the target", "running")
        while not gate["go"]:
            time.sleep(0.02)
        say(1, "Load measured evidence for this target", "next step")  # cancellation lands here
        raise AssertionError("the job should have stopped")

    monkeypatch.setattr(evidence, "available", lambda tt: True)
    monkeypatch.setattr(pipeline, "run", fake_run)
    job = service.start_job(t, pipeline.DiscoveryConfig())
    assert service.start_job(t, pipeline.DiscoveryConfig()) is job  # same target: joins the job
    other = targets.Target(
        key="k2", disease="d", name="n2", organism="o", accession="B", sequence="M" * 30
    )
    with pytest.raises(RuntimeError):  # one job at a time
        service.start_job(other, pipeline.DiscoveryConfig())
    assert service.cancel_job(job.id)["cancel_requested"]
    gate["go"] = True
    for _ in range(200):
        stored = jobstore.load(job.id)
        if stored and stored["state"] not in ("queued", "running"):
            break
        time.sleep(0.05)
    assert job.state == "cancelled" and "Nothing was saved" in job.message and job.run is None
    assert jobstore.load(job.id)["state"] == "cancelled"
    assert service.cancel_job(job.id) is None  # already finished
