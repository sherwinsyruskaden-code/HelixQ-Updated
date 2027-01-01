"""Persistent BLAST jobs against recorded response shapes: no network, no real waiting."""

from __future__ import annotations

import itertools
import json

import pytest
from test_blast_uniprot import JSON2

from affinitylens.discovery import blast, blastjobs, sources

SEQ = "M" * 60


class Clock:
    def __init__(self) -> None:
        self.t = 1_000_000.0

    def now(self) -> float:
        return self.t

    def sleep(self, s: float) -> None:
        self.t += s


class Fake:
    """Scripted NCBI: pops one reply per request; an Exception instance is raised."""

    def __init__(self, script) -> None:
        self.script, self.calls = list(script), []

    def __call__(self, params, post=False, timeout=90.0):
        self.calls.append(params)
        r = self.script.pop(0) if self.script else "Status=WAITING"
        if isinstance(r, Exception):
            raise r
        return r

    @property
    def submissions(self) -> int:
        return sum(1 for c in self.calls if c.get("CMD") == "Put")


@pytest.fixture
def env(monkeypatch, tmp_path):
    monkeypatch.setattr(blastjobs, "DB", tmp_path / "jobs.sqlite")
    monkeypatch.setattr(blastjobs.time, "time", lambda: clock.t)
    clock = Clock()
    return clock


def drive(clock, jid):
    return blastjobs.run(jid, clock.sleep, clock.now)


def test_search_completes_and_never_polls_faster_than_allowed(env, monkeypatch) -> None:
    fake = Fake(
        [
            "RID = R1\nRTOE = 5",
            "Status=WAITING",
            "Status=READY\nThereAreHits=yes",
            json.dumps(JSON2),
        ]
    )
    monkeypatch.setattr(blast, "_http", fake)
    hits = blastjobs.search(SEQ, sleep=env.sleep, now=env.now)
    assert hits[0]["accession"] == "P12345"
    doc = blastjobs.get(blastjobs.job_id(SEQ))
    assert doc["state"] == "completed" and doc["rid"] == "R1" and doc["polls"] == 2
    assert fake.submissions == 1
    assert blastjobs.search(SEQ, sleep=env.sleep, now=env.now) == hits  # stored: no new request
    assert fake.submissions == 1


def test_no_similar_protein_is_its_own_state(env, monkeypatch) -> None:
    monkeypatch.setattr(
        blast, "_http", Fake(["RID = R\nRTOE = 1", "Status=READY\nThereAreHits=no"])
    )
    assert blastjobs.search(SEQ, sleep=env.sleep, now=env.now) == []
    assert blastjobs.get(blastjobs.job_id(SEQ))["state"] == "no_hits"


def test_asking_twice_never_submits_twice(env, monkeypatch) -> None:
    fake = Fake(["RID = R1\nRTOE = 1"])
    monkeypatch.setattr(blast, "_http", fake)
    a = blastjobs.ensure(SEQ)
    blastjobs.advance(a, env.now)  # submitted
    b = blastjobs.ensure(SEQ)
    assert b["id"] == a["id"] and b["state"] == "submitted" and b["rid"] == "R1"
    blastjobs.retry(b["id"])  # not retryable while active: no second submission
    assert fake.submissions == 1


def test_timeout_is_not_reported_as_no_similarity(env, monkeypatch) -> None:
    monkeypatch.setattr(blast, "_http", Fake(["RID = R1\nRTOE = 1"]))  # then WAITING forever
    with pytest.raises(blastjobs.BlastError) as e:
        blastjobs.search(SEQ, sleep=env.sleep, now=env.now)
    assert e.value.state == "timed_out" and "nothing about whether" in str(e.value).replace(
        "says ", ""
    )
    assert blastjobs.get(e.value.job)["hits"] is None  # never turned into an empty answer


def test_outage_backs_off_then_reports_service_unavailable(env, monkeypatch) -> None:
    down = sources.SourceError("connection refused")
    fake = Fake([down] * 10)
    monkeypatch.setattr(blast, "_http", fake)
    with pytest.raises(blastjobs.BlastError) as e:
        blastjobs.search(SEQ, sleep=env.sleep, now=env.now)
    assert e.value.state == "unavailable"
    assert len(fake.calls) == blastjobs.MAX_ERRORS  # bounded retries, not a loop
    doc = blastjobs.get(e.value.job)
    assert doc["state"] == "unavailable" and "Retry later" in doc["error"]


def test_retry_resumes_the_same_request_instead_of_resubmitting(env, monkeypatch) -> None:
    fake = Fake(["RID = R1\nRTOE = 1"])  # then WAITING until the deadline
    monkeypatch.setattr(blast, "_http", fake)
    with pytest.raises(blastjobs.BlastError):
        blastjobs.search(SEQ, sleep=env.sleep, now=env.now)
    jid = blastjobs.job_id(SEQ)
    monkeypatch.setattr(blastjobs, "start", lambda *a, **k: None)  # drive by hand below
    doc = blastjobs.retry(jid)
    assert doc["state"] == "running" and doc["rid"] == "R1"
    fake.script += ["Status=READY\nThereAreHits=yes", json.dumps(JSON2)]
    assert drive(env, jid)["state"] == "completed"
    assert fake.submissions == 1


def test_failed_search_needs_a_new_submission_after_a_pause(env, monkeypatch) -> None:
    fake = Fake(["RID = R1\nRTOE = 1", "Status=FAILED"])
    monkeypatch.setattr(blast, "_http", fake)
    with pytest.raises(blastjobs.BlastError) as e:
        blastjobs.search(SEQ, sleep=env.sleep, now=env.now)
    assert e.value.state == "failed"
    monkeypatch.setattr(blastjobs, "start", lambda *a, **k: None)
    env.t += blastjobs.MIN_RESUBMIT + 1
    assert blastjobs.retry(e.value.job)["state"] == "queued"
    fake.script += ["RID = R2\nRTOE = 1", "Status=READY\nThereAreHits=no"]
    assert drive(env, e.value.job)["state"] == "no_hits" and fake.submissions == 2


def test_server_restart_resumes_polling_the_stored_request(env, monkeypatch) -> None:
    fake = Fake(["RID = R9\nRTOE = 1"])
    monkeypatch.setattr(blast, "_http", fake)
    doc = blastjobs.ensure(SEQ)
    blastjobs.advance(doc, env.now)  # submitted, then the process "dies"
    started: list[str] = []
    monkeypatch.setattr(blastjobs, "start", lambda jid, *a, **k: started.append(jid))
    assert blastjobs.recover() == 1 and started == [doc["id"]]
    fake.script += ["Status=READY\nThereAreHits=yes", json.dumps(JSON2)]
    assert drive(env, doc["id"])["state"] == "completed" and fake.submissions == 1
    assert blastjobs.recover() == 0  # finished searches are not resumed


def test_public_view_carries_a_plain_label(env, monkeypatch) -> None:
    monkeypatch.setattr(blast, "_http", Fake(["RID = R1\nRTOE = 1"]))
    blastjobs.advance(blastjobs.ensure(SEQ), env.now)
    p = blastjobs.recent()[0]
    assert (
        p["label"] == "Submitted to NCBI"
        and p["active"]
        and not p["retryable"]
        and "sequence" not in p
    )


def test_status_checks_are_a_minute_apart_and_a_long_queue_is_reported(env, monkeypatch) -> None:
    fake = Fake(["RID = R9\nRTOE = 27359"])  # NCBI quoting 7.6 hours, as it did on a busy day
    monkeypatch.setattr(blast, "_http", fake)
    jid = blastjobs.ensure(SEQ)["id"]
    stamps = []
    orig = blast.status

    def spy(rid):
        stamps.append(env.now())
        return orig(rid)

    monkeypatch.setattr(blast, "status", spy)
    drive(env, jid)
    doc = blastjobs.get(jid)
    assert doc["state"] == "timed_out" and "says nothing about whether" in doc["error"]
    assert "NCBI estimated about 7.6 hours" in doc["error"]
    assert min(b - a for a, b in itertools.pairwise(stamps)) >= 60.0
    assert fake.submissions == 1
    assert blastjobs.public(doc)["rtoe"] == 27359.0
