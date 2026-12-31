"""Staged novelty checking: batching, evidence, failures and the circuit breaker (all mocked)."""

from __future__ import annotations

import json

import pytest

from affinitylens.discovery import novelty, sources
from affinitylens.discovery.chemcheck import standardise

SMILES = ["CCOc1ccccc1", "CCCOc1ccccc1", "CCCCOc1ccccc1", "CC(C)Oc1ccccc1"]
ROWS = [(standardise(s).inchikey, standardise(s).smiles) for s in SMILES]
REF = novelty.Reference("empty", set())


@pytest.fixture
def services(monkeypatch):
    calls = {"batch": 0, "pubchem": 0}

    def batch(keys, **kw):
        calls["batch"] += 1
        return {
            k: (
                {"chembl_id": "CHEMBL25", "name": "X", "max_phase": "4.0"}
                if k == ROWS[0][0]
                else None
            )
            for k in keys
        }

    def pub(key, smi):
        calls["pubchem"] += 1
        return ("exact", "CID 7") if key == ROWS[1][0] else ("none", None)

    monkeypatch.setattr(novelty.chembl, "molecules_by_inchikeys", batch)
    monkeypatch.setattr(novelty.chembl, "molecule_by_connectivity", lambda b, **kw: [])
    monkeypatch.setattr(novelty, "_pubchem", pub)
    return calls


def test_batch_lookup_classifies_every_status_with_evidence(services):
    out = novelty.classify_many(ROWS, [REF])
    assert services["batch"] == 1  # one ChEMBL request for all four
    assert [o["novelty"] for o in out] == [
        "known_drug", "exact_known", "potentially_novel", "potentially_novel",
    ]  # fmt: skip
    drug = out[0]["novelty_evidence"]
    assert any(e["source"] == "ChEMBL" and e["id"] == "CHEMBL25" and e["url"] for e in drug)
    assert any(e["source"] == "PubChem" and e["id"] == "CID 7" for e in out[1]["novelty_evidence"])
    assert all(e["result"] == "none" for e in out[2]["novelty_evidence"][1:])


def test_a_failed_search_is_never_reported_as_novel(services, monkeypatch):
    def boom(keys, **kw):
        raise sources.SourceError("timeout")

    monkeypatch.setattr(novelty.chembl, "molecules_by_inchikeys", boom)
    monkeypatch.setattr(
        novelty.chembl,
        "molecule_by_inchikey",
        lambda k, **kw: (_ for _ in ()).throw(sources.SourceError("timeout")),
    )
    out = novelty.classify_many(ROWS[2:], [REF])
    assert {o["novelty"] for o in out} == {"insufficient_evidence"}
    assert any(e["result"] == "error" for e in out[0]["novelty_evidence"])


def test_dead_service_is_skipped_after_repeated_failures(monkeypatch):
    seen = {"n": 0}

    def pub(key, smi):
        seen["n"] += 1
        raise sources.SourceError("down")

    monkeypatch.setattr(
        novelty.chembl, "molecules_by_inchikeys", lambda keys, **kw: dict.fromkeys(keys)
    )
    monkeypatch.setattr(novelty.chembl, "molecule_by_connectivity", lambda b, **kw: [])
    monkeypatch.setattr(novelty, "_pubchem", pub)
    health = novelty.Health()
    rows = ROWS * 3
    out = novelty.classify_many(rows, [REF], health=health)
    assert seen["n"] == novelty.Health.LIMIT  # later compounds do not wait on a dead service
    assert health.failures["PubChem"] == novelty.Health.LIMIT
    assert {o["novelty"] for o in out} == {"insufficient_evidence"}


def test_offline_is_insufficient_not_novel():
    out = novelty.classify_many(ROWS[:1], [REF], online=False)
    assert out[0]["novelty"] == "insufficient_evidence"


def test_not_checked_is_a_declared_class():
    assert "not_checked" in novelty.CLASSES


def test_rate_limit_is_waited_out_and_retried(monkeypatch, tmp_path):
    import io
    import urllib.error

    monkeypatch.setattr(sources, "CACHE", tmp_path)
    sleeps: list[float] = []
    monkeypatch.setattr(sources.time, "sleep", sleeps.append)
    state = {"n": 0}

    class Resp(io.BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    def fake(req, timeout):
        state["n"] += 1
        if state["n"] == 1:
            raise urllib.error.HTTPError(req.full_url, 429, "slow down", {"Retry-After": "7"}, None)
        return Resp(b'{"ok": 1}')

    monkeypatch.setattr(sources.urllib.request, "urlopen", fake)
    assert sources.get_json("https://example.org/x") == {"ok": 1}
    assert 7.0 in sleeps and state["n"] == 2
    sources.get_json("https://example.org/x")  # second call is served from the disk cache
    assert state["n"] == 2


def test_deadline_stops_new_lookups_and_leaves_the_rest_unchecked(services) -> None:
    import time

    out = novelty.classify_many(ROWS, [REF], deadline=time.monotonic() - 1)
    assert out == []  # nothing started after the deadline; the caller marks these not_checked


def test_a_structure_the_server_rejects_does_not_disable_the_service(monkeypatch) -> None:
    def pub(key, smi):
        raise sources.SourceError("could not fetch x: HTTP Error 500: PUGREST.ServerError")

    monkeypatch.setattr(
        novelty.chembl, "molecules_by_inchikeys", lambda keys, **kw: dict.fromkeys(keys)
    )
    monkeypatch.setattr(novelty.chembl, "molecule_by_connectivity", lambda b, **kw: [])
    monkeypatch.setattr(novelty, "_pubchem", pub)
    health = novelty.Health()
    out = novelty.classify_many(ROWS * 3, [REF], health=health)
    assert not health.down("PubChem") and health.failures["PubChem"] == len(ROWS) * 3
    assert {o["novelty"] for o in out} == {"insufficient_evidence"}  # still honest about it


@pytest.mark.pubchem_batch
def test_pubchem_batch_replaces_the_exact_request_and_keeps_failures_honest(monkeypatch) -> None:
    calls: list[str] = []

    def fake_fetch(url, params=None, **kw):
        calls.append(url)
        if "fastidentity" in url:
            return {"status": 404, "body": ""}
        body = {"PropertyTable": {"Properties": [{"CID": 5, "InChIKey": "AAA-X"}]}}
        return {"status": 200, "body": json.dumps(body)}

    monkeypatch.setattr(novelty.sources, "fetch", fake_fetch)
    got = novelty.pubchem_exact_batch(["AAA-X", "BBB-X"])
    assert got == {
        "AAA-X": "5",
        "BBB-X": None,
    }  # a key missing from a good reply is "not in PubChem"
    assert len(calls) == 1 and "AAA-X,BBB-X" in calls[0]  # one request for both
    assert novelty._pubchem("AAA-X", "C", "5") == ("exact", "CID 5")  # no further request for a hit
    assert novelty._pubchem("BBB-X", "C", None) == ("none", None)  # only the connectivity request
    with pytest.raises(novelty.sources.SourceError):
        novelty._pubchem("CCC-X", "C", novelty.sources.SourceError("down"))

    def broken(url, params=None, **kw):
        return {"status": 200, "body": "not json"}

    monkeypatch.setattr(novelty.sources, "fetch", broken)
    with pytest.raises(novelty.sources.SourceError):
        novelty.pubchem_exact_batch(["AAA-X"])
