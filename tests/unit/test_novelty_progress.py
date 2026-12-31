"""Novelty lookups: states, bounded concurrency, progress, resumption and duplicate prevention."""

from __future__ import annotations

import json
import threading
import time

import pandas as pd
import pytest

from affinitylens.api import service
from affinitylens.discovery import novelty, sources


def res(status, checked=("ChEMBL", "PubChem")):
    return {"novelty": status, "novelty_checked": list(checked)}


def test_lookup_states_keep_failure_apart_from_not_found() -> None:
    assert novelty.lookup_state(res("exact_known")) == "found"
    assert novelty.lookup_state(res("known_drug")) == "found"
    assert novelty.lookup_state(res("potentially_novel")) == "not_found"
    assert (
        novelty.lookup_state(res("insufficient_evidence", ("ChEMBL",))) == "insufficient_evidence"
    )
    assert novelty.lookup_state(res("insufficient_evidence", ("Davis/KIBA",))) == "failed"
    assert novelty.lookup_state({"novelty": "not_checked"}) == "not_checked"
    assert novelty.lookup_state({}) == "not_checked"


@pytest.fixture
def fake_classify(monkeypatch):
    calls, lock = [], threading.Lock()

    def classify(key, smi, refs, *, online=True, chembl_hit=None, health=None):
        with lock:
            calls.append(key)
        time.sleep(0.01)
        return {
            "novelty": "potentially_novel",
            "novelty_checked": ["ChEMBL", "PubChem"],
            "key": key,
        }

    monkeypatch.setattr(novelty, "classify", classify)
    monkeypatch.setattr(novelty.chembl, "molecules_by_inchikeys", lambda keys: {})
    return calls


def test_many_structures_run_in_parallel_keep_order_and_report_progress(fake_classify) -> None:
    rows = [(f"K{i}", "C") for i in range(20)]
    seen = []
    out = novelty.classify_many(rows, [], workers=3, progress=lambda d, t, r: seen.append((d, t)))
    assert [o["key"] for o in out] == [k for k, _ in rows]
    assert sorted(d for d, _ in seen) == list(range(1, 21)) and {t for _, t in seen} == {20}


def test_deadline_stops_new_lookups_and_returns_only_a_finished_prefix(fake_classify) -> None:
    rows = [(f"K{i}", "C") for i in range(30)]
    out = novelty.classify_many(rows, [], workers=3, deadline=time.monotonic() - 1)
    assert out == []  # nothing started after the deadline; the caller leaves them not_checked
    out = novelty.classify_many(rows, [], workers=1, deadline=time.monotonic() + 60)
    assert len(out) == 30


def test_requests_to_one_host_are_spaced_across_threads() -> None:
    sources._gates.clear()
    t0 = time.monotonic()
    ts = [
        threading.Thread(target=sources._gate, args=("https://example.org/a", 0.05))
        for _ in range(5)
    ]
    [t.start() for t in ts]
    [t.join() for t in ts]
    assert time.monotonic() - t0 >= 0.19  # five calls, four gaps of 50 ms


def test_health_counts_are_safe_under_threads() -> None:
    h = novelty.Health()
    ts = [
        threading.Thread(target=lambda: [h.fail("PubChem") for _ in range(200)]) for _ in range(4)
    ]
    [t.start() for t in ts]
    [t.join() for t in ts]
    assert h.failures["PubChem"] == 800 and h.down("PubChem")
    h.ok("PubChem")
    assert not h.down("PubChem")


@pytest.fixture
def run(tmp_path):
    d = tmp_path / "r1"
    d.mkdir()
    (d / "run.json").write_text("{}")
    rows = (
        [("found", "exact_known", "['ChEMBL','PubChem']")] * 2
        + [("nf", "potentially_novel", "['ChEMBL','PubChem']")] * 3
        + [("ins", "insufficient_evidence", "['ChEMBL']")] * 2
        + [("fail", "insufficient_evidence", "['Davis/KIBA']")]
        + [("nc", "not_checked", None)] * 12
    )
    pd.DataFrame(rows, columns=["id", "novelty", "novelty_checked"]).to_csv(
        d / "all_candidates.csv", index=False
    )
    service._nworkers.clear()
    return d


def test_coverage_counts_use_distinct_states(run) -> None:
    st = service.novelty_state(run)
    assert st["total"] == 20 and st["attempted"] == 8 and st["coverage"] == pytest.approx(0.4)
    assert st["counts"] == {"found": 2, "not_found": 3, "failed": 1, "insufficient_evidence": 2, "not_checked": 12, "pending": 0}  # fmt: skip
    assert st["worker"]["status"] == "idle" and "eta_seconds" not in st


def test_a_background_check_reports_progress_and_is_never_started_twice(run, monkeypatch) -> None:
    gate = threading.Event()

    def fake(run_, mode, limit, seconds, progress):
        progress({"asked": 5, "answered": 2, "changed": 1, "source": "PubChem"})
        gate.wait(5)
        progress({"asked": 5, "answered": 5, "changed": 3, "source": "PubChem"})
        return {}

    monkeypatch.setattr(service, "recheck_novelty", fake)
    first = service.novelty_start(run, "more", 5)
    assert first["worker"]["status"] == "running"
    time.sleep(0.2)
    second = service.novelty_start(run, "more", 5)  # same run: returned, not duplicated
    assert second["worker"]["status"] == "running" and len(service._nworkers) == 1
    st = service.novelty_state(run)
    assert st["counts"]["pending"] == 3 and st["worker"]["source"] == "PubChem"
    other = run.parent / "r2"
    other.mkdir()
    (other / "all_candidates.csv").write_text((run / "all_candidates.csv").read_text())
    with pytest.raises(ValueError, match="Another novelty check"):
        service.novelty_start(other, "retry", 5)
    gate.set()
    service._nworkers[run.name].join(5)
    assert service.novelty_state(run)["worker"]["status"] == "finished"


def test_failed_check_is_reported_and_an_old_running_state_shows_as_interrupted(
    run, monkeypatch
) -> None:
    def boom(*a, **k):
        raise sources.SourceError("PubChem down")

    monkeypatch.setattr(service, "recheck_novelty", boom)
    service.novelty_start(run, "retry", 5)
    service._nworkers[run.name].join(5)
    w = service.novelty_state(run)["worker"]
    assert w["status"] == "failed" and "PubChem down" in w["message"]
    (run / "novelty_state.json").write_text(
        json.dumps({"status": "running", "asked": 9, "answered": 4})
    )
    service._nworkers.clear()
    assert service.novelty_state(run)["worker"]["status"] == "interrupted"


class _StopError(Exception):
    pass


@pytest.mark.parametrize(
    ("mode", "asked"), [("retry", {"ins", "fail"}), ("more", {"ins", "fail", "nc"})]
)
def test_recheck_never_repeats_successful_lookups(run, monkeypatch, mode, asked) -> None:
    from affinitylens.discovery import novelty, pipeline

    df = pd.read_csv(run / "all_candidates.csv")
    df["inchikey"] = df.id + (df.groupby("id").cumcount()).astype(str)
    df["smiles"] = "C"
    df["score"] = 1.0
    df.to_csv(run / "all_candidates.csv", index=False)
    (run / "run.json").write_text('{"target": "t"}')
    pd.DataFrame({"inchikey": ["x"]}).to_parquet(run.parent / "t.parquet")
    monkeypatch.setattr(pipeline, "DATA", run.parent)
    monkeypatch.setattr(novelty, "benchmark_reference", lambda: novelty.Reference("b", set()))
    seen: list[str] = []

    def fake(rows, *a, **k):
        seen.extend(r[0] for r in rows)
        raise _StopError

    monkeypatch.setattr(novelty, "classify_many", fake)
    with pytest.raises(_StopError):
        service.recheck_novelty(run, mode, 60)
    assert {k.rstrip("0123456789") for k in seen} == asked
