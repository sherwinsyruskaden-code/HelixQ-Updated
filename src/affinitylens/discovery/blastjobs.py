"""Persistent, recoverable NCBI BLAST jobs.

A BLAST search is a queued job on NCBI's servers that can take minutes. Each search is stored in
SQLite (the same file as discovery jobs), keyed by the sequence, so that:

* asking again for the same sequence never submits it twice while an earlier request may still run;
* a stopped server resumes polling the *same* NCBI request id instead of starting over;
* a timeout or an outage is kept as such. It is never read as "no similar protein exists";
* a person can retry a stopped search by hand.

States: ``queued`` -> ``submitted`` -> ``running`` -> ``completed`` or ``no_hits``; or one of
``timed_out`` / ``unavailable`` / ``failed`` (all retryable).
"""

from __future__ import annotations

import hashlib
import json
import sqlite3
import threading
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

from affinitylens.discovery import blast, sources

DB = sources.ROOT / "runs" / "app" / "jobs.sqlite"
ACTIVE = ("queued", "submitted", "running")
RETRYABLE = ("timed_out", "unavailable", "failed")
LABEL = {
    "queued": "Queued", "submitted": "Submitted to NCBI", "running": "Running at NCBI",
    "completed": "Completed", "no_hits": "No significant similarity", "timed_out": "Timed out",
    "unavailable": "Service unavailable", "failed": "Failed",
}  # fmt: skip
MAX_TOTAL = 1800.0  # give up waiting (not on the answer) after this long
MAX_ERRORS = 4  # consecutive failed requests before the service counts as unavailable
RID_LIFETIME = 20 * 3600.0  # NCBI keeps a request id for about a day
MIN_RESUBMIT = 60.0
_threads: dict[str, threading.Thread] = {}
_lock = threading.Lock()


class BlastError(sources.SourceError):
    """The search did not produce an answer; ``state`` says why and ``job`` which search it was."""

    def __init__(self, message: str, state: str, job: str) -> None:
        super().__init__(message)
        self.state, self.job = state, job


def job_id(sequence: str) -> str:
    return hashlib.sha256(("blastp-swissprot-v2:" + sequence).encode()).hexdigest()[:32]


def _con() -> sqlite3.Connection:
    Path(DB).parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(DB, timeout=10)
    con.execute(
        "CREATE TABLE IF NOT EXISTS blast_jobs (id TEXT PRIMARY KEY, state TEXT NOT NULL, "
        "updated REAL NOT NULL, doc TEXT NOT NULL)"
    )
    return con


def _save(doc: dict[str, Any]) -> None:
    doc["updated"] = time.time()
    with _con() as con:
        con.execute(
            "INSERT INTO blast_jobs (id, state, updated, doc) VALUES (?, ?, ?, ?) "
            "ON CONFLICT(id) DO UPDATE SET state = excluded.state, updated = excluded.updated, "
            "doc = excluded.doc",
            (doc["id"], doc["state"], doc["updated"], json.dumps(doc)),
        )


def get(jid: str) -> dict[str, Any] | None:
    with _con() as con:
        row = con.execute("SELECT doc FROM blast_jobs WHERE id = ?", (jid,)).fetchone()
    return json.loads(row[0]) if row else None


def recent(n: int = 10) -> list[dict[str, Any]]:
    with _con() as con:
        rows = con.execute(
            "SELECT doc FROM blast_jobs ORDER BY updated DESC LIMIT ?", (n,)
        ).fetchall()
    return [public(json.loads(r[0])) for r in rows]


def public(doc: dict[str, Any]) -> dict[str, Any]:
    keys = (
        "id",
        "state",
        "rid",
        "attempts",
        "polls",
        "error",
        "created",
        "submitted_at",
        "updated",
        "history",
        "rtoe",
    )
    out = {k: doc.get(k) for k in keys} | {
        "label": LABEL[doc["state"]], "length": len(doc["sequence"]),
        "retryable": doc["state"] in RETRYABLE, "active": doc["state"] in ACTIVE,
        "n_hits": len(doc.get("hits") or []),
    }  # fmt: skip
    out["history"] = (doc.get("history") or [])[-8:]
    return out


def _estimate(doc: dict[str, Any]) -> str:
    """NCBI's own time estimate for the search, when it gave one, as text for a message."""
    sec = float(doc.get("rtoe") or 0)
    if sec < 60:
        return ""
    return f" (NCBI estimated {_span(sec)} when it accepted the search)"


def _span(sec: float) -> str:
    return f"about {sec / 3600:.1f} hours" if sec >= 5400 else f"about {round(sec / 60)} minutes"


def _log(doc: dict[str, Any], msg: str) -> None:
    doc.setdefault("history", []).append({"t": round(time.time()), "msg": msg})


def ensure(sequence: str) -> dict[str, Any]:
    """The job for this sequence. An existing one is returned as it is: never a second submission."""
    jid = job_id(sequence)
    with _lock:
        doc = get(jid)
        if doc is None:
            doc = {
                "id": jid, "sequence": sequence, "state": "queued", "rid": None, "rtoe": 0.0,
                "created": time.time(), "submitted_at": None, "attempts": 0, "polls": 0,
                "errors": 0, "next_poll": 0.0, "deadline": None, "error": "", "hits": None,
                "history": [],
            }  # fmt: skip
            _log(doc, "Queued")
            _save(doc)
        return doc


def advance(doc: dict[str, Any], now: Callable[[], float] = time.time) -> dict[str, Any]:
    """Do the next step of one search. Network errors are counted, never turned into answers."""
    t = now()
    try:
        if doc["state"] == "queued":
            if doc["attempts"] and t - (doc["submitted_at"] or 0) < MIN_RESUBMIT:
                doc["next_poll"] = (doc["submitted_at"] or 0) + MIN_RESUBMIT
                return doc
            doc["rid"], doc["rtoe"] = blast.submit(doc["sequence"])
            doc |= {"state": "submitted", "submitted_at": t, "attempts": doc["attempts"] + 1,
                    "deadline": t + MAX_TOTAL, "polls": 0, "errors": 0, "error": ""}  # fmt: skip
            doc["next_poll"] = t + max(blast.POLL_SECONDS, min(doc["rtoe"], 120.0))
            _log(doc, f"Submitted to NCBI as {doc['rid']}" + _estimate(doc))
        elif doc["state"] in ("submitted", "running"):
            if t < doc["next_poll"]:
                return doc
            st, hits = blast.status(doc["rid"])
            doc["polls"] += 1
            doc["errors"] = 0
            if st == "READY":
                doc["hits"] = blast.fetch(doc["rid"]) if hits else []
                doc["state"] = "completed" if doc["hits"] else "no_hits"
                _log(doc, f"Finished with {len(doc['hits'])} similar proteins")
            elif st in ("FAILED", "UNKNOWN"):
                doc |= {"state": "failed", "error": f"NCBI reported the search as {st.lower()}."}
                _log(doc, doc["error"])
            elif t > (doc["deadline"] or 0):
                doc |= {"state": "timed_out", "error": (
                    "NCBI had not finished after "
                    f"{int(MAX_TOTAL // 60)} minutes{_estimate(doc)}. This says nothing about "
                    "whether a similar protein exists; retry later.")}  # fmt: skip
                _log(doc, "Timed out while waiting")
            else:
                doc["state"] = "running"
                doc["next_poll"] = t + min(
                    blast.POLL_SECONDS * (1 + doc["polls"] / 20), 2 * blast.POLL_SECONDS
                )
    except sources.SourceError as exc:
        doc["errors"] += 1
        doc["error"] = str(exc)
        if doc["errors"] >= MAX_ERRORS:
            doc["state"] = "unavailable"
            doc["error"] = f"NCBI BLAST could not be reached ({exc}). Retry later."
            _log(doc, "Service unavailable")
        else:
            doc["next_poll"] = t + min(15.0 * 2 ** doc["errors"], 120.0)  # exponential backoff
            _log(doc, f"Request failed, will retry ({exc})")
    _save(doc)
    return doc


def run(
    jid: str, sleep: Callable[[float], None] = time.sleep, now: Callable[[], float] = time.time
) -> dict[str, Any]:
    """Drive one search to a stopping state. Safe to call after a restart: it resumes."""
    doc = get(jid)
    while doc is not None and doc["state"] in ACTIVE:
        doc = advance(doc, now)
        if doc["state"] in ACTIVE:
            sleep(max(1.0, min(doc["next_poll"] - now(), 60.0)))
    return doc  # type: ignore[return-value]


def start(jid: str, sleep: Callable[[float], None] = time.sleep) -> None:
    """Make sure exactly one thread is driving this search."""
    with _lock:
        th = _threads.get(jid)
        if th is not None and th.is_alive():
            return
        th = threading.Thread(target=run, args=(jid, sleep), daemon=True)
        _threads[jid] = th
        th.start()


def recover() -> int:
    """After a restart, resume every search that was still waiting on NCBI."""
    with _con() as con:
        ids = [
            r[0] for r in con.execute("SELECT id FROM blast_jobs WHERE state IN (?,?,?)", ACTIVE)
        ]
    for jid in ids:
        start(jid)
    return len(ids)


def retry(jid: str) -> dict[str, Any]:
    """Retry a stopped search by hand. If NCBI may still hold the request, resume it."""
    with _lock:
        doc = get(jid)
        if doc is None:
            raise sources.SourceError("There is no such BLAST search.")
        if doc["state"] not in RETRYABLE:
            return doc  # running or finished: nothing to retry, and never a second submission
        t = time.time()
        if (
            doc["rid"]
            and t - (doc["submitted_at"] or 0) < RID_LIFETIME
            and doc["state"] != "failed"
        ):
            doc |= {"state": "running", "errors": 0, "error": "", "next_poll": 0.0,
                    "deadline": t + MAX_TOTAL}  # fmt: skip
            _log(doc, "Retry: resuming the same NCBI request")
        else:
            if t - (doc["submitted_at"] or 0) < MIN_RESUBMIT:
                raise sources.SourceError("A new search can be sent a minute after the last one.")
            doc |= {"state": "queued", "rid": None, "errors": 0, "error": "", "next_poll": 0.0}
            _log(doc, "Retry: sending a new search")
        _save(doc)
    start(jid)
    return doc


def search(
    sequence: str,
    *,
    sleep: Callable[[float], None] = time.sleep,
    now: Callable[[], float] | None = None,
    say: Callable[[str], None] = lambda m: None,
) -> list[dict[str, Any]]:
    """Similar proteins for a sequence. Raises ``BlastError`` (with the reason) when there is none.

    With ``now`` given the search is driven in this thread (tests); otherwise a single background
    thread per search drives it and this call waits for the stored result.
    """
    doc = ensure(sequence)
    jid = doc["id"]
    if now is not None:
        run(jid, sleep, now)
    while True:
        doc = get(jid) or doc
        st = doc["state"]
        if st in ("completed", "no_hits"):
            return doc["hits"] or []
        if st in RETRYABLE:
            raise BlastError(doc["error"] or LABEL[st], st, jid)
        say(f"NCBI BLAST: {LABEL[st].lower()}")
        if now is None:
            start(jid)
        sleep(2.0)
