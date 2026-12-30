"""Small SQLite store for discovery jobs, so progress survives a page reload or a server restart.

One file (``runs/app/jobs.sqlite``), standard library only. A job that was running when the server
stopped cannot continue (its thread is gone), so it is marked ``interrupted`` on the next start
rather than left looking alive.
"""

from __future__ import annotations

import json
import sqlite3
import time
from pathlib import Path
from typing import Any

from affinitylens.discovery.sources import ROOT

DB = ROOT / "runs" / "app" / "jobs.sqlite"
ACTIVE = ("queued", "running")


def _con() -> sqlite3.Connection:
    Path(DB).parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(DB, timeout=10)
    con.execute(
        "CREATE TABLE IF NOT EXISTS jobs (id TEXT PRIMARY KEY, state TEXT NOT NULL, "
        "started REAL NOT NULL, doc TEXT NOT NULL)"
    )
    return con


def save(doc: dict[str, Any]) -> None:
    with _con() as con:
        con.execute(
            "INSERT INTO jobs (id, state, started, doc) VALUES (?, ?, ?, ?) "
            "ON CONFLICT(id) DO UPDATE SET state = excluded.state, doc = excluded.doc",
            (doc["id"], doc["state"], doc["started"], json.dumps(doc, default=str)),
        )


def load(job_id: str) -> dict[str, Any] | None:
    with _con() as con:
        row = con.execute("SELECT doc FROM jobs WHERE id = ?", (job_id,)).fetchone()
    return json.loads(row[0]) if row else None


def recent(n: int = 10) -> list[dict[str, Any]]:
    with _con() as con:
        rows = con.execute("SELECT doc FROM jobs ORDER BY started DESC LIMIT ?", (n,)).fetchall()
    return [json.loads(r[0]) for r in rows]


def interrupt_unfinished() -> int:
    """Mark jobs left queued or running by a stopped server as interrupted."""
    changed = 0
    with _con() as con:
        rows = con.execute("SELECT id, doc FROM jobs WHERE state IN (?, ?)", ACTIVE).fetchall()
        for job_id, raw in rows:
            doc = json.loads(raw)
            doc |= {
                "state": "interrupted", "finished": time.time(),
                "message": "The server stopped while this search was running, so it did not finish. "
                "Start it again.",
            }  # fmt: skip
            con.execute(
                "UPDATE jobs SET state = ?, doc = ? WHERE id = ?",
                ("interrupted", json.dumps(doc, default=str), job_id),
            )
            changed += 1
    return changed
