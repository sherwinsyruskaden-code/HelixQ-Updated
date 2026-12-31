"""Polite, cached HTTP access to free public scientific databases (UniProt, ChEMBL, PubChem, RCSB).

Responses are cached on disk (``data/external/cache``, git-ignored) so a run is repeatable and the
services are not hit twice for the same question. Failures raise :class:`SourceError`; callers turn
them into an explicit "insufficient evidence" state, never into a guess.
"""

from __future__ import annotations

import hashlib
import http.client
import json
import logging
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

log = logging.getLogger(__name__)

ROOT = Path(__file__).resolve().parents[3]
CACHE = ROOT / "data" / "external" / "cache"
USER_AGENT = "AffinityLens-research/0.1 (open-source research software)"


class SourceError(RuntimeError):
    """A public database could not be reached or returned something unusable."""


def _key(url: str, params: dict[str, Any] | None) -> str:
    q = urllib.parse.urlencode(sorted((params or {}).items()))
    return hashlib.sha256(f"{url}?{q}".encode()).hexdigest()[:40]


_gates: dict[str, float] = {}
_gate_lock = threading.Lock()


def _gate(url: str, interval: float) -> None:
    """Space requests to one host at least ``interval`` seconds apart, across all threads."""
    host = urllib.parse.urlsplit(url).netloc
    with _gate_lock:
        now = time.monotonic()
        at = max(now, _gates.get(host, 0.0))
        _gates[host] = at + interval
    if at > now:
        time.sleep(at - now)


def fetch(
    url: str,
    params: dict[str, Any] | None = None,
    *,
    cache: bool = True,
    offline: bool = False,
    timeout: float = 120.0,
    retries: int = 3,
    pause: float = 0.0,
    allow_404: bool = False,
) -> dict[str, Any]:
    """GET ``url`` and return ``{"fetched": iso-time, "url": ..., "body": text}``."""
    path = CACHE / f"{_key(url, params)}.json"
    if cache and path.exists():
        return json.loads(path.read_text(encoding="utf8"))
    if offline:
        raise SourceError(f"offline and not cached: {url}")
    full = url + ("?" + urllib.parse.urlencode(params) if params else "")
    last: Exception | None = None
    for attempt in range(retries):
        try:
            if pause:
                _gate(full, pause)
            req = urllib.request.Request(full, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                body = resp.read().decode("utf8")
            out = {"fetched": datetime.now(UTC).isoformat(timespec="seconds"), "url": full}
            out["body"] = body
            if cache:
                CACHE.mkdir(parents=True, exist_ok=True)
                path.write_text(json.dumps(out), encoding="utf8")
            return out
        except urllib.error.HTTPError as exc:
            if exc.code == 404 and allow_404:
                out = {"fetched": datetime.now(UTC).isoformat(timespec="seconds"), "url": full}
                out |= {"body": "", "status": 404}
                if cache:
                    CACHE.mkdir(parents=True, exist_ok=True)
                    path.write_text(json.dumps(out), encoding="utf8")
                return out
            if exc.code == 404:
                raise SourceError(f"not found (404): {full}") from exc
            last = exc
            if exc.code in (429, 503):  # rate limited or busy: honour Retry-After when given
                wait = exc.headers.get("Retry-After", "") if exc.headers else ""
                time.sleep(min(60.0, float(wait)) if wait.isdigit() else 5.0 * (attempt + 1))
        except (urllib.error.URLError, TimeoutError, OSError, http.client.HTTPException) as exc:
            last = exc
        log.warning("fetch failed (%s), attempt %d of %d: %s", last, attempt + 1, retries, full)
        time.sleep(min(60.0, 3.0 * 2**attempt))
    raise SourceError(f"could not fetch {full}: {last}")


def get_json(url: str, params: dict[str, Any] | None = None, **kw: Any) -> Any:
    rec = fetch(url, params, **kw)
    try:
        return json.loads(rec["body"])
    except json.JSONDecodeError as exc:
        raise SourceError(f"invalid JSON from {url}") from exc


def get_text(url: str, params: dict[str, Any] | None = None, **kw: Any) -> str:
    return fetch(url, params, **kw)["body"]
