"""Find the closest known protein to a sequence that has no exact database match (NCBI BLAST).

Uses the free NCBI BLAST URL API against Swiss-Prot (reviewed UniProt entries). The search is a
queued job on NCBI's servers: it is submitted, polled politely (never faster than every 15 s) and
read as JSON. Results are cached on disk by sequence, so repeating a question costs nothing.

A hit is *similarity*, not identity of function. Every figure shown to the user is the best local
alignment: percent identity over the alignment, query coverage, alignment length and E-value.
"""

from __future__ import annotations

import hashlib
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any

from affinitylens.discovery import sources

URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
POLL_SECONDS = 15.0
MAX_WAIT = 600.0
HITS = 5


def _http(params: dict[str, str], post: bool = False, timeout: float = 90.0) -> str:
    data = urllib.parse.urlencode(params).encode() if post else None
    url = URL if post else URL + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, data=data, headers={"User-Agent": sources.USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read().decode("utf8", "replace")
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        raise sources.SourceError(f"NCBI BLAST request failed: {exc}") from exc


def parse_hits(doc: dict[str, Any]) -> list[dict[str, Any]]:
    """Reduce BLAST ``JSON2_S`` output to one row per hit (its best alignment)."""
    search = doc["BlastOutput2"][0]["report"]["results"]["search"]
    qlen = int(search["query_len"])
    out = []
    for h in search.get("hits", []):
        d = h["description"][0]
        best = max(h["hsps"], key=lambda x: float(x["bit_score"]))
        align = int(best["align_len"])
        acc = re.sub(r"\.\d+$", "", str(d.get("accession", "")))
        out.append(
            {
                "accession": acc,
                "title": d.get("title", ""),
                "organism": d.get("sciname", ""),
                "identity": round(int(best["identity"]) / align, 4),
                "coverage": round((int(best["query_to"]) - int(best["query_from"]) + 1) / qlen, 4),
                "alignment_length": align,
                "evalue": float(best["evalue"]),
                "bit_score": float(best["bit_score"]),
            }
        )  # fmt: skip
    return out


def search(
    sequence: str,
    *,
    sleep=time.sleep,
    max_wait: float = MAX_WAIT,
    say=lambda m: None,
) -> list[dict[str, Any]]:
    """Closest Swiss-Prot proteins, best first. Raises ``SourceError`` if NCBI does not answer."""
    key = hashlib.sha256(("blastp-swissprot-v1:" + sequence).encode()).hexdigest()[:32]
    path = sources.CACHE / f"blast-{key}.json"
    if path.exists():
        return json.loads(path.read_text())
    sub = _http(
        {
            "CMD": "Put", "PROGRAM": "blastp", "DATABASE": "swissprot", "QUERY": sequence,
            "HITLIST_SIZE": str(HITS), "EXPECT": "1e-5", "TOOL": "affinitylens",
        },
        post=True,
    )  # fmt: skip
    m = re.search(r"RID = (\S+)", sub)
    if not m:
        raise sources.SourceError("NCBI BLAST did not accept the search.")
    rid = m.group(1)
    rtoe = re.search(r"RTOE = (\d+)", sub)
    waited = 0.0
    wait = max(POLL_SECONDS, min(float(rtoe.group(1)) if rtoe else 0, 60.0))
    while True:
        say(f"Waiting for NCBI BLAST ({int(waited)} s)")
        sleep(wait)
        waited += wait
        wait = POLL_SECONDS
        info = _http({"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid})
        status = (re.search(r"Status=(\w+)", info) or [None, "UNKNOWN"])[1]
        if status == "READY":
            if "ThereAreHits=no" in info:
                hits: list[dict[str, Any]] = []
                break
            raw = _http({"CMD": "Get", "FORMAT_TYPE": "JSON2_S", "RID": rid})
            try:
                hits = parse_hits(json.loads(raw))
            except (ValueError, KeyError, IndexError) as exc:
                raise sources.SourceError(f"could not read the BLAST result: {exc}") from exc
            break
        if status in ("FAILED", "UNKNOWN"):
            raise sources.SourceError(f"NCBI BLAST search {status.lower()}.")
        if waited > max_wait:
            raise sources.SourceError("NCBI BLAST took too long. Try again later.")
    sources.CACHE.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(hits))
    return hits
