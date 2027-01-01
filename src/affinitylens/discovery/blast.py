"""Find the closest known protein to a sequence that has no exact database match (NCBI BLAST).

Uses the free NCBI BLAST URL API against Swiss-Prot (reviewed UniProt entries). This module holds
the three protocol steps (submit, status, fetch). ``blastjobs`` runs them as a persistent,
recoverable job with polite polling.

A hit is *similarity*, not identity of function. Every figure shown to the user is the best local
alignment: percent identity over the alignment, query coverage, alignment length and E-value.
"""

from __future__ import annotations

import json
import re
import urllib.error
import urllib.parse
import urllib.request
from typing import Any

from affinitylens.discovery import sources

URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
POLL_SECONDS = 60.0  # NCBI asks for at most one status check per search per minute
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


def submit(sequence: str) -> tuple[str, float]:
    """Send the search to NCBI. Returns (request id, seconds NCBI expects it to take)."""
    sub = _http(
        {
            "CMD": "Put", "PROGRAM": "blastp", "DATABASE": "swissprot", "QUERY": sequence,
            "HITLIST_SIZE": str(HITS), "EXPECT": "1e-5", "TOOL": "helixq",
        },
        post=True,
    )  # fmt: skip
    m = re.search(r"RID = (\S+)", sub)
    if not m:
        raise sources.SourceError("NCBI BLAST did not accept the search.")
    rtoe = re.search(r"RTOE = (\d+)", sub)
    return m.group(1), float(rtoe.group(1)) if rtoe else 0.0


def status(rid: str) -> tuple[str, bool]:
    """(WAITING | READY | FAILED | UNKNOWN, whether hits exist) for a submitted search."""
    info = _http({"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid})
    st = (re.search(r"Status=(\w+)", info) or [None, "UNKNOWN"])[1]
    return st, "ThereAreHits=yes" in info


def fetch(rid: str) -> list[dict[str, Any]]:
    raw = _http({"CMD": "Get", "FORMAT_TYPE": "JSON2_S", "RID": rid})
    try:
        return parse_hits(json.loads(raw))
    except (ValueError, KeyError, IndexError) as exc:
        raise sources.SourceError(f"could not read the BLAST result: {exc}") from exc
