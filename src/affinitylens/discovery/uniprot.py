"""UniProt lookups used to identify a pasted protein.

*Exact match*: UniParc stores every distinct sequence once, keyed by its MD5 checksum, and lists the
UniProtKB entries that carry it. A checksum hit means the sequence is identical to a database
sequence, which is the only thing that justifies calling it "the same protein".
*Entry summary*: name, organism, reviewed status, function text, structures.
"""

from __future__ import annotations

import hashlib
from typing import Any

from affinitylens.discovery import sources, variants

BASE = "https://rest.uniprot.org"


def md5_of(sequence: str) -> str:
    return hashlib.md5(sequence.encode(), usedforsecurity=False).hexdigest().upper()


def exact_accessions(sequence: str) -> list[str]:
    """UniProtKB accessions whose sequence is identical to ``sequence`` (may be empty)."""
    js = sources.get_json(
        f"{BASE}/uniparc/search",
        {"query": f"checksum:{md5_of(sequence)}", "format": "json", "size": 5},
        allow_404=True,
    )
    accs: list[str] = []
    for r in (js or {}).get("results", []):
        for a in r.get("uniProtKBAccessions", []):
            a = a.split(".")[0].split("-")[0]  # drop version (P56817.1) and isoform (P56817-2)
            if a not in accs:
                accs.append(a)
    return _reviewed_first(accs)


def _reviewed_first(accs: list[str]) -> list[str]:
    """Curated (Swiss-Prot) entries first; a sequence is often shared with many unreviewed copies."""
    if len(accs) < 2:
        return accs
    try:
        q = " OR ".join(f"accession:{a.split('-')[0]}" for a in accs[:40])
        js = sources.get_json(
            f"{BASE}/uniprotkb/search",
            {
                "query": f"({q}) AND reviewed:true",
                "format": "json",
                "fields": "accession",
                "size": 40,
            },
            allow_404=True,
        )
    except sources.SourceError:
        return accs
    reviewed = {r["primaryAccession"] for r in (js or {}).get("results", [])}
    return sorted(accs, key=lambda a: a.split("-")[0] not in reviewed)


def entry(accession: str) -> dict[str, Any]:
    """The facts shown to the user about one UniProtKB entry."""
    js = sources.get_json(f"{BASE}/uniprotkb/{accession.split('-')[0]}.json")
    desc = js.get("proteinDescription", {})
    name = (
        (desc.get("recommendedName") or {}).get("fullName", {}).get("value")
        or ((desc.get("submissionNames") or [{}])[0].get("fullName", {}).get("value"))
        or js["primaryAccession"]
    )
    function = next(
        (
            t["value"]
            for c in js.get("comments", [])
            if c.get("commentType") == "FUNCTION"
            for t in c.get("texts", [])
        ),
        "",
    )
    pdb = [x["id"] for x in js.get("uniProtKBCrossReferences", []) if x["database"] == "PDB"]
    genes = [g["geneName"]["value"] for g in js.get("genes", []) if g.get("geneName")]
    features = []
    for f in js.get("features", []):
        loc = f.get("location", {})
        a, b = loc.get("start", {}).get("value"), loc.get("end", {}).get("value")
        if f.get("type") in variants.SITE_TYPES and isinstance(a, int) and isinstance(b, int):
            features.append(
                {"type": f["type"], "start": a, "end": b, "description": f.get("description", "")}
            )
    return {
        "features": features,
        "accession": js["primaryAccession"],
        "name": name,
        "organism": js["organism"]["scientificName"],
        "taxon_id": js["organism"].get("taxonId"),
        "reviewed": js.get("entryType", "").startswith("UniProtKB reviewed"),
        "genes": genes[:3],
        "function": function[:400],
        "length": js["sequence"]["length"],
        "sequence": js["sequence"]["value"],
        "n_structures": len(pdb),
        "pdb": pdb[:1],
    }
