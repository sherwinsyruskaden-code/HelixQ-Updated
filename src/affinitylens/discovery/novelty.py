"""Novelty classification against named reference databases. Never "absolute" novelty.

Classes (from strongest evidence of being known to weakest):

``known_drug``      an exact match to a ChEMBL molecule with max_phase 4 (approved drug)
``exact_known``     an exact match (same standard InChIKey) in a checked reference
``equivalent_known`` same InChIKey connectivity block only (stereoisomer, isotopologue)
``potentially_novel`` not found in *any* of the databases that were successfully searched
``insufficient_evidence`` not found, but at least one search failed or was not run
``not_checked``     never sent to the databases (outside the staged check budget)

"Potentially novel" always means "not found in the databases listed in ``checked``" and says
nothing about the wider literature, patents or unpublished work.
"""

from __future__ import annotations

import json
import logging
import threading
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Any

from affinitylens.discovery import chembl, sources
from affinitylens.discovery.chemcheck import connectivity_block, standardise

log = logging.getLogger(__name__)
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
PUBCHEM_BATCH = 50
_UNSET: Any = object()
CLASSES = (
    "known_drug",
    "exact_known",
    "equivalent_known",
    "potentially_novel",
    "insufficient_evidence",
    "not_checked",
)


@dataclass
class Reference:
    name: str
    keys: set[str]
    blocks: set[str] = field(init=False)

    def __post_init__(self) -> None:
        self.blocks = {connectivity_block(k) for k in self.keys}


@lru_cache(maxsize=1)
def benchmark_reference() -> Reference:
    """All Davis and KIBA benchmark compounds."""
    from affinitylens.data.prepare import load_prepared

    keys: set[str] = set()
    for ds in ("davis", "kiba"):
        for smi in load_prepared(ds, sources.ROOT / "data" / "processed").drugs.smiles_canonical:
            s = standardise(smi)
            if s:
                keys.add(s.inchikey)
    return Reference("Davis/KIBA benchmark compounds", keys)


def pubchem_exact_batch(keys: list[str]) -> dict[str, str | None]:
    """InChIKey to PubChem CID (``None`` when PubChem has no such structure), many per request.

    PubChem answers with the structures it holds and leaves out the rest, so a key missing from a
    successful reply is a real "not in PubChem"; a failed request raises and nothing is inferred.
    """
    out: dict[str, str | None] = {}
    keys = sorted(set(keys))
    for i in range(0, len(keys), PUBCHEM_BATCH):
        part = keys[i : i + PUBCHEM_BATCH]
        rec = sources.fetch(
            f"{PUBCHEM}/inchikey/{','.join(part)}/property/InChIKey/JSON",
            allow_404=True,
            pause=0.25,
            retries=2,
            timeout=60,
        )
        found: dict[str, str] = {}
        if rec.get("status") != 404:
            try:
                rows = json.loads(rec["body"])["PropertyTable"]["Properties"]
                found = {r["InChIKey"]: str(r["CID"]) for r in rows}
            except (KeyError, TypeError, json.JSONDecodeError) as exc:
                raise sources.SourceError(f"unreadable PubChem batch reply: {exc}") from exc
        out |= {k: found.get(k) for k in part}
    return out


def _pubchem(inchikey: str, smiles: str, exact: Any = _UNSET) -> tuple[str, str | None]:
    """('exact'|'connectivity'|'none', note) from PubChem; raises SourceError on failure.

    ``exact`` may carry the result of ``pubchem_exact_batch`` for this key (a CID, ``None`` or an
    exception), which replaces the per-compound exact request.
    """
    if exact is _UNSET:
        rec = sources.fetch(
            f"{PUBCHEM}/inchikey/{inchikey}/cids/JSON",
            allow_404=True,
            pause=0.25,
            retries=2,
            timeout=30,
        )
        if rec.get("status") != 404:
            cids = json.loads(rec["body"])["IdentifierList"]["CID"]
            return "exact", f"CID {cids[0]}"
    elif isinstance(exact, Exception):
        raise exact
    elif exact:
        return "exact", f"CID {exact}"
    rec = sources.fetch(
        f"{PUBCHEM}/fastidentity/smiles/{urllib.parse.quote(smiles, safe='')}/cids/JSON",
        {"identity_type": "same_connectivity"},
        allow_404=True,
        pause=0.25,
        retries=1,  # a structure PubChem rejects (HTTP 500) is rejected every time
        timeout=30,
    )
    if rec.get("status") != 404:
        body = json.loads(rec["body"])
        cids = body.get("IdentifierList", {}).get("CID", [])
        if cids:
            return "connectivity", f"CID {cids[0]}"
    return "none", None


class Health:
    """Tracks external-service failures so a dead service is skipped, not retried per compound."""

    LIMIT = 4  # consecutive failures before a service is treated as unavailable for the run

    def __init__(self) -> None:
        self.streak: dict[str, int] = {}
        self.failures: dict[str, int] = {}
        self.current = ""  # the service being asked now, for progress display
        self._lock = threading.Lock()

    def ok(self, service: str) -> None:
        with self._lock:
            self.streak[service] = 0

    def fail(self, service: str, *, structure_specific: bool = False) -> None:
        """Count a failure. A structure the server rejects says nothing about the service itself."""
        with self._lock:
            if not structure_specific:
                self.streak[service] = self.streak.get(service, 0) + 1
            self.failures[service] = self.failures.get(service, 0) + 1

    def down(self, service: str) -> bool:
        return self.streak.get(service, 0) >= self.LIMIT


CHEMBL_URL = "https://www.ebi.ac.uk/chembl/compound_report_card/"
PUBCHEM_URL = "https://pubchem.ncbi.nlm.nih.gov/compound/"


def classify(
    inchikey: str,
    smiles: str,
    references: list[Reference],
    *,
    online: bool = True,
    chembl_hit: Any = _UNSET,
    pubchem_hit: Any = _UNSET,
    health: Health | None = None,
) -> dict[str, Any]:
    """Classify one structure and keep the evidence behind the class.

    ``chembl_hit`` may carry a batch-lookup result (a molecule dict, ``None`` for no match, or an
    exception if the batch failed) so the exact ChEMBL check is not repeated per compound;
    ``pubchem_hit`` does the same for the exact PubChem check.
    """
    health = health or Health()
    checked: list[str] = []
    failed: list[str] = []
    exact: list[str] = []
    equiv: list[str] = []
    evidence: list[dict[str, Any]] = []
    drug_name: str | None = None
    is_drug = False
    block = connectivity_block(inchikey)
    for ref in references:
        checked.append(ref.name)
        if inchikey in ref.keys:
            exact.append(ref.name)
            evidence.append({"source": ref.name, "result": "exact"})
        elif block in ref.blocks:
            equiv.append(ref.name)
            evidence.append({"source": ref.name, "result": "connectivity"})
        else:
            evidence.append({"source": ref.name, "result": "none"})
    if online:
        if health.down("ChEMBL"):
            failed.append("ChEMBL (service unavailable, skipped after repeated failures)")
            evidence.append({"source": "ChEMBL", "result": "error", "error": "service unavailable"})
        else:
            try:
                health.current = "ChEMBL"
                m = chembl.molecule_by_inchikey(inchikey) if chembl_hit is _UNSET else chembl_hit
                if isinstance(m, Exception):
                    raise m
                checked.append("ChEMBL")
                health.ok("ChEMBL")
                if m:
                    exact.append(f"ChEMBL {m['chembl_id']}")
                    drug_name = m.get("name")
                    is_drug = str(m.get("max_phase")) in {"4", "4.0"}
                    evidence.append(
                        {"source": "ChEMBL", "result": "exact", "id": m["chembl_id"],
                         "url": CHEMBL_URL + m["chembl_id"], "name": drug_name,
                         "max_phase": m.get("max_phase")}
                    )  # fmt: skip
                else:
                    ids = chembl.molecule_by_connectivity(block)
                    if ids:
                        equiv.append("ChEMBL")
                        evidence.append(
                            {"source": "ChEMBL", "result": "connectivity", "id": ids[0],
                             "url": CHEMBL_URL + ids[0]}
                        )  # fmt: skip
                    else:
                        evidence.append({"source": "ChEMBL", "result": "none"})
            except sources.SourceError as exc:
                health.fail("ChEMBL")
                failed.append(f"ChEMBL ({exc})")
                evidence.append({"source": "ChEMBL", "result": "error", "error": str(exc)[:160]})
        if health.down("PubChem"):
            failed.append("PubChem (service unavailable, skipped after repeated failures)")
            evidence.append(
                {"source": "PubChem", "result": "error", "error": "service unavailable"}
            )
        else:
            try:
                health.current = "PubChem"
                kind, note = (
                    _pubchem(inchikey, smiles)
                    if pubchem_hit is _UNSET
                    else _pubchem(inchikey, smiles, pubchem_hit)
                )
                checked.append("PubChem")
                health.ok("PubChem")
                cid = (note or "").replace("CID ", "")
                url = PUBCHEM_URL + cid if cid else None
                if kind == "exact":
                    exact.append(f"PubChem {note}")
                elif kind == "connectivity":
                    equiv.append(f"PubChem {note}")
                evidence.append({"source": "PubChem", "result": kind, "id": note, "url": url})
            except sources.SourceError as exc:
                health.fail("PubChem", structure_specific="HTTP Error 500" in str(exc))
                failed.append(f"PubChem ({exc})")
                evidence.append({"source": "PubChem", "result": "error", "error": str(exc)[:160]})
            except (KeyError, json.JSONDecodeError) as exc:  # unexpected reply shape
                health.fail("PubChem")
                failed.append(f"PubChem (unreadable reply: {exc})")
                evidence.append(
                    {"source": "PubChem", "result": "error", "error": "unreadable reply"}
                )
    else:
        failed.append("online databases not searched")
    if is_drug:
        status = "known_drug"
    elif exact:
        status = "exact_known"
    elif equiv:
        status = "equivalent_known"
    elif failed:
        status = "insufficient_evidence"
    else:
        status = "potentially_novel"
    return {
        "novelty": status,
        "novelty_matches": exact + equiv,
        "novelty_checked": checked,
        "novelty_not_checked": failed,
        "novelty_evidence": evidence,
        "known_name": drug_name,
    }


def lookup_state(r: dict[str, Any]) -> str:
    """The reader-facing state of one candidate's database search.

    found / not_found / failed / insufficient_evidence / not_checked (pending is a run state).
    ``failed`` means no online database answered at all; ``insufficient_evidence`` means one
    answered and another did not.
    """
    st = r.get("novelty") or "not_checked"
    if st in ("known_drug", "exact_known", "equivalent_known"):
        return "found"
    if st == "potentially_novel":
        return "not_found"
    if st == "insufficient_evidence":
        checked = r.get("novelty_checked") or []
        return "insufficient_evidence" if {"ChEMBL", "PubChem"} & set(checked) else "failed"
    return "not_checked"


def classify_many(
    rows: list[tuple[str, str]],
    references: list[Reference],
    *,
    online: bool = True,
    health: Health | None = None,
    batch: int = 25,
    deadline: float | None = None,
    workers: int = 3,
    progress: Any = None,
) -> list[dict[str, Any]]:
    """Classify ``(inchikey, smiles)`` pairs; ChEMBL exact matches are looked up in batches.

    Up to ``workers`` structures are searched at once. Requests to one host are still spaced by
    ``sources._gate``, so the public services' limits are respected. With a ``deadline``
    (``time.monotonic()`` value) no new compound is started after it. The result is the longest
    prefix of ``rows`` that finished; the caller leaves the rest ``not_checked``. A failed lookup
    stays ``insufficient_evidence``; it is never turned into "not found".
    ``progress(done, total, result)`` is called as each structure finishes.
    """
    health = health or Health()
    hits: dict[str, Any] = {}
    if online:
        for i in range(0, len(rows), batch):
            keys = sorted({k for k, _ in rows[i : i + batch]})
            if health.down("ChEMBL"):
                break
            try:
                health.current = "ChEMBL"
                hits |= chembl.molecules_by_inchikeys(keys)
                health.ok("ChEMBL")
            except sources.SourceError as exc:
                health.fail("ChEMBL")
                hits |= dict.fromkeys(keys, exc)
    pc: dict[str, Any] = {}
    if online:
        for i in range(0, len(rows), PUBCHEM_BATCH * 4):
            keys = sorted({k for k, _ in rows[i : i + PUBCHEM_BATCH * 4]})
            if health.down("PubChem"):
                break
            try:
                health.current = "PubChem"
                pc |= pubchem_exact_batch(keys)
                health.ok("PubChem")
            except sources.SourceError as exc:
                health.fail("PubChem")
                pc |= dict.fromkeys(keys, exc)
    done = 0
    lock = threading.Lock()

    def one(item: tuple[str, str]) -> dict[str, Any] | None:
        nonlocal done
        k, smi = item
        if deadline is not None and time.monotonic() > deadline:
            return None
        r = classify(
            k,
            smi,
            references,
            online=online,
            chembl_hit=hits.get(k, _UNSET),
            **({"pubchem_hit": pc[k]} if k in pc else {}),
            health=health,
        )
        with lock:
            done += 1
            if progress:
                progress(done, len(rows), r)
        return r

    if workers <= 1 or len(rows) <= 1:
        results = [one(x) for x in rows]
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(one, rows))
    out: list[dict[str, Any]] = []
    for r in results:
        if r is None:
            break
        out.append(r)
    return out
