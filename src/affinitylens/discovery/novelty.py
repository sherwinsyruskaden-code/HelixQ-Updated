"""Novelty classification against named reference databases. Never "absolute" novelty.

Classes (from strongest evidence of being known to weakest):

``known_drug``      an exact match to a ChEMBL molecule with max_phase 4 (approved drug)
``exact_known``     an exact match (same standard InChIKey) in a checked reference
``equivalent_known`` same InChIKey connectivity block only (stereoisomer, isotopologue)
``potentially_novel`` not found in *any* of the databases that were successfully searched
``insufficient_evidence`` not found, but at least one search failed or was not run

"Potentially novel" always means "not found in the databases listed in ``checked``" and says
nothing about the wider literature, patents or unpublished work.
"""

from __future__ import annotations

import json
import logging
import urllib.parse
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Any

from affinitylens.discovery import chembl, sources
from affinitylens.discovery.chemcheck import connectivity_block, standardise

log = logging.getLogger(__name__)
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
CLASSES = (
    "known_drug",
    "exact_known",
    "equivalent_known",
    "potentially_novel",
    "insufficient_evidence",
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


def _pubchem(inchikey: str, smiles: str) -> tuple[str, str | None]:
    """('exact'|'connectivity'|'none', note) from PubChem; raises SourceError on failure."""
    rec = sources.fetch(
        f"{PUBCHEM}/inchikey/{inchikey}/cids/JSON", allow_404=True, pause=0.25, retries=2
    )
    if rec.get("status") != 404:
        cids = json.loads(rec["body"])["IdentifierList"]["CID"]
        return "exact", f"CID {cids[0]}"
    rec = sources.fetch(
        f"{PUBCHEM}/fastidentity/smiles/{urllib.parse.quote(smiles, safe='')}/cids/JSON",
        {"identity_type": "same_connectivity"},
        allow_404=True,
        pause=0.25,
        retries=2,
    )
    if rec.get("status") != 404:
        body = json.loads(rec["body"])
        cids = body.get("IdentifierList", {}).get("CID", [])
        if cids:
            return "connectivity", f"CID {cids[0]}"
    return "none", None


def classify(
    inchikey: str,
    smiles: str,
    references: list[Reference],
    *,
    online: bool = True,
) -> dict[str, Any]:
    checked: list[str] = []
    failed: list[str] = []
    exact: list[str] = []
    equiv: list[str] = []
    drug_name: str | None = None
    is_drug = False
    block = connectivity_block(inchikey)
    for ref in references:
        checked.append(ref.name)
        if inchikey in ref.keys:
            exact.append(ref.name)
        elif block in ref.blocks:
            equiv.append(ref.name)
    if online:
        try:
            m = chembl.molecule_by_inchikey(inchikey)
            checked.append("ChEMBL")
            if m:
                exact.append(f"ChEMBL {m['chembl_id']}")
                drug_name = m.get("name")
                is_drug = str(m.get("max_phase")) in {"4", "4.0"}
            elif chembl.molecule_by_connectivity(block):
                equiv.append("ChEMBL")
        except sources.SourceError as exc:
            failed.append(f"ChEMBL ({exc})")
        try:
            kind, note = _pubchem(inchikey, smiles)
            checked.append("PubChem")
            if kind == "exact":
                exact.append(f"PubChem {note}")
            elif kind == "connectivity":
                equiv.append(f"PubChem {note}")
        except sources.SourceError as exc:
            failed.append(f"PubChem ({exc})")
        except (KeyError, json.JSONDecodeError) as exc:  # unexpected reply shape
            failed.append(f"PubChem (unreadable reply: {exc})")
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
        "known_name": drug_name,
    }
