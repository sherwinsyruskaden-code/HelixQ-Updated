"""ChEMBL access (EMBL-EBI, CC BY-SA 3.0): target lookup, activity download, molecule metadata.

Only biochemical (binding, assay type B) records are used, one measurement type per target (never a mixture of IC50, Ki and Kd), and only
exact ("=") values in nM with a pChEMBL value; censored values (">" or "<") and missing values
are excluded and counted, never turned into labels.
"""

from __future__ import annotations

import logging
from typing import Any

from affinitylens.discovery import sources

log = logging.getLogger(__name__)
API = "https://www.ebi.ac.uk/chembl/api/data"
TYPES = ("IC50", "Ki")


def targets_for_accession(accession: str) -> list[dict[str, Any]]:
    """Single-protein ChEMBL targets whose component has this UniProt accession."""
    js = sources.get_json(
        f"{API}/target.json",
        {"target_components__accession": accession, "limit": 20},
    )
    return [t for t in js.get("targets", []) if t.get("target_type") == "SINGLE PROTEIN"]


def count_activities(target: str, std_type: str) -> int:
    js = sources.get_json(f"{API}/activity.json", _filters(target, std_type) | {"limit": 1})
    return int(js["page_meta"]["total_count"])


def _filters(target: str, std_type: str) -> dict[str, Any]:
    return {
        "target_chembl_id": target,
        "standard_type": std_type,
        "standard_relation": "=",
        "standard_units": "nM",
        "pchembl_value__isnull": "false",
        "assay_type": "B",
    }


def best_type(target: str) -> tuple[str, dict[str, int]]:
    """The measurement type with the most exact, pChEMBL-bearing records for the target."""
    counts = {t: count_activities(target, t) for t in TYPES}
    return max(counts, key=lambda t: counts[t]), counts


def fetch_activities(target: str, std_type: str, *, page: int = 500) -> list[dict[str, Any]]:
    """All matching activity records (cached page by page)."""
    rows: list[dict[str, Any]] = []
    params: dict[str, Any] | None = _filters(target, std_type) | {"limit": page, "offset": 0}
    while params is not None:
        js = sources.get_json(f"{API}/activity.json", params, retries=8, timeout=180)
        rows.extend(js.get("activities", []))
        total = js["page_meta"]["total_count"]
        log.info("%s %s: %d of %d records", target, std_type, len(rows), total)
        nxt = js["page_meta"].get("next")
        params = (params | {"offset": params["offset"] + page}) if nxt else None
    return rows


def molecule_by_inchikey(inchikey: str, *, offline: bool = False) -> dict[str, Any] | None:
    """The ChEMBL molecule with this standard InChIKey, or ``None`` if ChEMBL has no match."""
    js = sources.get_json(
        f"{API}/molecule.json",
        {"molecule_structures__standard_inchi_key": inchikey, "limit": 1},
        offline=offline,
    )
    mols = js.get("molecules", [])
    if not mols:
        return None
    m = mols[0]
    return {
        "chembl_id": m["molecule_chembl_id"],
        "name": m.get("pref_name"),
        "max_phase": m.get("max_phase"),
    }


def molecules_by_inchikeys(
    keys: list[str], *, offline: bool = False, timeout: float = 60.0, retries: int = 2
) -> dict[str, dict[str, Any] | None]:
    """Batch lookup: ``{inchikey: molecule or None}`` for up to ~25 keys in one request."""
    js = sources.get_json(
        f"{API}/molecule.json",
        {"molecule_structures__standard_inchi_key__in": ",".join(sorted(keys)), "limit": 100},
        offline=offline,
        timeout=timeout,
        retries=retries,
    )
    found: dict[str, dict[str, Any] | None] = dict.fromkeys(keys)
    for m in js.get("molecules", []):
        k = (m.get("molecule_structures") or {}).get("standard_inchi_key")
        if k in found and found[k] is None:
            found[k] = {
                "chembl_id": m["molecule_chembl_id"],
                "name": m.get("pref_name"),
                "max_phase": m.get("max_phase"),
            }
    return found


def molecule_by_connectivity(first_block: str, *, offline: bool = False) -> list[str]:
    """ChEMBL ids sharing an InChIKey connectivity block (same skeleton, any stereo or isotopes)."""
    js = sources.get_json(
        f"{API}/molecule.json",
        {"molecule_structures__standard_inchi_key__startswith": first_block, "limit": 5},
        offline=offline,
    )
    return [m["molecule_chembl_id"] for m in js.get("molecules", [])]
