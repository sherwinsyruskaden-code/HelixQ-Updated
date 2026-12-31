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
TYPES = ("IC50", "Ki", "Kd")  # binding endpoints; functional EC50 is deliberately not used
MIN_ASSAY_CONFIDENCE = 8  # ChEMBL confidence 8-9: a single protein target is assigned directly
ORGANISM_FIELD = "target_organism"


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


def count_assays(target: str, *, min_confidence: int | None = None) -> int:
    """Binding (type B) assays recorded for the target, optionally only the confident ones."""
    params: dict[str, Any] = {"target_chembl_id": target, "assay_type": "B", "limit": 1}
    if min_confidence is not None:
        params["confidence_score__gte"] = min_confidence
    return int(sources.get_json(f"{API}/assay.json", params)["page_meta"]["total_count"])


def confident_assays(target: str, min_confidence: int = MIN_ASSAY_CONFIDENCE) -> set[str]:
    """Ids of binding assays whose ChEMBL confidence score is at least ``min_confidence``."""
    ids: set[str] = set()
    offset = 0
    while True:
        js = sources.get_json(
            f"{API}/assay.json",
            {
                "target_chembl_id": target,
                "assay_type": "B",
                "limit": 1000,
                "offset": offset,
                "confidence_score__gte": min_confidence,
            },
            retries=6,
            timeout=180,
        )
        ids |= {a["assay_chembl_id"] for a in js.get("assays", [])}
        if not js["page_meta"].get("next"):
            return ids
        offset += 1000


def chembl_release() -> str:
    try:
        return str(sources.get_json(f"{API}/status.json", cache=False).get("chembl_db_version", ""))
    except sources.SourceError:
        return ""


def target_candidates(accession: str, organism: str = "") -> list[dict[str, Any]]:
    """Every ChEMBL target that lists this UniProt accession, ranked with the reasons shown.

    ChEMBL separates single proteins from complexes, families and chimeras; only a single protein
    of the right organism, with confidently assigned binding assays, can describe one sequence.
    """
    js = sources.get_json(
        f"{API}/target.json", {"target_components__accession": accession, "limit": 20}
    )
    out = []
    for t in js.get("targets", []):
        comps = [c.get("accession") for c in t.get("target_components", [])]
        single = t.get("target_type") == "SINGLE PROTEIN" and comps == [accession]
        same_org = not organism or (t.get("organism") or "").lower() == organism.lower()
        cid = t["target_chembl_id"]
        reasons, score = [], 0.0
        if single:
            score += 100
            reasons.append("single protein, this accession only")
        else:
            reasons.append(f"{t.get('target_type', '?').lower()}: not one protein")
        if same_org:
            score += 20
        else:
            reasons.append(f"organism differs ({t.get('organism')})")
        n_all = n_conf = 0
        counts: dict[str, int] = {}
        if single and same_org:
            n_all, n_conf = (
                count_assays(cid),
                count_assays(cid, min_confidence=MIN_ASSAY_CONFIDENCE),
            )
            counts = {k: count_activities(cid, k) for k in TYPES}
            score += min(50.0, 10.0 * len(str(sum(counts.values()))))
            reasons.append(
                f"{n_conf} of {n_all} binding assays have confidence >= {MIN_ASSAY_CONFIDENCE}; "
                f"{sum(counts.values())} exact binding records"
            )
        out.append(
            {
                "chembl_id": cid, "name": t.get("pref_name"), "organism": t.get("organism"),
                "type": t.get("target_type"), "components": comps, "single_protein": single,
                "same_organism": same_org, "assays": n_all, "confident_assays": n_conf,
                "activity_counts": counts, "score": round(score, 1), "reasons": reasons,
            }
        )  # fmt: skip
    return sorted(out, key=lambda c: -c["score"])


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
