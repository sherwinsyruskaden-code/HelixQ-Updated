"""Work out which known protein a pasted sequence is, and where its measured data live.

1. Compare with the demonstration targets (MMseqs2, >= 95 % identity over >= 90 % of the sequence).
2. Otherwise ask the RCSB sequence search for a close protein with a solved structure, read its
   UniProt accession, and look that accession up in ChEMBL.
A sequence that cannot be tied to a known protein is reported as such; nothing is guessed.
"""

from __future__ import annotations

import copy
import hashlib
import json
import tempfile
from dataclasses import dataclass
from pathlib import Path

from affinitylens.discovery import chembl, sources, targets

RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_ENTITY = "https://data.rcsb.org/rest/v1/core/polymer_entity"
MIN_LENGTH = 25  # the RCSB sequence search needs at least this many residues
IDENT, COVER = 0.95, 0.90


@dataclass
class Resolved:
    target: targets.Target | None
    how: str  # plain-language account of how the protein was identified
    problem: str = ""  # set when it could not be identified


def _match_demo(seq: str) -> targets.Target | None:
    demos = targets.load_demos()
    if not demos:
        return None
    with tempfile.TemporaryDirectory() as tmp:
        ref = Path(tmp) / "demos.fasta"
        ref.write_text("".join(f">{d.key}\n{d.sequence}\n" for d in demos))
        name, ident, cov = targets.best_hit(seq, ref)
    if name and ident >= IDENT and cov >= COVER:
        return next(d for d in demos if d.key == name)
    return None


def _rcsb_uniprot(seq: str) -> tuple[str, str] | None:
    """(UniProt accession, PDB entity) of the closest protein with a solved structure."""
    query = {
        "query": {
            "type": "terminal",
            "service": "sequence",
            "parameters": {
                "evalue_cutoff": 1e-10,
                "identity_cutoff": 0.9,
                "sequence_type": "protein",
                "value": seq,
            },
        },
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 5}},
    }
    try:
        js = sources.get_json(RCSB_SEARCH, {"json": json.dumps(query)}, allow_404=True)
    except sources.SourceError:
        return None
    for hit in (js or {}).get("result_set", []):
        pdb, _, ent = hit["identifier"].partition("_")
        try:
            info = sources.get_json(f"{RCSB_ENTITY}/{pdb}/{ent}")
        except sources.SourceError:
            continue
        ids = (info.get("rcsb_polymer_entity_container_identifiers") or {}).get(
            "reference_sequence_identifiers"
        ) or []
        for r in ids:
            if r.get("database_name") == "UniProt":
                return r["database_accession"], hit["identifier"]
    return None


def identify(raw: str) -> Resolved:
    try:
        seq = targets.clean_sequence(raw)
    except targets.SequenceError as exc:
        return Resolved(None, "", str(exc))
    demo = _match_demo(seq)
    if demo is not None:
        t = copy.copy(demo)
        return Resolved(t, f"Matches {t.name} ({t.accession}) in the verified target list.")
    if len(seq) < MIN_LENGTH:
        return Resolved(None, "", f"The sequence is too short to identify (under {MIN_LENGTH}).")
    hit = _rcsb_uniprot(seq)
    if hit is None:
        return Resolved(
            None,
            "",
            "This sequence could not be matched to a known protein with a solved structure, so "
            "there is no measured data to learn from. Nothing was guessed.",
        )
    acc, ent = hit
    try:
        t = targets.target_from_uniprot(acc, key=acc.lower())
        found = chembl.targets_for_accession(acc)
    except (targets.SequenceError, sources.SourceError) as exc:
        return Resolved(None, "", f"Found {acc}, but could not read its records: {exc}")
    if not found:
        return Resolved(
            t, f"Identified as {t.name} ({acc}) via structure {ent}.",
            "ChEMBL has no measured compounds for this protein, so it cannot be screened.",
        )  # fmt: skip
    t.chembl_target = found[0]["target_chembl_id"]
    t.notes.append("pdb:" + ent.partition("_")[0])
    t.sequence_sha256 = hashlib.sha256(t.sequence.encode()).hexdigest()
    return Resolved(t, f"Identified as {t.name} ({acc}) from the closest solved structure, {ent}.")
