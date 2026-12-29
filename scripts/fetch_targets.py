"""Fetch and verify the demonstration targets from UniProt and ChEMBL; write verified_targets.json.

Checks performed for every target: the UniProt organism matches the expected organism, the named
chain exists, the sequence has only standard residues, and (where ChEMBL gives a target) the
ChEMBL protein's UniProt sequence is at least 90 % identical to ours. Failures abort, nothing is
guessed. Run: python scripts/fetch_targets.py
"""

from __future__ import annotations

import json
import sys
import tempfile
from datetime import UTC, datetime
from pathlib import Path

from affinitylens.discovery import chembl, sources, targets


def identity(a: str, b: str) -> float:
    with tempfile.TemporaryDirectory() as tmp:
        ref = Path(tmp) / "r.fasta"
        ref.write_text(f">ref\n{b}\n")
        return targets.best_hit(a, ref)[1]


def main() -> int:
    out = []
    for spec in targets.DEMO_SPECS:
        t = targets.target_from_uniprot(
            spec["accession"], chain=spec["chain"], key=spec["key"], disease=spec["disease"]
        )
        assert spec["organism"].lower() in t.organism.lower(), (spec["key"], t.organism)
        t.name = spec["target"]
        t.rationale = spec["why"]
        t.assay_include, t.assay_exclude = spec.get("assay_include"), spec.get("assay_exclude")
        cands = chembl.targets_for_accession(spec["accession"])
        chosen = spec["chembl_target"]
        if chosen is None and cands:
            chosen = cands[0]["target_chembl_id"]
        if chosen is None:
            t.notes.append("No ChEMBL single-protein target for this UniProt accession.")
        else:
            info = sources.get_json(f"{chembl.API}/target/{chosen}.json")
            comp = info["target_components"][0]["accession"]
            ref_seq = targets.fetch_uniprot(comp)["sequence"]["value"]
            idn = identity(t.sequence, ref_seq) if comp != spec["accession"] else 1.0
            t.notes.append(
                f"ChEMBL {chosen} ({info['pref_name']}, {info['organism']}), UniProt {comp}, "
                f"sequence identity to this target {idn:.0%}."
            )
            if idn < 0.9:
                raise SystemExit(f"{spec['key']}: ChEMBL target only {idn:.0%} identical")
            t.chembl_target = chosen
        print(t.key, t.accession, t.length, t.organism, t.chembl_target, t.notes)
        out.append(targets.to_json(t))
    doc = {
        "generated": datetime.now(UTC).isoformat(timespec="seconds"),
        "licence": "UniProt data are CC BY 4.0; ChEMBL is CC BY-SA 3.0.",
        "targets": out,
    }
    targets.VERIFIED.write_text(json.dumps(doc, indent=1) + "\n", encoding="utf8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
