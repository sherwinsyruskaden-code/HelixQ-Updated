"""Work out which known protein a pasted sequence is, and which ChEMBL records describe it.

The steps, in order, each reported to the user:

1. *Validate* the text (:mod:`seqinput`): standard amino acids only, nothing repaired silently.
2. *Compare with the demonstration targets* (MMseqs2).
3. *Exact match*: UniParc checksum, then the UniProtKB entry (accession, name, organism, reviewed).
4. *Similarity*: if nothing is identical, NCBI BLAST against Swiss-Prot reports the closest proteins
   and :mod:`variants` classifies the relation. A very close **variant** may use the reference
   protein's measurements only as exploratory, homology-assisted evidence under its own key (it never
   inherits the reference's validated model), and not at all if a change lies on an annotated
   functional site. Anything less similar is reported as information only.
5. *ChEMBL target*: every record listing the accession is ranked with its reasons. If exactly one
   single-protein record of the right organism has binding data it is used; if several remain, the
   user must choose; the first search result is never picked silently.

A sequence that cannot be tied to a known protein is reported as such; nothing is guessed.
"""

from __future__ import annotations

import copy
import hashlib
import tempfile
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from affinitylens.discovery import (
    blastjobs,
    chembl,
    seqinput,
    sources,
    targets,
    uniprot,
    variants,
)

IDENT, COVER = 0.95, 0.90  # a close variant of a known protein
Say = Callable[[str], None]


@dataclass
class Resolved:
    target: targets.Target | None
    how: str  # plain-language account of how the protein was identified
    problem: str = ""  # set when it could not be identified or used
    match: dict[str, Any] = field(default_factory=dict)
    candidates: list[dict[str, Any]] = field(default_factory=list)  # ChEMBL targets, ranked
    needs_selection: bool = False
    needs_similarity: bool = False  # nothing identical; a BLAST search is the next step
    sequence: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)


def _match_demo(seq: str) -> tuple[targets.Target, float, float] | None:
    demos = targets.load_demos()
    if not demos:
        return None
    exact = next((d for d in demos if d.sequence == seq), None)
    if exact is not None:
        return exact, 1.0, 1.0
    try:
        with tempfile.TemporaryDirectory() as tmp:
            ref = Path(tmp) / "demos.fasta"
            ref.write_text("".join(f">{d.key}\n{d.sequence}\n" for d in demos))
            name, ident, cov = targets.best_hit(seq, ref)
    except (RuntimeError, OSError):  # MMseqs2 unavailable: the exact UniProt step still works
        return None
    if name and ident >= IDENT and cov >= COVER:
        return next(d for d in demos if d.key == name), ident, cov
    return None


def _choose_chembl(
    t: targets.Target, entry: dict[str, Any], select: str | None
) -> tuple[list[dict[str, Any]], bool, str]:
    """Rank ChEMBL targets for the accession. Returns (candidates, needs_selection, problem)."""
    cands = chembl.target_candidates(entry["accession"], entry["organism"])
    usable = [c for c in cands if c["single_protein"] and c["same_organism"]]
    withdata = [c for c in usable if sum(c["activity_counts"].values()) > 0]
    if select:
        pick = next((c for c in cands if c["chembl_id"] == select.strip().upper()), None)
        if pick is None or not pick["single_protein"]:
            return cands, False, f"{select} is not a single-protein ChEMBL target for this protein."
        t.chembl_target = pick["chembl_id"]
        return cands, False, ""
    if not usable:
        why = (
            "ChEMBL lists this protein only as part of a complex or family, which cannot "
            "describe one sequence."
            if cands
            else "ChEMBL has no target record for this protein."
        )
        return cands, False, why + " It cannot be screened."
    if not withdata:
        return cands, False, "ChEMBL has no exact binding measurements for this protein."
    if len(withdata) == 1:
        t.chembl_target = withdata[0]["chembl_id"]
        return cands, False, ""
    return cands, True, ""


def identify(
    raw: str,
    *,
    similarity: bool = True,
    chembl_target: str | None = None,
    organism: str | None = None,
    say: Say | None = None,
) -> Resolved:
    note = say or (lambda m: None)
    try:
        parsed = seqinput.parse(raw)
    except seqinput.SequenceError as exc:
        return Resolved(None, "", str(exc))
    seq = parsed.sequence
    base = {"sequence": parsed.public(), "warnings": list(parsed.notes)}
    note("Comparing with the verified demonstration targets")
    demo = _match_demo(seq)
    if demo is not None:
        d, ident, cov = demo
        if ident == 1.0 and cov == 1.0:
            t = copy.copy(d)
            t.identification = {"status": "demo", "identity": 1.0, "coverage": 1.0,
                                "basis": "exact_target", "category": variants.EXACT}  # fmt: skip
            how = f"Matches {t.name} ({t.accession}) in the verified target list."
            match = {"status": "demo", "accession": t.accession, "name": t.name,
                     "organism": t.organism, "identity": 1.0, "coverage": 1.0, "reviewed": True,
                     "category": variants.EXACT}  # fmt: skip
            return Resolved(t, how, match=match, **base)
        try:
            ref = uniprot.entry(d.accession)
        except (sources.SourceError, KeyError):
            ref = {"accession": d.accession, "name": d.name, "organism": d.organism,
                   "sequence": d.sequence, "features": [], "reviewed": True, "function": "",
                   "n_structures": 0, "pdb": []}  # fmt: skip
        top = {"accession": d.accession, "title": d.name, "organism": d.organism, "identity": ident,
               "coverage": cov, "evalue": None, "alignment_length": None}  # fmt: skip
        return _variant(raw, seq, top, [top], chembl_target, base, note, organism, ref)

    note("Looking for an identical sequence in UniProt")
    try:
        accs = uniprot.exact_accessions(seq)
    except sources.SourceError as exc:
        return Resolved(
            None, "", f"UniProt could not be reached ({exc}). Try again in a moment.", **base
        )
    match: dict[str, Any]
    if accs:
        entries = []
        for a in accs[:5]:
            try:
                entries.append(uniprot.entry(a))
            except (sources.SourceError, KeyError):
                continue
        entries.sort(key=lambda e: (not e["reviewed"], e["accession"]))
        if entries:
            e = entries[0]
            match = {
                "status": "exact", "accession": e["accession"], "name": e["name"],
                "organism": e["organism"], "reviewed": e["reviewed"], "identity": 1.0,
                "coverage": 1.0, "function": e["function"], "n_structures": e["n_structures"],
                "also_identical": [x["accession"] for x in entries[1:]],
            }  # fmt: skip
            how = (
                f"Identical to UniProt {e['accession']}: {e['name']} ({e['organism']}), "
                f"{'reviewed' if e['reviewed'] else 'unreviewed'}."
            )
            return _finish(raw, seq, e, match, how, chembl_target, base, note)
    if not similarity:
        return Resolved(
            None, "No identical sequence was found in UniProt.", match={"status": "none"},
            needs_similarity=True, **base,
        )  # fmt: skip

    note("No identical sequence. Searching for similar proteins (NCBI BLAST, a few minutes)")
    try:
        hits = blastjobs.search(seq, say=note)
    except blastjobs.BlastError as exc:
        return Resolved(
            None, "",
            f"The similarity search did not finish ({exc.state.replace('_', ' ')}): {exc}. "
            "This does not mean no similar protein exists.",
            match={"status": "search_failed", "blast": _blast_info(exc)},
            **base,
        )  # fmt: skip
    except sources.SourceError as exc:
        return Resolved(None, "", f"No identical protein, and the similarity search failed: {exc}",
                        match={"status": "search_failed"}, **base)  # fmt: skip
    if not hits:
        return Resolved(
            None, "",
            "BLAST found no significant similarity in Swiss-Prot. Nothing was guessed, and without a "
            "known protein there are no measurements to learn from.",
            match={"status": "none", "category": variants.NONE, "category_label": variants.LABEL[variants.NONE], "hits": []},
            **base,
        )  # fmt: skip
    return _variant(raw, seq, hits[0], hits, chembl_target, base, note, organism, None)


def _blast_info(exc: blastjobs.BlastError) -> dict[str, Any]:
    doc = blastjobs.get(exc.job)
    return blastjobs.public(doc) if doc else {"id": exc.job, "state": exc.state, "retryable": True}


def _variant(
    raw: str, seq: str, top: dict[str, Any], hits: list[dict[str, Any]], select: str | None,
    base: dict[str, Any], note: Say, organism: str | None, ref: dict[str, Any] | None,
) -> Resolved:  # fmt: skip
    """Classify the relation to the closest known protein and decide what may be used."""
    differs = bool(organism) and organism.strip().lower() not in top["organism"].lower()  # type: ignore[union-attr]
    kw = {"identity": top["identity"], "coverage": top["coverage"], "evalue": top["evalue"],
          "ambiguous_organism": variants.ambiguous(hits), "organism_differs": differs}  # fmt: skip
    pre = variants.classify(**kw)
    match: dict[str, Any] = {
        "status": "similar", "hits": hits, "category": pre["category"], "category_label": pre["label"],
        **{k: top.get(k) for k in ("accession", "organism", "identity", "coverage", "evalue", "alignment_length")},
        "name": top.get("title", ""),
    }  # fmt: skip
    seen = (
        f"Closest known protein: {top.get('title', '')} ({top['accession']}, {top['organism']}), "
        f"{top['identity']:.0%} identical over {top['coverage']:.0%} of your sequence"
        + (f" (E-value {top['evalue']:.1g})." if top.get("evalue") is not None else ".")
    )
    if pre["category"] != variants.VERY_CLOSE:
        return Resolved(
            None, f"{pre['label']}. {seen}",
            "Similar proteins can behave very differently, so its measurements are not borrowed. "
            + " ".join(pre["reasons"]),
            match=match, **base,
        )  # fmt: skip
    note("Comparing your sequence with the reference, residue by residue")
    try:
        e = ref or uniprot.entry(top["accession"])
    except (sources.SourceError, KeyError) as exc:
        return Resolved(None, "", f"Found {top['accession']} but could not read it: {exc}", match=match, **base)  # fmt: skip
    ch = variants.changes(seq, e["sequence"])
    cls = variants.classify(**kw, change_list=ch, features=e.get("features"))
    match |= {"reviewed": e["reviewed"], "function": e["function"], "n_structures": e["n_structures"],
              "category": cls["category"], "category_label": cls["label"],
              "variant": {"reference": e["accession"], "changes": ch, "site_check": cls.get("site_check"),
                          "basis": cls["basis"], "cautions": cls["cautions"]}}  # fmt: skip
    how = f"{cls['label']} of UniProt {e['accession']}: {e['name']} ({e['organism']}). {seen}"
    if not cls["usable"]:
        return Resolved(
            None, how, "No prediction is made. " + " ".join(cls["reasons"]), match=match, **base
        )
    base["warnings"] = [*base["warnings"], *cls["cautions"]]
    return _finish(raw, seq, e, match, how, select, base, note, variant=cls)


def _finish(
    raw: str, seq: str, e: dict[str, Any], match: dict[str, Any], how: str,
    select: str | None, base: dict[str, Any], note: Say, variant: dict[str, Any] | None = None,
) -> Resolved:  # fmt: skip
    note("Finding the ChEMBL target record")
    sha = hashlib.sha256(seq.encode()).hexdigest()
    key = e["accession"].lower() + (f"_v{sha[:8]}" if variant else "")
    try:
        t = targets.target_from_uniprot(e["accession"], key=key)
        cands, needs_sel, problem = _choose_chembl(t, e, select)
    except (targets.SequenceError, sources.SourceError) as exc:
        return Resolved(None, how, f"Found {e['accession']}, but could not read its records: {exc}", match=match, **base)  # fmt: skip
    t.identification = {
        k: match.get(k)
        for k in ("status", "accession", "identity", "coverage", "evalue", "reviewed")
    } | {"input_sha256": sha}
    if variant:  # a variant never shares the reference's model or its validated status
        t.sequence = seq
        t.name = f"{t.name} (variant of {e['accession']}, homology-assisted)"
        t.identification |= {
            "basis": "homology_assisted", "category": variant["category"],
            "reference_accession": e["accession"], "changes": match["variant"]["changes"],
            "site_check": variant.get("site_check"),
        }  # fmt: skip
    else:
        t.identification |= {"basis": "exact_target", "category": variants.EXACT}
    if e["pdb"]:
        t.notes.append("pdb:" + e["pdb"][0])
    if needs_sel:
        return Resolved(None, how, "", match=match, candidates=cands, needs_selection=True, **base)
    return Resolved(t, how, problem, match=match, candidates=cands, **base)
