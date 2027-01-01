"""Decide how a sequence relates to a known protein, and how much that relation may be trusted.

High sequence identity does not mean identical binding: one residue in a pocket can abolish or
create a drug's activity. So identity alone never decides anything. The category depends on
identity, coverage, alignment strength, organism, and (where UniProt annotates them) whether the
changes touch active, binding or metal-binding sites.

Categories
  exact               identical sequence
  very_close_variant  few changes over almost the whole reference
  homologous          clearly related, but too different to reuse any measurement
  moderate            weak similarity; information only
  none                nothing sufficiently similar

Only ``exact`` may use a validated model. A very close variant may use the reference protein's
measurements *as exploratory, homology-assisted* evidence, never as validated, and not at all
if a change falls on an annotated functional site.
"""

from __future__ import annotations

import difflib
from typing import Any

EXACT, VERY_CLOSE, HOMOLOGOUS, MODERATE, NONE = (
    "exact", "very_close_variant", "homologous", "moderate", "none",
)  # fmt: skip
LABEL = {
    EXACT: "Exact sequence match",
    VERY_CLOSE: "Very close sequence variant",
    HOMOLOGOUS: "Related homologous protein",
    MODERATE: "Moderate similarity",
    NONE: "No sufficiently similar reference",
}
CLOSE_IDENTITY, CLOSE_COVERAGE, CLOSE_EVALUE = 0.95, 0.90, 1e-30
HOMOLOG_IDENTITY, HOMOLOG_COVERAGE = 0.60, 0.50
MODERATE_IDENTITY = 0.30
MAX_ALIGNABLE = 6000
SITE_TYPES = ("Active site", "Binding site", "Site", "Metal binding")


def changes(query: str, reference: str) -> dict[str, Any]:
    """Substitutions, insertions and deletions of ``query`` relative to ``reference``.

    Positions are 1-based in the reference. This is a plain sequence comparison, reliable for
    near-identical sequences; it is not used below ``CLOSE_IDENTITY``.
    """
    if len(query) > MAX_ALIGNABLE or len(reference) > MAX_ALIGNABLE:
        return {"available": False, "reason": "sequence too long to compare residue by residue"}
    sm = difflib.SequenceMatcher(None, reference, query, autojunk=False)
    subs, ins, dels = [], [], []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "replace" and i2 - i1 == j2 - j1:
            subs += [(i1 + k + 1, reference[i1 + k], query[j1 + k]) for k in range(i2 - i1)]
        elif tag == "replace":
            dels.append((i1 + 1, i2, reference[i1:i2]))
            ins.append((i1, query[j1:j2]))
        elif tag == "delete":
            dels.append((i1 + 1, i2, reference[i1:i2]))
        elif tag == "insert":
            ins.append((i1, query[j1:j2]))
    return {
        "available": True,
        "substitutions": [{"position": p, "reference": a, "query": b, "label": f"{a}{p}{b}"} for p, a, b in subs],
        "insertions": [{"after": p, "residues": s} for p, s in ins],
        "deletions": [{"start": a, "end": b, "residues": s} for a, b, s in dels],
        "n_changes": len(subs) + len(ins) + len(dels),
    }  # fmt: skip


def changed_positions(ch: dict[str, Any]) -> set[int]:
    pos = {s["position"] for s in ch.get("substitutions", [])}
    for d in ch.get("deletions", []):
        pos |= set(range(d["start"], d["end"] + 1))
    for i in ch.get("insertions", []):
        pos |= {i["after"], i["after"] + 1}
    return pos


def site_check(ch: dict[str, Any], features: list[dict[str, Any]] | None) -> dict[str, Any]:
    """Which changed positions fall on annotated functional sites (None = no annotation)."""
    sites = [f for f in (features or []) if f.get("type") in SITE_TYPES]
    if not ch.get("available"):
        return {"assessed": False, "reason": "changes could not be listed", "hits": []}
    if not sites:
        return {"assessed": False, "reason": "UniProt lists no active, binding or metal sites for the reference", "hits": []}  # fmt: skip
    pos = changed_positions(ch)
    hits = [
        {"type": f["type"], "start": f["start"], "end": f["end"], "description": f.get("description", ""),
         "changed": sorted(p for p in pos if f["start"] <= p <= f["end"])}
        for f in sites
        if any(f["start"] <= p <= f["end"] for p in pos)
    ]  # fmt: skip
    return {"assessed": True, "n_sites": len(sites), "hits": hits}


def classify(
    *,
    identity: float,
    coverage: float,
    evalue: float | None,
    identical: bool = False,
    ambiguous_organism: bool = False,
    organism_differs: bool = False,
    change_list: dict[str, Any] | None = None,
    features: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Category, whether predictions may use the reference's data, and the reasons."""
    if identical:
        return {"category": EXACT, "label": LABEL[EXACT], "usable": True, "basis": "exact_target",
                "reasons": [], "cautions": []}  # fmt: skip
    reasons: list[str] = []
    strong = evalue is None or evalue <= CLOSE_EVALUE
    close = identity >= CLOSE_IDENTITY and coverage >= CLOSE_COVERAGE and strong
    if close and organism_differs:
        reasons.append("the closest protein is from a different organism than the one you named")
        close = False
    if close and ambiguous_organism:
        reasons.append(
            "equally close proteins exist in several species, so the source cannot be told apart"
        )
        close = False
    if not strong and identity >= CLOSE_IDENTITY:
        reasons.append("the alignment is not strong enough (E-value above 1e-30)")
    if close:
        site = site_check(change_list or {"available": False}, features)
        out = {"category": VERY_CLOSE, "label": LABEL[VERY_CLOSE], "site_check": site,
               "basis": "homology_assisted", "reasons": [], "cautions": []}  # fmt: skip
        if site["hits"]:
            out["usable"] = False
            out["reasons"] = ["a change lies on an annotated functional site: "
                              + "; ".join(f"{h['type'].lower()} {h['start']}-{h['end']} (changed: {h['changed']})" for h in site["hits"])
                              + ". The effect on binding cannot be judged, so no prediction is made."]  # fmt: skip
            return out
        out["usable"] = True
        out["cautions"] = [
            "Measurements for the reference protein are borrowed. Binding behaviour may differ in your variant.",
            "These predictions are exploratory and are never counted as validated for your sequence.",
            (
                "No changes fall on annotated active, binding or metal sites, but unannotated residues can still matter."
                if site["assessed"]
                else f"The effect of the changes on binding could not be assessed: {site['reason']}."
            ),
        ]
        return out
    if (
        identity >= HOMOLOG_IDENTITY and coverage >= HOMOLOG_COVERAGE
    ) or identity >= CLOSE_IDENTITY:
        return {"category": HOMOLOGOUS, "label": LABEL[HOMOLOGOUS], "usable": False, "basis": None,
                "reasons": [*reasons, "related proteins can bind different compounds, so the reference's measurements are not used"],
                "cautions": []}  # fmt: skip
    if identity >= MODERATE_IDENTITY:
        return {"category": MODERATE, "label": LABEL[MODERATE], "usable": False, "basis": None,
                "reasons": ["similarity is too weak to say anything about binding"], "cautions": []}  # fmt: skip
    return {"category": NONE, "label": LABEL[NONE], "usable": False, "basis": None,
            "reasons": ["nothing similar enough was found"], "cautions": []}  # fmt: skip


def ambiguous(hits: list[dict[str, Any]]) -> bool:
    """True when a second species is nearly as close as the best hit (identity within 1 point)."""
    if len(hits) < 2:
        return False
    top = hits[0]
    return any(
        h["organism"] != top["organism"]
        and h["identity"] >= CLOSE_IDENTITY
        and top["identity"] - h["identity"] <= 0.01
        for h in hits[1:]
    )
