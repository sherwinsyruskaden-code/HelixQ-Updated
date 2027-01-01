"""How a sequence relates to a known protein, and that a variant never inherits validated status."""

from __future__ import annotations

import pytest

from affinitylens.discovery import support, targets, variants

REF = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ"


def sub(seq, pos, aa):
    return seq[: pos - 1] + aa + seq[pos:]


def test_substitution_insertion_deletion_are_listed_in_reference_positions() -> None:
    q = sub(REF, 10, "W")
    ch = variants.changes(q, REF)
    assert [s["label"] for s in ch["substitutions"]] == [f"{REF[9]}10W"] and ch["n_changes"] == 1
    ins = variants.changes(REF[:20] + "GGG" + REF[20:], REF)
    assert ins["insertions"] == [{"after": 20, "residues": "GGG"}] and not ins["substitutions"]
    dele = variants.changes(REF[:30] + REF[33:], REF)
    assert dele["deletions"] == [{"start": 31, "end": 33, "residues": REF[30:33]}]
    assert variants.changes(REF, REF)["n_changes"] == 0


def test_site_check_finds_changes_on_annotated_sites_only() -> None:
    ch = variants.changes(sub(REF, 10, "W"), REF)
    on = [{"type": "Active site", "start": 9, "end": 11, "description": "catalytic"}]
    off = [{"type": "Binding site", "start": 40, "end": 41}]
    assert variants.site_check(ch, on)["hits"][0]["changed"] == [10]
    assert variants.site_check(ch, off) == {"assessed": True, "n_sites": 1, "hits": []}
    none = variants.site_check(ch, [{"type": "Domain", "start": 1, "end": 60}])
    assert none["assessed"] is False and "no active" in none["reason"].lower()


def kw(**o):
    return {"identity": 0.98, "coverage": 0.99, "evalue": 1e-80} | o


def test_categories_depend_on_more_than_one_threshold() -> None:
    ch = variants.changes(sub(REF, 10, "W"), REF)
    assert (
        variants.classify(identical=True, identity=1, coverage=1, evalue=0)["category"]
        == variants.EXACT
    )
    close = variants.classify(**kw(), change_list=ch, features=[])
    assert (
        close["category"] == variants.VERY_CLOSE
        and close["usable"]
        and close["basis"] == "homology_assisted"
    )
    assert any("borrowed" in c for c in close["cautions"])
    # high identity but short coverage, a weak alignment, or other organisms: not a very close variant
    assert variants.classify(**kw(coverage=0.5))["category"] == variants.HOMOLOGOUS
    weak = variants.classify(**kw(evalue=1e-5))
    assert weak["category"] == variants.HOMOLOGOUS and not weak["usable"]
    assert variants.classify(**kw(), organism_differs=True)["category"] == variants.HOMOLOGOUS
    assert variants.classify(**kw(), ambiguous_organism=True)["category"] == variants.HOMOLOGOUS
    assert variants.classify(**kw(identity=0.72, coverage=0.9))["category"] == variants.HOMOLOGOUS
    assert variants.classify(**kw(identity=0.45, coverage=0.9))["category"] == variants.MODERATE
    assert variants.classify(**kw(identity=0.2, coverage=0.4))["category"] == variants.NONE
    for lo in (0.72, 0.45, 0.2):
        assert not variants.classify(**kw(identity=lo))["usable"]


def test_binding_site_change_refuses_and_missing_annotation_adds_caution() -> None:
    ch = variants.changes(sub(REF, 10, "W"), REF)
    on = [{"type": "Metal binding", "start": 10, "end": 10, "description": "zinc"}]
    r = variants.classify(**kw(), change_list=ch, features=on)
    assert (
        r["category"] == variants.VERY_CLOSE
        and not r["usable"]
        and "functional site" in r["reasons"][0]
    )
    r = variants.classify(**kw(), change_list=ch, features=None)
    assert r["usable"] and any("could not be assessed" in c for c in r["cautions"])
    r = variants.classify(**kw(), change_list={"available": False}, features=on)
    assert r["usable"] and any("could not be assessed" in c for c in r["cautions"])


def test_ambiguous_species_detection() -> None:
    h = lambda org, i: {"organism": org, "identity": i}  # noqa: E731
    assert variants.ambiguous([h("Homo sapiens", 0.98), h("Mus musculus", 0.975)])
    assert not variants.ambiguous([h("Homo sapiens", 0.98), h("Mus musculus", 0.90)])
    assert not variants.ambiguous([h("Homo sapiens", 0.98), h("Homo sapiens", 0.98)])
    assert not variants.ambiguous([h("Homo sapiens", 0.98)])


@pytest.fixture
def validated(monkeypatch):
    def fake(target, problem=None):
        return {"tier": "validated", "state": "validated", "label": "Validated model", "summary": "ok",
                "checks": [{"check": "Identity", "ok": True, "detail": "", "warn": False}],
                "predictions_ok": True, "can_run": True, "trained": True}  # fmt: skip

    monkeypatch.setattr(support, "_assess", fake)


def tgt(**ident):
    return targets.Target(key="k", disease="", name="n", organism="Homo sapiens", accession="P1",
                          sequence=REF, identification=ident)  # fmt: skip


def test_a_variant_never_inherits_the_references_validated_status(validated) -> None:
    exact = support.assess(tgt(basis="exact_target"))
    assert exact["tier"] == "validated" and exact["basis_label"] == "Exact-target validated"
    var = support.assess(tgt(basis="homology_assisted", reference_accession="P1", identity=0.98))
    assert var["tier"] == "unvalidated" and not var["predictions_ok"]
    assert var["basis_label"] == "Homology-assisted exploratory" and var["state"] == "exploratory"
    assert "never counted as validated" in var["summary"]
    assert any(c["check"] == "Evidence basis" and c["warn"] for c in var["checks"])
    assert var["variant"]["reference_accession"] == "P1"


def test_unsupported_targets_are_labelled_unsupported(monkeypatch) -> None:
    r = support.assess(None, "not found")
    assert (
        r["basis"] == "unsupported"
        and r["basis_label"] == "Unsupported"
        and r["tier"] == "unresolved"
    )
