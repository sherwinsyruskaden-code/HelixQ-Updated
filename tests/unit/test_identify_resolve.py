"""Identification and target resolution, with UniProt, BLAST and ChEMBL replaced by recorded stand-ins."""

from __future__ import annotations

import pytest

from affinitylens.discovery import blastjobs, chembl, resolve, sources, targets, uniprot, variants

SEQ = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ"


def entry(acc="P56817", reviewed=True, organism="Homo sapiens"):
    return {"accession": acc, "name": "Beta-secretase 1", "organism": organism, "taxon_id": 9606,
            "reviewed": reviewed, "genes": ["BACE1"], "function": "Cleaves APP.",
            "length": len(SEQ), "sequence": SEQ, "n_structures": 3, "pdb": ["1FKN"]}  # fmt: skip


def cand(cid, single=True, organism="Homo sapiens", counts=None, conf=5):
    n = counts or {"IC50": 500, "Ki": 20, "Kd": 0}
    return {"chembl_id": cid, "name": "BACE", "organism": organism, "type": "SINGLE PROTEIN" if single else "PROTEIN COMPLEX",
            "components": ["P56817"], "single_protein": single, "same_organism": organism == "Homo sapiens",
            "assays": 10, "confident_assays": conf, "activity_counts": n if single else {},
            "score": 100.0, "reasons": ["single protein"]}  # fmt: skip


@pytest.fixture
def net(monkeypatch):
    t = targets.Target(key="p56817", disease="", name="Beta-secretase 1", organism="Homo sapiens",
                       accession="P56817", sequence=SEQ)  # fmt: skip
    monkeypatch.setattr(resolve, "_match_demo", lambda s: None)
    monkeypatch.setattr(uniprot, "exact_accessions", lambda s: ["P56817"])
    monkeypatch.setattr(uniprot, "entry", lambda a: entry(a))

    def from_uniprot(a, **k):
        t.key = k.get("key", "p56817")
        return t

    monkeypatch.setattr(targets, "target_from_uniprot", from_uniprot)
    monkeypatch.setattr(chembl, "target_candidates", lambda a, o="": [cand("CHEMBL4822")])
    return t


def test_exact_sequence_is_identified_and_mapped_to_one_chembl_target(net) -> None:
    r = resolve.identify(SEQ)
    assert (
        r.match["status"] == "exact"
        and r.match["accession"] == "P56817"
        and r.match["identity"] == 1.0
    )
    assert r.target is net and r.target.chembl_target == "CHEMBL4822" and not r.problem
    assert r.target.identification["status"] == "exact" and r.sequence["length"] == len(SEQ)
    assert r.target.identification["basis"] == "exact_target"


def test_bad_sequence_never_reaches_the_network(monkeypatch) -> None:
    monkeypatch.setattr(uniprot, "exact_accessions", lambda s: pytest.fail("network used"))
    r = resolve.identify("MKT" + "X" * 30)
    assert r.target is None and "Unsupported" in r.problem


def test_no_exact_match_asks_for_a_similarity_search_first(net, monkeypatch) -> None:
    monkeypatch.setattr(uniprot, "exact_accessions", lambda s: [])
    r = resolve.identify(SEQ, similarity=False)
    assert r.needs_similarity and r.target is None


def _hit(identity, coverage):
    return [{"accession": "P56817", "title": "Beta-secretase 1", "organism": "Homo sapiens",
             "identity": identity, "coverage": coverage, "alignment_length": 60, "evalue": 1e-40,
             "bit_score": 200.0}]  # fmt: skip


def test_a_merely_similar_protein_is_reported_but_never_borrowed(net, monkeypatch) -> None:
    monkeypatch.setattr(uniprot, "exact_accessions", lambda s: [])
    monkeypatch.setattr(blastjobs, "search", lambda s, **k: _hit(0.62, 0.95))
    r = resolve.identify(SEQ)
    assert r.target is None and r.match["status"] == "similar"
    assert r.match["identity"] == 0.62 and r.match["evalue"] == 1e-40
    assert "not borrowed" in r.problem and r.match["category"] == variants.HOMOLOGOUS


def test_a_close_variant_is_exploratory_and_never_shares_the_reference_model(
    net, monkeypatch
) -> None:
    monkeypatch.setattr(uniprot, "exact_accessions", lambda s: [])
    monkeypatch.setattr(blastjobs, "search", lambda s, **k: _hit(0.98, 0.99))
    query = SEQ[:10] + ("A" if SEQ[10] != "A" else "G") + SEQ[11:]  # one substitution
    r = resolve.identify(query)
    assert r.target is net and r.match["category"] == variants.VERY_CLOSE
    assert r.target.key.startswith("p56817_v") and r.target.key != "p56817"
    ident = r.target.identification
    assert ident["basis"] == "homology_assisted" and ident["reference_accession"] == "P56817"
    assert ident["changes"]["substitutions"][0]["position"] == 11
    assert any("borrowed" in w for w in r.warnings) and "Very close" in r.how


def test_a_change_on_an_annotated_site_refuses_the_prediction(net, monkeypatch) -> None:
    monkeypatch.setattr(uniprot, "exact_accessions", lambda s: [])
    monkeypatch.setattr(blastjobs, "search", lambda s, **k: _hit(0.98, 0.99))
    e = entry() | {
        "features": [{"type": "Active site", "start": 11, "end": 11, "description": "x"}]
    }
    monkeypatch.setattr(uniprot, "entry", lambda a: e)
    query = SEQ[:10] + ("A" if SEQ[10] != "A" else "G") + SEQ[11:]
    r = resolve.identify(query)
    assert r.target is None and "annotated functional site" in r.problem
    assert r.match["variant"]["site_check"]["hits"][0]["type"] == "Active site"


def test_a_different_organism_or_ambiguous_species_is_not_treated_as_a_variant(
    net, monkeypatch
) -> None:
    monkeypatch.setattr(uniprot, "exact_accessions", lambda s: [])
    monkeypatch.setattr(blastjobs, "search", lambda s, **k: _hit(0.98, 0.99))
    r = resolve.identify(SEQ[:5] + "W" + SEQ[6:], organism="Mus musculus")
    assert r.target is None and r.match["category"] == variants.HOMOLOGOUS
    two = [
        *_hit(0.98, 0.99),
        _hit(0.975, 0.99)[0] | {"organism": "Mus musculus", "accession": "Q1"},
    ]
    monkeypatch.setattr(blastjobs, "search", lambda s, **k: two)
    r = resolve.identify(SEQ[:5] + "W" + SEQ[6:])
    assert r.target is None and "several species" in r.problem


def test_failed_or_empty_similarity_search_is_not_a_guess(net, monkeypatch) -> None:
    monkeypatch.setattr(uniprot, "exact_accessions", lambda s: [])

    def down(s, **k):
        raise blastjobs.BlastError("NCBI down", "timed_out", "0" * 32)

    monkeypatch.setattr(blastjobs, "search", down)
    r = resolve.identify(SEQ)
    assert r.target is None and r.match["status"] == "search_failed" and "NCBI down" in r.problem
    assert "does not mean no similar protein exists" in r.problem
    monkeypatch.setattr(blastjobs, "search", lambda s, **k: [])
    r = resolve.identify(SEQ)
    assert (
        r.target is None
        and "Nothing was guessed" in r.problem
        and r.match["category"] == variants.NONE
    )


def test_uniprot_outage_is_reported(net, monkeypatch) -> None:
    def down(s):
        raise sources.SourceError("503")

    monkeypatch.setattr(uniprot, "exact_accessions", down)
    assert "could not be reached" in resolve.identify(SEQ).problem


def test_two_plausible_chembl_targets_require_a_choice(net, monkeypatch) -> None:
    two = [cand("CHEMBL1"), cand("CHEMBL2")]
    monkeypatch.setattr(chembl, "target_candidates", lambda a, o="": two)
    r = resolve.identify(SEQ)
    assert r.needs_selection and r.target is None and len(r.candidates) == 2
    chosen = resolve.identify(SEQ, chembl_target="CHEMBL2")
    assert chosen.target is net and net.chembl_target == "CHEMBL2" and not chosen.needs_selection
    bad = resolve.identify(SEQ, chembl_target="CHEMBL999")
    assert "not a single-protein" in bad.problem


def test_complex_only_or_unmeasured_targets_are_refused_with_a_reason(net, monkeypatch) -> None:
    monkeypatch.setattr(
        chembl, "target_candidates", lambda a, o="": [cand("CHEMBL9", single=False)]
    )
    assert "complex or family" in resolve.identify(SEQ).problem
    monkeypatch.setattr(chembl, "target_candidates", lambda a, o="": [])
    assert "no target record" in resolve.identify(SEQ).problem
    monkeypatch.setattr(
        chembl,
        "target_candidates",
        lambda a, o="": [cand("CHEMBL3", counts={"IC50": 0, "Ki": 0, "Kd": 0})],
    )
    r = resolve.identify(SEQ)
    assert r.target is not None and "no exact binding" in r.problem


def test_other_organism_target_is_not_selected(net, monkeypatch) -> None:
    monkeypatch.setattr(
        chembl, "target_candidates", lambda a, o="": [cand("CHEMBL7", organism="Mus musculus")]
    )
    r = resolve.identify(SEQ)
    assert (
        "complex or family" in r.problem
        or "no target" in r.problem
        or r.target.chembl_target is None
    )


def test_chembl_ranking_prefers_a_single_protein_of_the_right_organism(monkeypatch) -> None:
    def get_json(url, params=None, **kw):
        if "target.json" in url:
            return {"targets": [
                {"target_chembl_id": "CHEMBL_C", "pref_name": "Complex", "organism": "Homo sapiens",
                 "target_type": "PROTEIN COMPLEX", "target_components": [{"accession": "P1"}, {"accession": "P2"}]},
                {"target_chembl_id": "CHEMBL_S", "pref_name": "Single", "organism": "Homo sapiens",
                 "target_type": "SINGLE PROTEIN", "target_components": [{"accession": "P1"}]},
            ]}  # fmt: skip
        n = 5 if "assay" in url else 123
        if params.get("confidence_score__gte"):
            n = 4
        return {"page_meta": {"total_count": n}}

    monkeypatch.setattr(sources, "get_json", get_json)
    out = chembl.target_candidates("P1", "Homo sapiens")
    assert [c["chembl_id"] for c in out] == ["CHEMBL_S", "CHEMBL_C"]
    assert out[0]["single_protein"] and out[0]["confident_assays"] == 4
    assert not out[1]["single_protein"] and "not one protein" in out[1]["reasons"][0]
