"""UniProt exact matching and the BLAST client, against recorded response shapes (no network)."""

from __future__ import annotations

import json

import pytest

from affinitylens.discovery import blast, sources, uniprot

JSON2 = {"BlastOutput2": [{"report": {"results": {"search": {
    "query_len": 100,
    "hits": [
        {"description": [{"accession": "P12345.2", "title": "Kinase X", "sciname": "Homo sapiens"}],
         "hsps": [{"bit_score": 50, "evalue": 1e-20, "identity": 40, "align_len": 50,
                   "query_from": 1, "query_to": 50},
                  {"bit_score": 190, "evalue": 2e-60, "identity": 90, "align_len": 96,
                   "query_from": 5, "query_to": 100}]},
        {"description": [{"accession": "Q99999.1", "title": "Other", "sciname": "Mus musculus"}],
         "hsps": [{"bit_score": 30, "evalue": 1e-4, "identity": 20, "align_len": 40,
                   "query_from": 10, "query_to": 49}]},
    ]}}}}]}  # fmt: skip


def test_blast_hits_report_identity_coverage_and_evalue() -> None:
    hits = blast.parse_hits(JSON2)
    top = hits[0]
    assert top["accession"] == "P12345"  # version suffix removed
    assert top["identity"] == pytest.approx(90 / 96, abs=1e-3)  # best alignment, not the first
    assert top["coverage"] == pytest.approx(0.96)
    assert top["evalue"] == 2e-60 and top["alignment_length"] == 96
    assert hits[1]["organism"] == "Mus musculus"


def _fake_http(script: list[str]):
    calls: list[dict] = []

    def http(params, post=False, timeout=90.0):
        calls.append(params)
        return script.pop(0)

    return http, calls


def test_blast_polls_until_ready_and_caches(monkeypatch, tmp_path) -> None:
    monkeypatch.setattr(sources, "CACHE", tmp_path)
    http, calls = _fake_http([
        "RID = ABC123\n RTOE = 5", "Status=WAITING", "Status=READY\nThereAreHits=yes",
        json.dumps(JSON2),
    ])  # fmt: skip
    monkeypatch.setattr(blast, "_http", http)
    sleeps: list[float] = []
    hits = blast.search("M" * 60, sleep=sleeps.append)
    assert hits[0]["accession"] == "P12345" and len(sleeps) == 2
    assert min(sleeps) >= blast.POLL_SECONDS  # never polls faster than the allowed rate
    again = blast.search("M" * 60, sleep=sleeps.append)  # served from the cache
    assert again == hits and len(calls) == 4


def test_blast_no_hits_failure_and_timeout(monkeypatch, tmp_path) -> None:
    monkeypatch.setattr(sources, "CACHE", tmp_path)
    http, _ = _fake_http(["RID = R1\nRTOE = 1", "Status=READY\nThereAreHits=no"])
    monkeypatch.setattr(blast, "_http", http)
    assert blast.search("A" * 40, sleep=lambda s: None) == []
    http, _ = _fake_http(["RID = R2\nRTOE = 1", "Status=FAILED"])
    monkeypatch.setattr(blast, "_http", http)
    with pytest.raises(sources.SourceError, match="failed"):
        blast.search("C" * 40, sleep=lambda s: None)
    http, _ = _fake_http(["RID = R3\nRTOE = 1"] + ["Status=WAITING"] * 50)
    monkeypatch.setattr(blast, "_http", http)
    with pytest.raises(sources.SourceError, match="too long"):
        blast.search("D" * 40, sleep=lambda s: None, max_wait=50)
    http, _ = _fake_http(["no request id in this reply"])
    monkeypatch.setattr(blast, "_http", http)
    with pytest.raises(sources.SourceError, match="did not accept"):
        blast.search("E" * 40, sleep=lambda s: None)


def test_uniprot_exact_match_uses_the_sequence_checksum(monkeypatch) -> None:
    seen: dict = {}

    def get_json(url, params=None, **kw):
        if "uniparc" in url:
            seen.update(url=url, params=params)
            return {"results": [{"uniProtKBAccessions": ["A0A024R3D7.1", "P56817.1", "P56817-2"]},
                                {"uniProtKBAccessions": ["P56817.2"]}]}  # fmt: skip
        assert "reviewed:true" in params["query"]
        return {"results": [{"primaryAccession": "P56817"}]}

    monkeypatch.setattr(sources, "get_json", get_json)
    accs = uniprot.exact_accessions("MKT" * 10)
    assert accs == ["P56817", "A0A024R3D7"]  # versions and isoforms collapsed, reviewed first
    assert seen["params"]["query"] == f"checksum:{uniprot.md5_of('MKT' * 10)}"
    assert len(uniprot.md5_of("MKT")) == 32


def test_uniprot_entry_summary(monkeypatch) -> None:
    js = {
        "primaryAccession": "P56817", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "organism": {"scientificName": "Homo sapiens", "taxonId": 9606},
        "proteinDescription": {"recommendedName": {"fullName": {"value": "Beta-secretase 1"}}},
        "genes": [{"geneName": {"value": "BACE1"}}],
        "comments": [{"commentType": "FUNCTION", "texts": [{"value": "Cleaves APP."}]}],
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "1FKN"}, {"database": "GO", "id": "x"}],
        "sequence": {"value": "MKT", "length": 3},
    }  # fmt: skip
    monkeypatch.setattr(sources, "get_json", lambda *a, **k: js)
    e = uniprot.entry("P56817-1")
    assert e["name"] == "Beta-secretase 1" and e["reviewed"] and e["pdb"] == ["1FKN"]
    assert e["genes"] == ["BACE1"] and e["function"].startswith("Cleaves")
