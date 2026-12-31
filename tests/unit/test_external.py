"""Independent external validation: leakage control, metrics, statuses. BindingDB/ChEMBL are replaced."""

from __future__ import annotations

import json
from typing import ClassVar

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem

from affinitylens.discovery import chemcheck, external, sources, targetmodel

RINGS = ["c1ccccc1", "c1ccncc1", "c1ccoc1", "c1ccsc1", "C1CCCCC1", "C1CCNCC1", "c1ccc2ccccc2c1", "c1cnc2ccccc2c1",
         "C1CCOC1", "c1cc[nH]c1", "c1cncnc1", "C1CC1", "c1ccc2[nH]ccc2c1", "C1CCCC1", "c1ncc[nH]1", "c1ccc2occc2c1"]  # fmt: skip
SUBS = ["C", "CC", "CCC", "Cl", "F", "OC", "N", "C(=O)O", "C#N", "CO"]


def library(n):
    out = []
    for r in RINGS:
        for s in SUBS:
            m = Chem.MolFromSmiles(r)
            # attach the substituent to the first aromatic or aliphatic carbon
            em = Chem.RWMol(m)
            sm = Chem.MolFromSmiles(s)
            combo = Chem.CombineMols(em, sm)
            rw = Chem.RWMol(combo)
            rw.AddBond(0, m.GetNumAtoms(), Chem.BondType.SINGLE)
            try:
                Chem.SanitizeMol(rw)
            except Exception:
                continue
            out.append(Chem.MolToSmiles(rw))
    out = list(dict.fromkeys(out))
    return out[:n]


class Stub:
    meta: ClassVar = {"provenance": {"data_sha256": "abc", "trained_at": "t"}}

    def __init__(self, noise):
        self.noise = noise

    def predict(self, smiles):
        rng = np.random.default_rng(1)
        truth = np.array([TRUTH[s] for s in smiles])
        pred = (
            truth + rng.normal(0, self.noise, len(smiles))
            if self.noise < 5
            else rng.uniform(4, 9, len(smiles))
        )
        return pd.DataFrame({"pred": pred, "low": pred - 1.2, "high": pred + 1.2,
                             "nearest_training_similarity": np.linspace(0.2, 0.9, len(smiles)),
                             "in_domain": np.linspace(0.2, 0.9, len(smiles)) >= 0.35})  # fmt: skip


TRUTH: dict[str, float] = {}


def rec(smiles, std="IC50", nm="100", pmid="1", doi=""):
    return {
        "smile": smiles + " |r|",
        "affinity_type": std,
        "affinity": nm,
        "pmid": pmid,
        "doi": doi,
    }


@pytest.fixture
def world(tmp_path, monkeypatch):
    monkeypatch.setattr(external, "DATA", tmp_path)
    mols = [chemcheck.standardise(s).smiles for s in library(160)]
    mols = [mols[i] for i in np.random.default_rng(3).permutation(len(mols))]
    train, ext = mols[:30], mols[30:]
    pd.DataFrame({"inchikey": [chemcheck.standardise(s).inchikey for s in train], "smiles": train,
                  "pact": np.linspace(5, 8, len(train))}).to_parquet(tmp_path / "t.parquet")  # fmt: skip
    (tmp_path / "t.report.json").write_text(json.dumps({"accession": "P1", "measurement": "IC50", "chembl_target": "CHEMBL1"}))  # fmt: skip
    rng = np.random.default_rng(0)
    for s in mols:
        TRUTH[s] = float(rng.uniform(4.5, 9))
    monkeypatch.setattr(targetmodel, "load", lambda key: Stub(0.5))
    return train, ext


def nm(p):  # pActivity -> nM
    return str(10 ** (9 - p))


def records(ext, train):
    good = [rec(s, nm=nm(TRUTH[s]), pmid=str(100 + i % 12)) for i, s in enumerate(ext)]
    bad = [
        rec(ext[0], std="Ki", pmid="500"),  # other endpoint
        rec(ext[1], nm=">1000", pmid="501"),  # censored
        rec(ext[2], pmid=""),  # no publication
        rec("not a smiles", pmid="502"),  # invalid structure
        rec(train[0], nm=nm(6.0), pmid="503"),  # compound is in the training set
        rec(ext[3], nm=nm(6.0), pmid="999"),  # publication that supplied training data
        rec(ext[4], nm=nm(6.0), pmid="998"),  # publication that could not be checked
        rec(
            ext[5], nm=nm(TRUTH[ext[5]]), pmid=str(100 + 5 % 12)
        ),  # exact duplicate of a good record
    ]
    return good + bad


def overlap(shared=("pmid:999",), unchecked=("pmid:998",)):
    return lambda pubs, target, docs, say: (set(shared) & set(pubs), set(unchecked) & set(pubs))


def test_affinity_parsing_rejects_censored_and_invalid_values() -> None:
    assert external.parse_affinity("71") == 71.0 and external.parse_affinity("1.5e3") == 1500.0
    for bad in (">1000", "<5", "~3", "", None, "0", "-4", "abc"):
        assert external.parse_affinity(bad) is None


def test_decision_requires_enough_independent_data_and_never_flatters() -> None:
    good = {"spearman": 0.6, "spearman_ci": [0.45, 0.72], "beats_train_mean": True}
    assert external.decide(5, 3, None)[0] == "not_externally_validated"
    assert external.decide(30, 20, good)[0] == "limited_external_evidence"
    assert external.decide(80, 10, good)[0] == "limited_external_evidence"  # too few scaffolds
    assert external.decide(80, 20, good)[0] == "independently_validated"
    wide = good | {"spearman_ci": [0.1, 0.7]}
    assert external.decide(80, 20, wide)[0] == "inconclusive"
    poor = {"spearman": 0.05, "spearman_ci": [-0.2, 0.25], "beats_train_mean": False}
    st, verdict = external.decide(80, 20, poor)
    assert st == "failed_external" and "did not generalise" in verdict
    assert external.decide(80, 20, good | {"beats_train_mean": False})[0] == "failed_external"


def test_metrics_are_computed_against_baselines_with_intervals() -> None:
    y = np.linspace(4, 9, 60)
    m = external.metrics(
        y,
        y.copy(),
        y - 1,
        y + 1,
        np.linspace(0.1, 0.9, 60),
        np.full(60, y.mean()),
        y + 2,
        np.ones(60, bool),
    )
    assert (
        m["rmse"] == 0
        and m["spearman"] == 1.0
        and m["interval_coverage"] == 1.0
        and m["beats_train_mean"]
    )
    assert m["baseline_nearest_neighbour"]["rmse"] == 2.0 and m["r2"] == 1.0 and m["spearman_ci"]
    assert sum(b["n"] for b in m["by_similarity"]) == 60
    small = external.metrics(
        y[:5],
        y[:5],
        y[:5] - 1,
        y[:5] + 1,
        np.full(5, 0.5),
        np.full(5, 6.0),
        y[:5],
        np.ones(5, bool),
    )
    assert small["spearman_ci"] is None  # no interval claimed from five points


def test_leakage_is_removed_counted_and_the_remaining_data_are_evaluated(world) -> None:
    train, ext = world
    out = external.validate("t", fetch=lambda acc: records(ext, train), overlap=overlap())
    f = out["flow"]
    assert f["excluded_other_endpoint"] == 1 and f["excluded_censored_or_invalid_value"] == 1
    assert f["excluded_no_publication"] == 1 and f["excluded_invalid_structure"] == 1
    assert f["duplicate_records_removed"] == 1
    assert f["excluded_shared_publication"] == 1 and f["excluded_publication_unchecked"] == 1
    assert f["excluded_compound_in_training_set"] == 1
    assert out["n"] == len(ext) == f["independent_compounds"]
    assert (
        out["status"] in {"independently_validated", "inconclusive"}
        and out["metrics"]["n"] == out["n"]
    )
    assert {c["check"] for c in out["overlap_checks"]} >= {"Publication overlap with training data", "Compound overlap with training set"}  # fmt: skip
    assert external.load("t")["external_sha256"] == out["external_sha256"]
    # no external compound is a training compound
    stored = {r["smiles"] for r in out["records"]}
    assert not stored & set(world[0])


def test_unrelated_predictions_are_reported_as_failure_not_hidden(world, monkeypatch) -> None:
    _, ext = world
    train = world[0]
    monkeypatch.setattr(targetmodel, "load", lambda key: Stub(10))
    out = external.validate("t", fetch=lambda acc: records(ext, train), overlap=overlap())
    assert out["status"] == "failed_external" and "did not generalise" in out["verdict"]


def test_too_little_independent_data_is_not_validated(world) -> None:
    ext = world[1]
    few = [rec(s, nm=nm(TRUTH[s]), pmid="7") for s in ext[:6]]
    out = external.validate("t", fetch=lambda acc: few, overlap=overlap(()))
    assert out["status"] == "not_externally_validated" and out["metrics"] is None and out["n"] == 6
    out = external.validate("t", fetch=lambda acc: [], overlap=overlap(()))
    assert out["status"] == "not_externally_validated" and out["flow"]["records_downloaded"] == 0


def test_limited_evidence_for_a_small_set(world) -> None:
    ext = world[1]
    some = [rec(s, nm=nm(TRUTH[s]), pmid=str(i)) for i, s in enumerate(ext[:30])]
    out = external.validate("t", fetch=lambda acc: some, overlap=overlap(()))
    assert out["status"] == "limited_external_evidence" and out["metrics"]["n"] == 30


def test_service_outage_variant_and_missing_model_are_reported_honestly(world, monkeypatch) -> None:
    def down(acc):
        raise sources.SourceError("503")

    out = external.validate("t", fetch=down)
    assert out["status"] == "not_externally_validated" and "could not be reached" in out["verdict"]
    rep = json.loads((external.DATA / "t.report.json").read_text()) | {"borrowed_from": "P9"}
    (external.DATA / "t.report.json").write_text(json.dumps(rep))
    assert "variant" in external.validate("t", fetch=down)["verdict"]
    rep.pop("borrowed_from")
    (external.DATA / "t.report.json").write_text(json.dumps(rep))
    monkeypatch.setattr(targetmodel, "load", lambda key: None)
    assert "no trained model" in external.validate("t", fetch=down)["verdict"]


def test_publication_overlap_uses_training_documents_and_chembl(monkeypatch) -> None:
    monkeypatch.setattr(
        external,
        "_chembl_document",
        lambda pub: {"pmid:1": "D1", "pmid:2": "D2", "pmid:3": None}[pub],
    )
    monkeypatch.setattr(external, "_chembl_has_target_data", lambda doc, tgt: doc == "D2")
    shared, unchecked = external.shared_publications(
        ["pmid:1", "pmid:2", "pmid:3"], "CHEMBL1", {"D1"}, lambda m: None
    )
    assert (
        shared == {"pmid:1", "pmid:2"} and unchecked == set()
    )  # D1 in training docs; D2 has target data

    def boom(pub):
        raise sources.SourceError("x")

    monkeypatch.setattr(external, "_chembl_document", boom)
    shared, unchecked = external.shared_publications(["pmid:1"], "CHEMBL1", set(), lambda m: None)
    assert shared == set() and unchecked == {"pmid:1"}  # unknown is never assumed independent
    assert external.shared_publications(["pmid:1"], None, set(), lambda m: None)[1] == {"pmid:1"}
