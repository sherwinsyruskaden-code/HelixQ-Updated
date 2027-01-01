"""Activity retrieval, cleaning, endpoint conversion, provenance and eligibility (ChEMBL mocked)."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from affinitylens.discovery import chembl, curate, eligibility, evidence
from affinitylens.discovery.targets import Target

SMI = ["CCO", "CCN", "CCC", "c1ccccc1", "c1ccccc1O", "c1ccccc1N", "CC(=O)O", "CCOC(C)=O"]


def rec(i, nm=10.0, *, smi=None, assay="A1", typ="IC50", **kw):
    r = {"standard_type": typ, "standard_value": str(nm), "standard_units": "nM",
         "pchembl_value": f"{9 - np.log10(nm):.2f}", "canonical_smiles": smi or SMI[i % len(SMI)],
         "molecule_chembl_id": f"CHEMBL{i}", "assay_chembl_id": assay, "target_organism": "Homo sapiens",
         "document_chembl_id": "CHEMBLD1", "assay_description": "binding"}  # fmt: skip
    return r | kw


def test_pactivity_is_minus_log10_molar_and_must_match_the_raw_value() -> None:
    df, rep = curate.curate([rec(0, 100.0)], "IC50")
    assert df.pact.iloc[0] == pytest.approx(7.0)  # 100 nM = 1e-7 M
    bad = rec(1, 100.0, pchembl_value="5.0")  # the stated pChEMBL contradicts the nM value
    df, rep = curate.curate([bad], "IC50")
    assert df.empty and rep["excluded_units_inconsistent"] == 1
    other = rec(2, 100.0, standard_units="uM")  # not interpretable as nM, never converted blindly
    assert curate.curate([other], "IC50")[1]["excluded_units_inconsistent"] == 1


def test_endpoints_are_never_mixed() -> None:
    df, rep = curate.curate([rec(0, 10.0), rec(1, 10.0, typ="Ki")], "IC50")
    assert len(df) == 1 and rep["excluded_wrong_type"] == 1


def test_assay_confidence_and_organism_filters_are_counted() -> None:
    rows = [
        rec(0, assay="OK"),
        rec(1, assay="LOW"),
        rec(2, assay="OK", target_organism="Mus musculus"),
    ]
    df, rep = curate.curate(rows, "IC50", confident_assays={"OK"}, organism="Homo sapiens")
    assert len(df) == 1
    assert rep["excluded_low_confidence_assay"] == 1 and rep["excluded_other_organism"] == 1


def test_duplicates_and_conflicts_are_kept_transparent() -> None:
    rows = [rec(0, 10.0, smi="CCO"), rec(1, 1000.0, smi="CCO"), rec(2, 10.0, smi="CCN"),
            rec(3, 10.0, smi="CCC", potential_duplicate="1"), rec(4, 10.0, smi="CCC", data_validity_comment="Outside typical range"),
            rec(5, 10.0, smi="not a smiles")]  # fmt: skip
    df, rep = curate.curate(rows, "IC50")
    eth = df[df.smiles == "CCO"].iloc[0]
    assert (
        eth.n_measurements == 2
        and eth.pact == pytest.approx(7.0)
        and eth.spread == pytest.approx(2.0)
    )
    assert len(df) == 2  # CCO merged, CCN single: duplicates never inflate the count
    assert rep["compounds_replicates_disagree_over_1_log"] == 1
    assert rep["excluded_potential_duplicate"] == 1 and rep["excluded_validity_flag"] == 1
    assert rep["excluded_invalid_smiles"] == 1


def _table(n=400, sd=1.2, scaffolds=True) -> pd.DataFrame:
    rng = np.random.default_rng(0)
    from rdkit import Chem

    rings = ["c1ccccc1", "c1ccncc1", "c1ccsc1", "c1ccoc1", "C1CCCCC1", "C1CCCC1", "C1CCNCC1",
             "C1COCCN1", "c1ccc2ccccc2c1", "c1ccc2[nH]ccc2c1", "c1cncnc1", "c1c[nH]cn1"]  # fmt: skip
    smi = []
    for sub in ("", "(C)", "(F)", "(O)", "(N)"):
        for r1 in rings:
            for r2 in rings:
                m = Chem.MolFromSmiles(f"{r1}C{sub}C{r2}")
                if m is not None:
                    smi.append(Chem.MolToSmiles(m))
    smi = list(dict.fromkeys(smi))[:n]
    return pd.DataFrame({"inchikey": [f"K{i:04d}" for i in range(len(smi))], "smiles": smi,
                         "pact": 6 + rng.normal(0, sd, len(smi)), "n_measurements": 1, "spread": 0.0})  # fmt: skip


def test_eligibility_needs_more_than_a_compound_count() -> None:
    good = eligibility.assess(eligibility.quality(_table(), {"records": 400}), "IC50")
    assert good["eligible"], good["reasons"]
    flat = eligibility.assess(eligibility.quality(_table(sd=0.1), {"records": 400}), "IC50")
    assert not flat["eligible"] and {"activity_spread", "activity_range"} <= set(flat["failed"])
    small = eligibility.assess(eligibility.quality(_table(n=60), {"records": 60}), "IC50")
    assert "compounds" in small["failed"]
    assert not eligibility.assess(eligibility.quality(_table(), {"records": 400}), None)["eligible"]
    assert len(good["tests"]) == 6


def test_dataset_build_records_provenance_and_archives_on_refresh(monkeypatch, tmp_path) -> None:
    monkeypatch.setattr(evidence, "DATA", tmp_path)
    lib = _table(300)
    rows = [
        rec(i, 10 ** (9 - p), smi=s)
        for i, (s, p) in enumerate(zip(lib.smiles, lib.pact, strict=True))
    ]
    state = {"rows": rows}
    monkeypatch.setattr(
        chembl, "best_type", lambda t: ("IC50", {"IC50": len(rows), "Ki": 0, "Kd": 0})
    )
    monkeypatch.setattr(chembl, "fetch_activities", lambda t, s: state["rows"])
    monkeypatch.setattr(chembl, "confident_assays", lambda t, c=8: {"A1"})
    monkeypatch.setattr(chembl, "chembl_release", lambda: "CHEMBL_TEST")
    t = Target(
        key="x1",
        disease="",
        name="X",
        organism="Homo sapiens",
        accession="P1",
        sequence="M" * 50,
        chembl_target="CHEMBL1",
    )
    df, rep = evidence.build(t)
    for k in (
        "retrieved_at",
        "dataset_sha256",
        "records_raw",
        "records_retained",
        "query",
        "filtering",
        "endpoint_definition",
        "quality",
        "eligibility",
        "chembl_release",
        "accession",
    ):
        assert k in rep, k
    assert rep["records_raw"] == 300 and rep["dataset_sha256"] == evidence.dataset_hash(df)
    assert (tmp_path / "x1.raw.parquet").exists()  # raw values and assay metadata preserved
    raw = pd.read_parquet(tmp_path / "x1.raw.parquet")
    assert {"standard_value", "standard_units", "assay_chembl_id", "document_chembl_id"} <= set(
        raw.columns
    )
    first = rep["dataset_sha256"]
    _, rep2 = evidence.build(t)  # cached: nothing is downloaded or rewritten
    assert rep2["dataset_sha256"] == first and not (tmp_path / "x1.history").exists()
    state["rows"] = rows[:250]
    evidence.build(t, refresh=True)
    hist = list((tmp_path / "x1.history").iterdir())
    assert len(hist) == 1 and (hist[0] / "x1.parquet").exists()  # the validated dataset was kept
    assert json.loads((tmp_path / "x1.report.json").read_text())["dataset_sha256"] != first


def test_build_refuses_targets_without_exact_binding_data(monkeypatch, tmp_path) -> None:
    monkeypatch.setattr(evidence, "DATA", tmp_path)
    monkeypatch.setattr(chembl, "best_type", lambda t: ("IC50", {"IC50": 0, "Ki": 0, "Kd": 0}))
    t = Target(
        key="x2",
        disease="",
        name="X",
        organism="Homo sapiens",
        accession="P1",
        sequence="M" * 50,
        chembl_target="CHEMBL1",
    )
    with pytest.raises(ValueError, match="no exact binding"):
        evidence.build(t)
    t2 = Target(key="x3", disease="", name="X", organism="o", accession="P1", sequence="M" * 50)
    with pytest.raises(ValueError, match="no ChEMBL target"):
        evidence.build(t2)
    assert not list(tmp_path.iterdir())  # nothing half-written is left behind
