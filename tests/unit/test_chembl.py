"""Censoring reconciliation, on synthetic data where the right answer is known by construction."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from affinitylens.data.chembl import (
    ChemblFormatError,
    censoring_evidence,
    load_chembl_activities,
    match_drugs_by_values,
)


def _records(molecule: str, values_relations: list[tuple[float, str]]) -> list[dict]:
    return [
        {
            "activity_id": hash((molecule, i)) % 10**9,
            "molecule_chembl_id": molecule,
            "molecule_pref_name": molecule.lower(),
            "assay_description": f"Binding constant for K{i} kinase domain",
            "assay_variant_mutation": None,
            "standard_type": "Kd",
            "standard_relation": relation,
            "standard_value": str(value),
            "document_chembl_id": "CHEMBL1908390",
        }
        for i, (value, relation) in enumerate(values_relations)
    ]


def _write_pages(directory: Path, activities: list[dict]) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "page_00000.json").write_text(
        json.dumps({"activities": activities, "page_meta": {"next": None}}), encoding="utf-8"
    )


# Drug A: two censored, one exact.  Drug B: one censored, two exact.  Drug X: dropped upstream.
A = [(10000.0, ">"), (10000.0, ">"), (5.0, "=")]
B = [(10000.0, ">"), (7.0, "="), (900.0, "=")]
X = [(10000.0, ">"), (10000.0, ">"), (11.0, "=")]


def _davis(drug_values: dict[str, list[float]]) -> pd.DataFrame:
    return pd.DataFrame(
        [(d, f"p{i}", v) for d, vs in drug_values.items() for i, v in enumerate(vs)],
        columns=["drug_id", "protein_id", "kd_nm"],
    )


@pytest.fixture
def chembl(tmp_path: Path) -> pd.DataFrame:
    _write_pages(
        tmp_path,
        _records("CHEMBL_A", A) + _records("CHEMBL_B", B) + _records("CHEMBL_X", X),
    )
    return load_chembl_activities(tmp_path)


def test_loader_reads_every_record_and_types_values(chembl: pd.DataFrame) -> None:
    assert len(chembl) == 9
    assert chembl["standard_value"].dtype == float


def test_loader_rejects_a_foreign_document(tmp_path: Path) -> None:
    bad = _records("M", [(1.0, "=")])
    bad[0]["document_chembl_id"] = "CHEMBL999"
    _write_pages(tmp_path, bad)
    with pytest.raises(ChemblFormatError, match="unexpected document"):
        load_chembl_activities(tmp_path)


def test_loader_rejects_unexpected_relations(tmp_path: Path) -> None:
    _write_pages(tmp_path, _records("M", [(1.0, "<")]))
    with pytest.raises(ChemblFormatError, match="relations"):
        load_chembl_activities(tmp_path)


def test_missing_pages_are_an_error(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="fetch_chembl_davis"):
        load_chembl_activities(tmp_path)


def test_drugs_are_matched_by_value_multiset_regardless_of_order(chembl: pd.DataFrame) -> None:
    davis = _davis({"1": [5.0, 10000.0, 10000.0], "2": [900.0, 10000.0, 7.0]})
    matches = match_drugs_by_values(davis, chembl)
    assert matches == {"1": ["CHEMBL_A"], "2": ["CHEMBL_B"]}


def test_a_drug_with_no_matching_values_is_reported_unmatched(chembl: pd.DataFrame) -> None:
    matches = match_drugs_by_values(_davis({"1": [1.0, 2.0, 3.0]}), chembl)
    assert matches == {"1": []}


def test_two_molecules_with_identical_values_are_ambiguous_not_resolved(tmp_path: Path) -> None:
    _write_pages(tmp_path, _records("CHEMBL_A", A) + _records("CHEMBL_A2", A))
    chembl = load_chembl_activities(tmp_path)
    matches = match_drugs_by_values(_davis({"1": [5.0, 10000.0, 10000.0]}), chembl)
    assert sorted(matches["1"]) == ["CHEMBL_A", "CHEMBL_A2"]


def test_evidence_verifies_when_every_ceiling_entry_is_censored(chembl: pd.DataFrame) -> None:
    davis = _davis({"1": [5.0, 10000.0, 10000.0], "2": [900.0, 10000.0, 7.0]})
    evidence = censoring_evidence(davis, chembl)
    assert evidence["verified"] is True
    assert evidence["n_benchmark_entries_at_ceiling"] == 3
    assert evidence["n_matched_chembl_censored"] == 3
    assert evidence["n_chembl_exact_measurements_at_ceiling"] == 0
    assert evidence["dropped_compounds"] == ["CHEMBL_X"]
    assert evidence["censored_fraction_dropped_compounds"] == pytest.approx(2 / 3)
    assert evidence["censored_fraction_retained_compounds"] == pytest.approx(0.5)


def test_negative_control_a_genuine_measurement_at_the_ceiling_fails_verification(
    tmp_path: Path,
) -> None:
    # One *exact* record at 10,000 nM: that ceiling entry is a measurement, not censored.
    genuine = [(10000.0, "="), (10000.0, ">"), (5.0, "=")]
    _write_pages(tmp_path, _records("CHEMBL_G", genuine))
    chembl = load_chembl_activities(tmp_path)
    davis = _davis({"1": [5.0, 10000.0, 10000.0]})
    evidence = censoring_evidence(davis, chembl)
    assert evidence["n_chembl_exact_measurements_at_ceiling"] == 1
    assert evidence["verified"] is False


def test_negative_control_unmatched_drug_fails_verification(chembl: pd.DataFrame) -> None:
    davis = _davis({"1": [5.0, 10000.0, 10000.0], "ghost": [1.0, 2.0, 3.0]})
    evidence = censoring_evidence(davis, chembl)
    assert evidence["n_drugs_unmatched"] == 1
    assert evidence["verified"] is False


def test_negative_control_censoring_at_a_different_threshold_fails_verification(
    tmp_path: Path,
) -> None:
    _write_pages(tmp_path, _records("CHEMBL_T", [(5000.0, ">"), (3.0, "=")]))
    chembl = load_chembl_activities(tmp_path)
    evidence = censoring_evidence(_davis({"1": [5000.0, 3.0]}), chembl)
    assert evidence["censored_threshold_values_nm"] == [5000.0]
    assert evidence["verified"] is False
