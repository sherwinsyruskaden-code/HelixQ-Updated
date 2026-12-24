"""Audit arithmetic, checked against hand-computed expectations on the synthetic tree."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from affinitylens.data.audit import (
    audit_dataset,
    ceiling_evidence,
    duplicate_groups,
    label_distribution,
    measurement_conflicts,
    threshold_counts,
)
from affinitylens.data.loaders import load_davis, load_kiba
from helpers import fake_raw


def test_duplicate_groups_counts_identifiers_sharing_a_value() -> None:
    frame = pd.DataFrame({"id": ["a", "b", "c", "d"], "value": ["X", "Y", "X", "X"]})
    groups = duplicate_groups(frame, "id", "value")
    assert groups.n_identifiers == 4
    assert groups.n_distinct_values == 2
    assert groups.n_groups_with_multiple_ids == 1
    assert groups.n_identifiers_in_such_groups == 3
    assert groups.largest_group_size == 3
    assert groups.examples == [["a", "c", "d"]]


def test_duplicate_groups_with_no_duplicates() -> None:
    frame = pd.DataFrame({"id": ["a", "b"], "value": ["X", "Y"]})
    groups = duplicate_groups(frame, "id", "value")
    assert groups.n_groups_with_multiple_ids == 0
    assert groups.largest_group_size == 0


def test_label_distribution_reports_extremes_and_counts() -> None:
    stats = label_distribution(pd.Series([1.0, 1.0, 2.0, 3.0]))
    assert stats["n"] == 4
    assert stats["min"] == 1.0
    assert stats["max"] == 3.0
    assert stats["n_at_min"] == 2
    assert stats["n_at_max"] == 1
    assert stats["n_distinct"] == 3
    assert stats["quantiles"]["p50"] == 1.5


def test_ceiling_evidence_separates_the_spike_from_the_interior() -> None:
    # Six at the ceiling, two in the decade below it, one far below, none above.
    kd = pd.Series([10000.0] * 6 + [9500.0, 9900.0, 100.0])
    evidence = ceiling_evidence(kd, ceiling=10000.0)
    assert evidence["n_at_ceiling"] == 6
    assert evidence["n_above_ceiling"] == 0
    assert evidence["n_below_ceiling_bands"]["(0.9x, 1.0x) of ceiling"] == 2
    assert evidence["ratio_at_ceiling_to_decade_below"] == 3.0
    assert evidence["fraction_at_ceiling"] == pytest.approx(6 / 9)


def test_ceiling_evidence_ratio_is_none_when_the_decade_below_is_empty() -> None:
    evidence = ceiling_evidence(pd.Series([10000.0, 10000.0, 1.0]), ceiling=10000.0)
    assert evidence["ratio_at_ceiling_to_decade_below"] is None


def test_threshold_counts_are_inclusive_at_the_threshold() -> None:
    counts = threshold_counts(pd.Series([6.9, 7.0, 7.1]), {"binder": 7.0})
    assert counts["binder"]["n_at_or_above"] == 2
    assert counts["binder"]["fraction_at_or_above"] == pytest.approx(2 / 3)


def test_measurement_conflicts_finds_disagreement_between_identical_sequences(
    tmp_path: Path,
) -> None:
    fake_raw.write_davis(tmp_path)
    dataset = load_davis(tmp_path)
    # Proteins AAA and BBB(T1I) share sequence MKV. For drug 100 they report 1.0 vs 10.0 nM
    # (pKd 9.0 vs 8.0), so exactly one of the three shared cells conflicts.
    conflicts = measurement_conflicts(dataset, "pkd", "protein")
    assert conflicts["n_shared_cells"] == 3
    assert conflicts["n_conflicting_cells"] == 1
    assert conflicts["max_abs_difference"] == pytest.approx(1.0)


def test_measurement_conflicts_finds_disagreement_between_identical_structures(
    tmp_path: Path,
) -> None:
    fake_raw.write_davis(tmp_path)
    dataset = load_davis(tmp_path)
    # Drugs 100 and 300 share canonical SMILES CCO and disagree on every protein.
    conflicts = measurement_conflicts(dataset, "pkd", "drug")
    assert conflicts["n_shared_cells"] == 3
    assert conflicts["n_conflicting_cells"] == 2


def test_measurement_conflicts_is_empty_without_shared_features(tmp_path: Path) -> None:
    fake_raw.write_kiba(tmp_path)
    dataset = load_kiba(tmp_path)
    conflicts = measurement_conflicts(dataset, "kiba_score", "protein")
    assert conflicts["n_shared_cells"] == 0
    assert conflicts["max_abs_difference"] == 0.0


def test_measurement_conflicts_rejects_an_unknown_entity(tmp_path: Path) -> None:
    fake_raw.write_davis(tmp_path)
    with pytest.raises(ValueError, match="must be 'drug' or 'protein'"):
        measurement_conflicts(load_davis(tmp_path), "pkd", "kinase")


def test_audit_dataset_reports_dimensions_and_ceiling_for_davis(tmp_path: Path) -> None:
    fake_raw.write_davis(tmp_path)
    report = audit_dataset(load_davis(tmp_path), "pkd")
    assert report["dataset"] == "davis"
    assert report["dimensions"] == {
        "n_drugs": 3,
        "n_proteins": 3,
        "n_possible_pairs": 9,
        "n_observed_pairs": 9,
        "n_unmeasured_pairs": 0,
        "matrix_density": 1.0,
    }
    assert report["integrity"]["n_duplicate_pair_rows"] == 0
    assert report["ceiling"]["n_at_ceiling"] == 4
    assert report["duplicate_protein_sequences"]["n_groups_with_multiple_ids"] == 1


def test_audit_dataset_omits_ceiling_for_kiba(tmp_path: Path) -> None:
    fake_raw.write_kiba(tmp_path)
    report = audit_dataset(load_kiba(tmp_path), "kiba_score")
    assert "ceiling" not in report
    assert report["dimensions"]["n_unmeasured_pairs"] == 1
    assert report["labels"]["min"] == 0.0
