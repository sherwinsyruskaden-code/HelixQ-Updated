"""Assertions about the **real** Davis and KIBA files.

Marked ``data``: these are skipped unless ``data/raw`` holds the verified files, so CI (which has
no licensed data) stays green. Run them with ``make test-data``.

Each number here was measured first and pinned afterwards. They are regression locks: if an
upstream file is ever replaced, or a loader changes meaning, these fail loudly rather than letting
a different dataset masquerade as the audited one.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from affinitylens.data.audit import audit_dataset, ceiling_evidence
from affinitylens.data.loaders import load_davis, load_kiba
from affinitylens.data.manifest import verify

pytestmark = pytest.mark.data

RAW_DIR = Path("data/raw")


@pytest.fixture(scope="module", autouse=True)
def _require_verified_raw_data() -> None:
    if not (RAW_DIR / "davis").is_dir() or not (RAW_DIR / "kiba").is_dir():
        pytest.skip("data/raw is absent; run scripts/fetch_raw_data.sh")
    verify(RAW_DIR)


@pytest.fixture(scope="module")
def davis():
    return load_davis(RAW_DIR)


@pytest.fixture(scope="module")
def kiba():
    return load_kiba(RAW_DIR)


def test_davis_dimensions(davis) -> None:
    assert (len(davis.drugs), len(davis.proteins)) == (68, 442)
    assert davis.n_possible_pairs == 30_056
    assert davis.n_observed_pairs == 30_056
    assert davis.n_unmeasured_pairs == 0


def test_davis_kd_range_stops_exactly_at_the_panel_ceiling(davis) -> None:
    kd = davis.interactions["kd_nm"]
    assert kd.min() == pytest.approx(0.016)
    assert kd.max() == 10_000.0
    assert int((kd > 10_000.0).sum()) == 0


def test_davis_ceiling_is_a_spike_not_a_density(davis) -> None:
    evidence = ceiling_evidence(davis.interactions["kd_nm"])
    assert evidence["n_at_ceiling"] == 20_931
    assert evidence["fraction_at_ceiling"] == pytest.approx(0.6964, abs=5e-5)
    # 81 pairs are reported in the decade below the ceiling against 20,931 exactly at it.
    assert evidence["n_below_ceiling_bands"]["(0.9x, 1.0x) of ceiling"] == 81
    assert evidence["ratio_at_ceiling_to_decade_below"] > 250


def test_davis_pkd_has_a_hard_floor_at_five(davis) -> None:
    pkd = davis.interactions["pkd"]
    assert pkd.min() == 5.0
    assert int((pkd < 5.0).sum()) == 0
    assert int((pkd == 5.0).sum()) == 20_931
    assert pkd.max() == pytest.approx(10.7959, abs=1e-4)


def test_davis_protein_identifiers_collapse_onto_fewer_sequences(davis) -> None:
    # 442 assay names, 379 distinct sequences: mutation and phosphorylation state are annotated
    # in the identifier but absent from the sequence.
    report = audit_dataset(davis, "pkd")
    groups = report["duplicate_protein_sequences"]
    assert groups["n_identifiers"] == 442
    assert groups["n_distinct_values"] == 379
    assert groups["n_groups_with_multiple_ids"] == 18
    assert groups["n_identifiers_in_such_groups"] == 81
    assert groups["largest_group_size"] == 15


def test_davis_drug_structures_are_all_distinct(davis) -> None:
    report = audit_dataset(davis, "pkd")
    assert report["duplicate_drug_structures"]["n_groups_with_multiple_ids"] == 0


def test_davis_identical_sequences_carry_conflicting_labels(davis) -> None:
    # The irreducible floor for any sequence-only protein representation.
    report = audit_dataset(davis, "pkd")
    conflicts = report["conflicts"]["by_protein_sequence"]
    assert conflicts["n_shared_cells"] > 0
    assert conflicts["n_conflicting_cells"] > 0
    assert conflicts["max_abs_difference"] > 1.0


def test_kiba_dimensions_and_sparsity(kiba) -> None:
    assert (len(kiba.drugs), len(kiba.proteins)) == (2111, 229)
    assert kiba.n_possible_pairs == 483_419
    assert kiba.n_observed_pairs == 118_254
    assert kiba.n_unmeasured_pairs == 365_165
    assert kiba.n_observed_pairs / kiba.n_possible_pairs == pytest.approx(0.2446, abs=5e-5)


def test_kiba_scale_minimum_is_exactly_zero(kiba) -> None:
    # The signature of the He et al. (2017) shift: negate, then translate so the minimum is 0.
    scores = kiba.interactions["kiba_score"]
    assert scores.min() == 0.0
    assert int((scores == 0.0).sum()) == 1
    assert scores.max() == pytest.approx(17.200179, abs=1e-6)


def test_kiba_distribution_is_inconsistent_with_the_untransformed_direction(kiba) -> None:
    # If these were raw Tang scores (lower = stronger, binder cut <= 3.0), binders would be
    # plentiful. Seven observations in 118,254 rules that reading out.
    scores = kiba.interactions["kiba_score"]
    assert int((scores <= 3.0).sum()) == 7
    assert int((scores >= 12.1).sum()) == 24_828


def test_kiba_has_duplicate_drug_structures(kiba) -> None:
    report = audit_dataset(kiba, "kiba_score")
    groups = report["duplicate_drug_structures"]
    assert groups["n_identifiers"] == 2111
    assert groups["n_distinct_values"] == 2068
    assert groups["n_groups_with_multiple_ids"] > 0


def test_kiba_protein_sequences_are_all_distinct(kiba) -> None:
    report = audit_dataset(kiba, "kiba_score")
    assert report["duplicate_protein_sequences"]["n_groups_with_multiple_ids"] == 0


def test_no_duplicate_pair_rows_in_either_dataset(davis, kiba) -> None:
    for dataset, column in ((davis, "pkd"), (kiba, "kiba_score")):
        report = audit_dataset(dataset, column)
        assert report["integrity"]["n_duplicate_pair_rows"] == 0
        assert report["integrity"]["n_null_labels"] == 0
