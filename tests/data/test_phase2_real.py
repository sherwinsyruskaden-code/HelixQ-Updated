"""Phase 2 assertions on the real prepared data (marker ``data``; skipped without the raw files)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from affinitylens.data.leakage import audit_plan
from affinitylens.data.manifest import verify
from affinitylens.data.prepare import load_prepared, prepare_dataset

pytestmark = pytest.mark.data

RAW_DIR = Path("data/raw")
PROCESSED = Path("data/processed")


@pytest.fixture(scope="module", autouse=True)
def _require_data() -> None:
    if (
        not (RAW_DIR / "davis").is_dir()
        or not (PROCESSED / "davis" / "prepare_manifest.json").is_file()
    ):
        pytest.skip("run scripts/fetch_raw_data.sh and `affinitylens data prepare` first")
    verify(RAW_DIR)


@pytest.fixture(scope="module")
def davis():
    return load_prepared("davis", PROCESSED)


@pytest.fixture(scope="module")
def kiba():
    return load_prepared("kiba", PROCESSED)


def test_davis_censoring_is_verified_against_chembl(davis) -> None:
    evidence = davis.manifest["censoring"]
    assert evidence["verified"] is True
    assert evidence["n_chembl_activities"] == 31_824
    assert evidence["n_chembl_censored_gt"] == 22_400
    assert evidence["n_chembl_exact_eq"] == 9_424
    assert evidence["censored_threshold_values_nm"] == [10_000.0]
    # The decisive counting argument: ceiling entries == censored records, no exact record at 10k.
    assert evidence["n_benchmark_entries_at_ceiling"] == 20_931
    assert evidence["n_matched_chembl_censored"] == 20_931
    assert evidence["n_chembl_exact_measurements_at_ceiling"] == 0
    assert evidence["n_drugs_matched_uniquely_by_values"] == 68
    assert evidence["n_drugs_ambiguous"] == 0


def test_davis_dropped_compounds_are_identified_and_more_censored(davis) -> None:
    evidence = davis.manifest["censoring"]
    assert len(evidence["dropped_compounds"]) == 4  # 72 published - 68 in the benchmark
    # The benchmark kept the *less* inert compounds, so it is mildly optimistic about measurability.
    assert (
        evidence["censored_fraction_dropped_compounds"]
        > evidence["censored_fraction_retained_compounds"]
    )


def test_davis_censored_flag_matches_the_ceiling(davis) -> None:
    table = davis.interactions
    assert int(table["censored"].sum()) == 20_931
    assert int((table["kd_nm"][table["censored"]] != 10_000.0).sum()) == 0
    assert int((table["pkd"][~table["censored"]] <= 5.0).sum()) == 0  # exact values are > 5.0


def test_davis_scaffold_split_is_degenerate_because_every_scaffold_is_unique(davis) -> None:
    summary = davis.manifest["entities"]["drugs"]
    assert summary["n_identifiers"] == summary["n_distinct_scaffolds"] == 68
    assert summary["n_acyclic"] == 0


def test_no_stereoisomer_groups_in_either_dataset(davis, kiba) -> None:
    for prepared in (davis, kiba):
        assert (
            prepared.manifest["entities"]["drugs"]["n_connectivity_groups_with_stereoisomers"] == 0
        )


def test_cluster_counts(davis, kiba) -> None:
    assert davis.manifest["entity_resolution"]["n_clusters"] == 221
    assert kiba.manifest["entity_resolution"]["n_clusters"] == 127
    assert davis.manifest["entity_resolution"]["mmseqs_version"] == "20.ae60e"


@pytest.mark.parametrize("dataset", ["davis", "kiba"])
@pytest.mark.parametrize(
    "split", ["random_pair", "cold_drug", "scaffold", "cold_protein", "cold_both"]
)
def test_stored_splits_pass_their_leakage_invariants(dataset: str, split: str) -> None:
    import numpy as np

    from affinitylens.data.splits import SplitFold, SplitPlan

    prepared = load_prepared(dataset, PROCESSED)
    stored = json.loads((PROCESSED / dataset / "splits" / f"{split}.json").read_text("utf-8"))
    folds = tuple(
        SplitFold(f["fold"], np.array(f["train"]), np.array(f["val"]), np.array(f["test"]))
        for f in stored["fold_indices"]
    )
    plan = SplitPlan(dataset, split, stored["seed"], stored["n_folds"], folds)
    assert audit_plan(prepared.interactions, plan)  # raises on any violation


def test_cold_both_discards_most_pairs_and_the_test_cell_is_small(davis) -> None:
    summary = json.loads((PROCESSED / "davis" / "splits" / "cold_both.json").read_text("utf-8"))
    for fold in summary["folds"]:
        assert fold["discarded"] > 0.4 * 30_056
        assert fold["test"] < 0.06 * 30_056


def test_preparation_is_byte_reproducible(tmp_path) -> None:
    """Re-running prepare from the raw bytes must reproduce every split file exactly."""
    prepare_dataset("davis", raw_dir=RAW_DIR, output_dir=tmp_path, seed=0)
    for name in ("random_pair", "cold_drug", "scaffold", "cold_protein", "cold_both"):
        fresh = (tmp_path / "davis" / "splits" / f"{name}.json").read_bytes()
        stored = (PROCESSED / "davis" / "splits" / f"{name}.json").read_bytes()
        assert hashlib.sha256(fresh).digest() == hashlib.sha256(stored).digest(), name
