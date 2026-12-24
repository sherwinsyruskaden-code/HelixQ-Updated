"""Loader behaviour, checked on the synthetic tree from ``tests/helpers/fake_raw.py``."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from affinitylens.data.loaders import (
    DAVIS_CEILING_PKD,
    RawDataFormatError,
    load,
    load_davis,
    load_kiba,
    pkd_from_kd_nm,
)
from helpers import fake_raw


def test_pkd_conversion_matches_the_published_definition() -> None:
    # pKd = -log10(Kd / 1e9). Computed by hand, not by calling the function under test.
    assert pkd_from_kd_nm([1e4]).tolist() == [5.0]
    assert pkd_from_kd_nm([1.0]).tolist() == [9.0]
    assert math.isclose(float(pkd_from_kd_nm([100.0])[0]), 7.0, abs_tol=1e-12)


def test_ceiling_pkd_is_consistent_with_the_ceiling_kd() -> None:
    assert float(pkd_from_kd_nm([1e4])[0]) == DAVIS_CEILING_PKD


def test_davis_long_table_covers_every_pair_in_matrix_order(tmp_path: Path) -> None:
    fake_raw.write_davis(tmp_path)
    dataset = load_davis(tmp_path)

    assert dataset.n_possible_pairs == 9
    assert dataset.n_observed_pairs == 9
    assert dataset.n_unmeasured_pairs == 0
    # Row-major over drugs then proteins, with identifiers preserved verbatim.
    first = dataset.interactions.iloc[0]
    assert (first["drug_id"], first["protein_id"], first["kd_nm"]) == ("100", "AAA", 1.0)
    assert list(dataset.proteins["protein_id"]) == ["AAA", "BBB(T1I)", "CCC"]


def test_davis_preserves_original_kd_and_adds_pkd(tmp_path: Path) -> None:
    fake_raw.write_davis(tmp_path)
    interactions = load_davis(tmp_path).interactions
    row = interactions.set_index(["drug_id", "protein_id"]).loc[("100", "AAA")]
    assert row["kd_nm"] == 1.0
    assert row["pkd"] == 9.0


def test_davis_flags_only_exact_ceiling_values(tmp_path: Path) -> None:
    fake_raw.write_davis(tmp_path)
    interactions = load_davis(tmp_path).interactions
    at_ceiling = interactions[interactions["at_assay_ceiling"]]
    assert set(at_ceiling["kd_nm"]) == {10000.0}
    # 9500 nM is near the ceiling but is a reported value, so it must not be flagged.
    near = interactions[interactions["kd_nm"] == 9500.0]
    assert len(near) == 1
    assert not bool(near.iloc[0]["at_assay_ceiling"])


def test_davis_rejects_a_matrix_with_missing_entries(tmp_path: Path) -> None:
    rows = [[1.0, 10.0, float("nan")], [1.0, 1.0, 1.0], [1.0, 1.0, 1.0]]
    root = fake_raw.write_davis(tmp_path, kd_rows=rows)
    (root / "drug-target_interaction_affinities_Kd__Davis_et_al.2011v1.txt").write_text(
        "1 10 nan\n1 1 1\n1 1 1\n", encoding="utf-8"
    )
    with pytest.raises(RawDataFormatError, match="complete matrix"):
        load_davis(tmp_path)


def test_kiba_omits_unmeasured_pairs_instead_of_imputing(tmp_path: Path) -> None:
    fake_raw.write_kiba(tmp_path)
    dataset = load_kiba(tmp_path)

    assert dataset.n_possible_pairs == 4
    assert dataset.n_observed_pairs == 3
    assert dataset.n_unmeasured_pairs == 1
    pairs = set(
        zip(
            dataset.interactions["drug_id"],
            dataset.interactions["protein_id"],
            strict=True,
        )
    )
    assert ("CHEMBL2", "P00001") not in pairs
    assert dataset.interactions["kiba_score"].notna().all()


def test_kiba_keeps_a_zero_score_as_an_observation(tmp_path: Path) -> None:
    # 0.0 is the minimum of the transformed KIBA scale, not a missing value.
    fake_raw.write_kiba(tmp_path)
    interactions = load_kiba(tmp_path).interactions
    zero = interactions[interactions["kiba_score"] == 0.0]
    assert len(zero) == 1


def test_shape_mismatch_between_matrix_and_identifiers_is_fatal(tmp_path: Path) -> None:
    root = fake_raw.write_davis(tmp_path)
    (root / "proteins.txt").write_text(json.dumps({"AAA": "MKV"}), encoding="utf-8")
    with pytest.raises(RawDataFormatError, match="does not match"):
        load_davis(tmp_path)


def test_ragged_matrix_is_fatal(tmp_path: Path) -> None:
    root = fake_raw.write_davis(tmp_path)
    (root / "drug-target_interaction_affinities_Kd__Davis_et_al.2011v1.txt").write_text(
        "1 2 3\n4 5\n6 7 8\n", encoding="utf-8"
    )
    with pytest.raises(RawDataFormatError, match="ragged"):
        load_davis(tmp_path)


def test_mismatched_ligand_files_are_fatal(tmp_path: Path) -> None:
    root = fake_raw.write_davis(tmp_path)
    (root / "ligands_iso.txt").write_text(json.dumps({"999": "CCO"}), encoding="utf-8")
    with pytest.raises(RawDataFormatError, match="different identifiers"):
        load_davis(tmp_path)


def test_load_dispatches_by_name_and_rejects_unknown(tmp_path: Path) -> None:
    fake_raw.write_davis(tmp_path)
    assert load("davis", tmp_path).name == "davis"
    with pytest.raises(ValueError, match="unknown dataset"):
        load("bindingdb", tmp_path)
