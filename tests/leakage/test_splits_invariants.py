"""Split construction and leakage invariants, with a negative control per forbidden overlap.

Every split design is built on a synthetic interaction table, then audited. A checker that merely
returns "clean" proves nothing, so each ``D`` (must-be-disjoint) entry in the methodology table is
also exercised by *deliberately corrupting* a valid fold and requiring the audit to reject it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from affinitylens.data.leakage import (
    INVARIANTS,
    InvariantViolationError,
    audit_plan,
    check_fold,
)
from affinitylens.data.splits import (
    SPLIT_NAMES,
    SplitError,
    SplitFold,
    SplitPlan,
    _balanced_fold_assignment,
    build_split,
    write_split_plan,
)


def make_interactions(n_drugs: int = 40, n_proteins: int = 30, seed: int = 0) -> pd.DataFrame:
    """A dense toy table whose entity keys are deliberately *coarser* than the identifiers.

    Drugs ``d0..`` map onto fewer connectivity groups and scaffolds, and proteins onto fewer
    clusters, so that splitting on an identifier (the bug being guarded against) is observable.
    """
    rng = np.random.default_rng(seed)
    rows = []
    for d in range(n_drugs):
        for p in range(n_proteins):
            rows.append(
                {
                    "drug_id": f"d{d}",
                    "protein_id": f"p{p}",
                    "drug_group": f"conn{d // 2}",  # two identifiers per connectivity group
                    "scaffold": f"scaf{d // 4}",  # four per scaffold
                    "sequence_group": f"seq{p // 2}",  # two identifiers per identical sequence
                    "protein_group": f"clu{p // 4}",  # two sequences per cluster (nested)
                    "label": float(rng.normal()),
                }
            )
    return pd.DataFrame(rows)


@pytest.fixture(scope="module")
def table() -> pd.DataFrame:
    return make_interactions()


@pytest.mark.parametrize("split", SPLIT_NAMES)
def test_every_design_passes_its_own_invariants(table: pd.DataFrame, split: str) -> None:
    plan = build_split(table, split, dataset="toy", seed=0)
    reports = audit_plan(table, plan)  # raises on any violation
    assert len(reports) == 2 * plan.n_folds
    assert all(not report.violations for report in reports)


@pytest.mark.parametrize("split", SPLIT_NAMES)
def test_splits_are_deterministic_for_a_seed(table: pd.DataFrame, split: str) -> None:
    first = build_split(table, split, dataset="toy", seed=7)
    second = build_split(table, split, dataset="toy", seed=7)
    for a, b in zip(first.folds, second.folds, strict=True):
        assert np.array_equal(a.train, b.train)
        assert np.array_equal(a.val, b.val)
        assert np.array_equal(a.test, b.test)


@pytest.mark.parametrize("split", ["cold_drug", "cold_protein", "random_pair"])
def test_different_seeds_give_different_folds(table: pd.DataFrame, split: str) -> None:
    a = build_split(table, split, dataset="toy", seed=1)
    b = build_split(table, split, dataset="toy", seed=2)
    assert not all(np.array_equal(x.test, y.test) for x, y in zip(a.folds, b.folds, strict=True))


@pytest.mark.parametrize("split", ["random_pair", "cold_drug", "scaffold", "cold_protein"])
def test_test_folds_partition_every_row_exactly_once(table: pd.DataFrame, split: str) -> None:
    plan = build_split(table, split, dataset="toy", seed=0)
    combined = np.concatenate([fold.test for fold in plan.folds])
    assert np.array_equal(np.sort(combined), np.arange(len(table)))


def test_train_val_test_are_disjoint_and_cover_the_rows(table: pd.DataFrame) -> None:
    plan = build_split(table, "cold_drug", dataset="toy", seed=0)
    for fold in plan.folds:
        assert fold.n_total == len(table)
        assert fold.n_discarded == 0


def test_cold_both_reports_discarded_pairs_instead_of_hiding_them(table: pd.DataFrame) -> None:
    plan = build_split(table, "cold_both", dataset="toy", seed=0)
    for fold in plan.folds:
        assert fold.n_discarded > 0
        assert fold.n_total + fold.n_discarded == len(table)


def test_splitting_on_the_identifier_would_leak_but_groups_do_not(table: pd.DataFrame) -> None:
    # Documents *why* the grouping key matters: partition by drug_id and connectivity groups
    # straddle the boundary; the real cold_drug split keeps them whole.
    plan = build_split(table, "cold_drug", dataset="toy", seed=0)
    fold = plan.folds[0]
    train_groups = set(table.iloc[fold.train]["drug_group"])
    test_groups = set(table.iloc[fold.test]["drug_group"])
    assert not train_groups & test_groups

    naive_test = table.index[table["drug_id"].isin({"d0"})]  # one identifier of conn0
    naive_train = table.index[table["drug_id"].isin({"d1"})]  # its connectivity twin
    assert set(table.iloc[naive_test]["drug_group"]) & set(table.iloc[naive_train]["drug_group"])


# --- negative controls: each forbidden overlap must be caught ----------------------------------

#: (split, key that must be disjoint, the value moved from test into train to violate it)
_FORBIDDEN = [
    (split, key)
    for split, requirements in INVARIANTS.items()
    for key, requirement in requirements.items()
    if requirement == "D"
]


def _leak_one_row(fold: SplitFold) -> SplitFold:
    """Move one test row into train.

    Whole groups sit in test, so every sibling of the moved row's entities stays behind in test
    and the two sides now share that row's entity keys. This is the minimal realistic leak: one
    mis-assigned row.
    """
    donor = fold.test[0]
    return SplitFold(
        fold.fold, np.sort(np.append(fold.train, donor)), fold.val, np.setdiff1d(fold.test, [donor])
    )


@pytest.mark.parametrize(("split", "key"), [c for c in _FORBIDDEN if c[1] != "pair"])
def test_negative_control_audit_rejects_a_forbidden_overlap(
    table: pd.DataFrame, split: str, key: str
) -> None:
    plan = build_split(table, split, dataset="toy", seed=0)
    corrupted = _leak_one_row(plan.folds[0])
    violated = {o.key for o in check_fold(table, corrupted, split).violations}
    assert key in violated, f"{split}: a leaked row did not trip {key} (tripped: {violated})"


@pytest.mark.parametrize("split", SPLIT_NAMES)
def test_negative_control_pair_overlap_is_rejected(split: str) -> None:
    # A repeated measurement of one pair, with copies landing on both sides, is a pair leak.
    base = make_interactions(8, 8)
    duplicated = pd.concat([base, base.iloc[[0]]], ignore_index=True)
    last = len(duplicated) - 1
    fold = SplitFold(0, np.array([0]), np.array([1]), np.array([last]))
    violated = {o.key for o in check_fold(duplicated, fold, split).violations}
    assert "pair" in violated


@pytest.mark.parametrize("split", SPLIT_NAMES)
def test_positive_control_clean_fold_has_no_violations(table: pd.DataFrame, split: str) -> None:
    plan = build_split(table, split, dataset="toy", seed=0)
    assert not check_fold(table, plan.folds[0], split).violations


def test_audit_plan_raises_on_a_corrupted_plan(table: pd.DataFrame) -> None:
    plan = build_split(table, "cold_protein", dataset="toy", seed=0)
    bad_fold = _leak_one_row(plan.folds[0])
    bad_plan = SplitPlan(
        dataset="toy",
        split="cold_protein",
        seed=0,
        n_folds=plan.n_folds,
        folds=(bad_fold, *plan.folds[1:]),
        grouping_key=plan.grouping_key,
    )
    with pytest.raises(InvariantViolationError, match="protein_group"):
        audit_plan(table, bad_plan)


def test_permitted_overlaps_are_reported_not_asserted(table: pd.DataFrame) -> None:
    # random_pair may share drugs across train and test; that must be reported, not rejected.
    plan = build_split(table, "random_pair", dataset="toy", seed=0)
    report = check_fold(table, plan.folds[0], "random_pair")
    drug_overlap = next(o for o in report.overlaps if o.key == "drug_id")
    assert drug_overlap.requirement == "O"
    assert drug_overlap.n_overlapping > 0
    assert not report.violations


def test_scaffold_invariant_ignores_acyclic_singletons() -> None:
    frame = make_interactions(8, 6)
    # Acyclic scaffolds are singletons *per connectivity block*, exactly as entities.py builds them.
    frame["scaffold"] = [f"ACYCLIC:{g}" for g in frame["drug_group"]]
    plan = build_split(frame, "scaffold", dataset="toy", seed=0, n_folds=2)
    reports = audit_plan(frame, plan)
    scaffold_rows = [o for r in reports for o in r.overlaps if o.key == "scaffold"]
    assert all(o.n_left == 0 and o.n_right == 0 for o in scaffold_rows)


# --- construction errors and plumbing ------------------------------------------------------------


def test_too_few_groups_for_the_fold_count_is_an_error() -> None:
    with pytest.raises(SplitError, match="too coarse"):
        _balanced_fold_assignment({"a": 5, "b": 5}, n_folds=5, seed=0)


def test_unknown_split_is_rejected(table: pd.DataFrame) -> None:
    with pytest.raises(SplitError, match="unknown split"):
        build_split(table, "temporal", dataset="toy", seed=0)


def test_missing_entity_column_is_rejected(table: pd.DataFrame) -> None:
    with pytest.raises(SplitError, match="missing entity"):
        build_split(table.drop(columns=["drug_group"]), "cold_drug", dataset="toy", seed=0)


def test_overlapping_rows_inside_a_fold_are_rejected() -> None:
    with pytest.raises(SplitError, match="share"):
        SplitFold(0, np.array([1, 2]), np.array([3]), np.array([2, 4]))


def test_balanced_assignment_keeps_folds_roughly_even() -> None:
    sizes = {f"g{i}": (100 if i == 0 else 10) for i in range(30)}
    assignment = _balanced_fold_assignment(sizes, n_folds=5, seed=0)
    loads = np.zeros(5)
    for group, fold in assignment.items():
        loads[fold] += sizes[group]
    assert loads.max() - loads.min() <= 100  # bounded by the single largest group


def test_split_plan_serialises_to_json(table: pd.DataFrame, tmp_path) -> None:
    plan = build_split(table, "cold_drug", dataset="toy", seed=0, n_folds=3)
    path = write_split_plan(plan, tmp_path / "out" / "cold_drug.json")
    assert path.read_text(encoding="utf-8").endswith("\n")
