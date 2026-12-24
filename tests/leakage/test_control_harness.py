"""Self-test of the positive/negative control harness (tests/helpers/controls.py).

IMPORTANT: ``toy_disjoint_checker`` below is a TEST FIXTURE used only to prove that the harness
can tell a working checker from a broken one. It is NOT a leakage checker, and it is not the
split-invariant logic, which is implemented and tested in Phase 2 (see tests/leakage/README.md).
"""

import pytest

from helpers.controls import (
    InvariantViolationError,
    assert_negative_control,
    assert_positive_control,
)

Case = dict[str, set[str]]


def toy_disjoint_checker(case: Case) -> None:
    overlap = case["train"] & case["test"]
    if overlap:
        raise InvariantViolationError(f"train/test overlap: {sorted(overlap)}")


def lenient_checker(case: Case) -> None:  # a broken checker that accepts everything
    return None


def over_strict_checker(case: Case) -> None:  # a broken checker that rejects everything
    raise InvariantViolationError("always rejects")


VALID: Case = {"train": {"a", "b"}, "test": {"c"}}


def leak(case: Case) -> Case:
    return {"train": case["train"] | {"c"}, "test": set(case["test"])}


def test_working_checker_passes_both_controls() -> None:
    assert_positive_control(toy_disjoint_checker, VALID)
    assert_negative_control(toy_disjoint_checker, VALID, leak, "test entity moved into train")


def test_harness_detects_a_checker_that_accepts_a_leak() -> None:
    with pytest.raises(AssertionError, match="failed to detect"):
        assert_negative_control(lenient_checker, VALID, leak, "test entity moved into train")


def test_harness_detects_an_over_strict_checker() -> None:
    with pytest.raises(AssertionError, match="over-strict"):
        assert_positive_control(over_strict_checker, VALID)
