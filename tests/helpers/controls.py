"""Positive / negative control pattern for invariant checkers.

Every leakage or invariant checker added in later phases is tested with this pattern:

* a **positive control** is a valid case the checker MUST accept (this guards against an
  over-strict checker, e.g. one that forbids drug overlap in a random pair split, where overlap
  is intentional), and
* a **negative control** is a valid case with ONE deliberate violation (a "mutation") that the
  checker MUST reject (this guards against a checker that silently accepts everything).

A checker signals a violation by raising ``InvariantViolationError``.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TypeVar

T = TypeVar("T")


class InvariantViolationError(AssertionError):
    """Raised by an invariant checker when the case under test breaks an invariant."""


def assert_positive_control(checker: Callable[[T], None], valid_case: T) -> None:
    try:
        checker(valid_case)
    except InvariantViolationError as exc:
        raise AssertionError(
            f"checker rejected a case that is valid by construction (over-strict): {exc}"
        ) from exc


def assert_negative_control(
    checker: Callable[[T], None], valid_case: T, mutate: Callable[[T], T], what: str
) -> None:
    """Apply one deliberate mutation to a valid case; the checker must raise."""
    assert_positive_control(checker, valid_case)  # the unmutated case must pass first
    mutated = mutate(valid_case)
    try:
        checker(mutated)
    except InvariantViolationError:
        return
    raise AssertionError(f"checker failed to detect a deliberate violation: {what}")
