"""Split-specific leakage invariants.

Overlap that is *intentional* in one design is *forbidden* in another, so there is no single
"leakage test". :data:`INVARIANTS` encodes the table from ``docs/METHODOLOGY.md``: for each split
design and each entity key, ``D`` means train and test must be disjoint on that key (a violation is
an error) and ``O`` means overlap is permitted and merely reported.

The checks run between ``train`` and ``test``, and between the inner ``train`` and ``val`` of the
same fold, because a validation set that leaks is just as useless for model selection as a test set
that leaks.

A violation raises :class:`InvariantViolationError`. It is never downgraded to a warning: a leaked
split silently inflates every metric computed from it, and a warning in a log is not a safeguard.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

import pandas as pd

from affinitylens.data.entities import ACYCLIC_SCAFFOLD_PREFIX
from affinitylens.data.splits import SplitFold, SplitPlan

Requirement = Literal["D", "O"]

#: Entity keys checked, in report order. ``pair`` is handled specially as a column pair.
ENTITY_KEYS: tuple[str, ...] = (
    "pair",
    "drug_id",
    "drug_group",
    "scaffold",
    "protein_id",
    "sequence_group",
    "protein_group",
)

#: The invariant table from docs/METHODOLOGY.md. D = must be disjoint, O = may overlap.
INVARIANTS: dict[str, dict[str, Requirement]] = {
    "random_pair": {
        "pair": "D", "drug_id": "O", "drug_group": "O", "scaffold": "O",
        "protein_id": "O", "sequence_group": "O", "protein_group": "O",
    },
    "cold_drug": {
        "pair": "D", "drug_id": "D", "drug_group": "D", "scaffold": "O",
        "protein_id": "O", "sequence_group": "O", "protein_group": "O",
    },
    "scaffold": {
        "pair": "D", "drug_id": "D", "drug_group": "D", "scaffold": "D",
        "protein_id": "O", "sequence_group": "O", "protein_group": "O",
    },
    "cold_protein": {
        "pair": "D", "drug_id": "O", "drug_group": "O", "scaffold": "O",
        "protein_id": "D", "sequence_group": "D", "protein_group": "D",
    },
    "cold_both": {
        "pair": "D", "drug_id": "D", "drug_group": "D", "scaffold": "O",
        "protein_id": "D", "sequence_group": "D", "protein_group": "D",
    },
}  # fmt: skip


class InvariantViolationError(AssertionError):
    """A split violates a disjointness invariant required by its design."""


@dataclass(frozen=True, slots=True)
class KeyOverlap:
    """Overlap on one entity key between two row sets."""

    key: str
    requirement: Requirement
    n_overlapping: int
    n_left: int
    n_right: int
    examples: tuple[str, ...] = ()

    @property
    def violates(self) -> bool:
        return self.requirement == "D" and self.n_overlapping > 0

    def as_dict(self) -> dict[str, object]:
        return {
            "key": self.key,
            "requirement": self.requirement,
            "n_overlapping": self.n_overlapping,
            "n_left": self.n_left,
            "n_right": self.n_right,
            "violates": self.violates,
            "examples": list(self.examples),
        }


@dataclass(frozen=True, slots=True)
class FoldLeakageReport:
    """Every key comparison for one fold."""

    split: str
    fold: int
    comparison: str
    overlaps: tuple[KeyOverlap, ...] = field(default_factory=tuple)

    @property
    def violations(self) -> tuple[KeyOverlap, ...]:
        return tuple(o for o in self.overlaps if o.violates)

    def as_dict(self) -> dict[str, object]:
        return {
            "split": self.split,
            "fold": self.fold,
            "comparison": self.comparison,
            "overlaps": [o.as_dict() for o in self.overlaps],
        }


def _values_for(frame: pd.DataFrame, key: str, rows) -> set[str]:
    sub = frame.iloc[rows]
    if key == "pair":
        return set(
            map(
                "\x00".join,
                zip(sub["drug_id"].astype(str), sub["protein_id"].astype(str), strict=True),
            )
        )
    if key == "scaffold":
        # Acyclic molecules have singleton scaffolds by construction; per METHODOLOGY the scaffold
        # invariant applies to molecules that actually have a ring system.
        column = sub["scaffold"].astype(str)
        return set(column[~column.str.startswith(ACYCLIC_SCAFFOLD_PREFIX)])
    return set(sub[key].astype(str))


def check_fold(
    frame: pd.DataFrame,
    fold: SplitFold,
    split: str,
    comparison: str = "train_vs_test",
    *,
    keys: tuple[str, ...] = ENTITY_KEYS,
) -> FoldLeakageReport:
    """Compare two row sets of one fold across every entity key."""
    if split not in INVARIANTS:
        raise InvariantViolationError(f"no invariant table for split {split!r}")
    if comparison == "train_vs_test":
        left, right = fold.train, fold.test
    elif comparison == "train_vs_val":
        left, right = fold.train, fold.val
    else:  # pragma: no cover - guarded by callers
        raise ValueError(f"unknown comparison {comparison!r}")

    table = INVARIANTS[split]
    overlaps: list[KeyOverlap] = []
    for key in keys:
        requirement = table[key]
        left_values = _values_for(frame, key, left)
        right_values = _values_for(frame, key, right)
        shared = left_values & right_values
        overlaps.append(
            KeyOverlap(
                key=key,
                requirement=requirement,
                n_overlapping=len(shared),
                n_left=len(left_values),
                n_right=len(right_values),
                examples=tuple(sorted(shared)[:3]),
            )
        )
    return FoldLeakageReport(
        split=split, fold=fold.fold, comparison=comparison, overlaps=tuple(overlaps)
    )


def audit_plan(frame: pd.DataFrame, plan: SplitPlan) -> list[FoldLeakageReport]:
    """Audit every fold of a plan on both comparisons. Raises on the first design violation."""
    reports: list[FoldLeakageReport] = []
    problems: list[str] = []
    for fold in plan.folds:
        for comparison in ("train_vs_test", "train_vs_val"):
            report = check_fold(frame, fold, plan.split, comparison)
            reports.append(report)
            for violation in report.violations:
                problems.append(
                    f"{plan.dataset}/{plan.split} fold {fold.fold} {comparison}: "
                    f"{violation.n_overlapping} shared {violation.key} "
                    f"(e.g. {', '.join(violation.examples)})"
                )
    if problems:
        raise InvariantViolationError(
            "split violates its design invariants:\n  " + "\n  ".join(problems)
        )
    return reports


def summarise_reports(reports: list[FoldLeakageReport]) -> dict[str, object]:
    """Condense an audit into the permitted-overlap figures worth reporting."""
    permitted: dict[str, list[int]] = {}
    for report in reports:
        for overlap in report.overlaps:
            if overlap.requirement == "O":
                permitted.setdefault(overlap.key, []).append(overlap.n_overlapping)
    return {
        "n_fold_comparisons": len(reports),
        "n_violations": sum(len(r.violations) for r in reports),
        "permitted_overlap_mean": {
            key: (sum(values) / len(values)) for key, values in sorted(permitted.items())
        },
    }
