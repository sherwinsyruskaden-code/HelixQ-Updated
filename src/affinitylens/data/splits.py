"""Deterministic, entity-aware split construction.

Five split designs, each answering a different generalisation question:

===============  ====================================================================
``random_pair``  a new measurement for a drug and protein both already seen
``cold_drug``    a drug never seen in training (grouped by molecular connectivity)
``scaffold``     a drug whose Bemis-Murcko scaffold was never seen
``cold_protein`` a protein whose MMseqs2 cluster was never seen
``cold_both``    a drug *and* a protein, both unseen
===============  ====================================================================

Design rules
------------
**Groups move whole.** Every split partitions *entity groups*, never individual pairs, and the
grouping key is the strictest feature-level identity for that question: connectivity
(``inchikey_block1``) for drugs, MMseqs2 ``cluster_id`` for proteins. Splitting on ``drug_id`` or
``protein_id`` would leak, because Phase 1 showed those identifiers are not unique per feature.

**Nested by construction.** Each outer fold yields ``train``, ``val`` and ``test``. The validation
set is carved out of the outer training set using the *same* grouping key, so validation answers the
same generalisation question as the test set it stands in for. Hyperparameters are chosen on
``val``; ``test`` is untouched until the Phase 8 evaluation lock.

**Deterministic.** Group-to-fold assignment is seeded, then balanced greedily by interaction count:
shuffle the sorted group list with ``numpy.random.default_rng(seed)``, then place groups largest
first into whichever fold currently holds fewest interactions. Same seed and same inputs give
byte-identical folds; nothing depends on dict or set iteration order.

**Cold-both discards, and says so.** With drugs partitioned into K folds and proteins into K folds,
the test cell is (drug fold *i*, protein fold *i*) and training keeps only pairs whose drug is in
neither held-out drug group nor held-out protein cluster. Pairs that are cold in exactly one
dimension belong to neither set and are *dropped*; ``SplitFold.n_discarded`` records how many. This
is why ``docs/METHODOLOGY.md`` marks cold-both exploratory: the usable fraction can be small.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd

SplitName = Literal["random_pair", "cold_drug", "scaffold", "cold_protein", "cold_both"]

SPLIT_NAMES: tuple[SplitName, ...] = (
    "random_pair",
    "cold_drug",
    "scaffold",
    "cold_protein",
    "cold_both",
)

#: Which column each design partitions. ``None`` means individual pairs (random_pair), and
#: cold_both partitions two columns at once.
GROUPING_KEY: dict[str, tuple[str, ...]] = {
    "random_pair": (),
    "cold_drug": ("drug_group",),
    "scaffold": ("scaffold",),
    "cold_protein": ("protein_group",),
    "cold_both": ("drug_group", "protein_group"),
}


class SplitError(RuntimeError):
    """A split could not be constructed as specified."""


@dataclass(frozen=True, slots=True)
class SplitFold:
    """One outer fold: disjoint train / val / test row indices into the interaction table."""

    fold: int
    train: np.ndarray
    val: np.ndarray
    test: np.ndarray
    n_discarded: int = 0

    def __post_init__(self) -> None:
        sizes = {"train": self.train, "val": self.val, "test": self.test}
        for name, indices in sizes.items():
            if indices.ndim != 1:
                raise SplitError(f"fold {self.fold}: {name} indices must be 1-D")
        overlaps = {
            ("train", "val"): np.intersect1d(self.train, self.val),
            ("train", "test"): np.intersect1d(self.train, self.test),
            ("val", "test"): np.intersect1d(self.val, self.test),
        }
        for (left, right), shared in overlaps.items():
            if shared.size:
                raise SplitError(f"fold {self.fold}: {left} and {right} share {shared.size} row(s)")

    @property
    def n_total(self) -> int:
        return int(self.train.size + self.val.size + self.test.size)

    def sizes(self) -> dict[str, int]:
        return {
            "train": int(self.train.size),
            "val": int(self.val.size),
            "test": int(self.test.size),
            "discarded": int(self.n_discarded),
        }


@dataclass(frozen=True, slots=True)
class SplitPlan:
    """All outer folds for one dataset and one split design."""

    dataset: str
    split: str
    seed: int
    n_folds: int
    folds: tuple[SplitFold, ...]
    grouping_key: tuple[str, ...] = ()
    metadata: dict[str, object] = field(default_factory=dict)

    def summary(self) -> dict[str, object]:
        return {
            "dataset": self.dataset,
            "split": self.split,
            "seed": self.seed,
            "n_folds": self.n_folds,
            "grouping_key": list(self.grouping_key),
            "folds": [fold.sizes() | {"fold": fold.fold} for fold in self.folds],
            **self.metadata,
        }


def _balanced_fold_assignment(
    group_sizes: dict[str, int], n_folds: int, seed: int
) -> dict[str, int]:
    """Assign groups to folds: seeded shuffle, then largest-first into the emptiest fold.

    Pure size-ordered assignment would be deterministic but identical for every seed, which would
    make repetitions meaningless; a pure shuffle would leave folds badly unbalanced when one group
    holds thousands of pairs. Shuffling first and then balancing gives both.
    """
    if n_folds < 2:
        raise SplitError(f"n_folds must be at least 2, got {n_folds}")
    if len(group_sizes) < n_folds:
        raise SplitError(
            f"cannot split {len(group_sizes)} group(s) into {n_folds} folds; "
            "the grouping key is too coarse for this dataset"
        )
    rng = np.random.default_rng(seed)
    groups = sorted(group_sizes)
    rng.shuffle(groups)
    # Stable, seed-dependent order: shuffled order breaks ties among equal-sized groups.
    order = sorted(range(len(groups)), key=lambda i: (-group_sizes[groups[i]], i))
    load = np.zeros(n_folds, dtype=np.int64)
    assignment: dict[str, int] = {}
    for index in order:
        target = int(np.argmin(load))
        assignment[groups[index]] = target
        load[target] += group_sizes[groups[index]]
    return assignment


def _group_sizes(frame: pd.DataFrame, column: str) -> dict[str, int]:
    return {str(k): int(v) for k, v in frame[column].value_counts().items()}


def _fold_of_row(frame: pd.DataFrame, column: str, assignment: dict[str, int]) -> np.ndarray:
    return frame[column].map(assignment).to_numpy(dtype=np.int64)


def _carve_validation(
    frame: pd.DataFrame,
    train_mask: np.ndarray,
    column: str | None,
    n_val_groups_or_frac: float,
    seed: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Split an outer training mask into (train, val) using the same grouping key."""
    train_rows = np.flatnonzero(train_mask)
    if train_rows.size == 0:
        raise SplitError("outer training set is empty; cannot carve a validation set")
    rng = np.random.default_rng(seed)
    if column is None:
        shuffled = rng.permutation(train_rows)
        n_val = max(1, round(shuffled.size * n_val_groups_or_frac))
        return np.sort(shuffled[n_val:]), np.sort(shuffled[:n_val])

    sub = frame.iloc[train_rows]
    groups = sorted(sub[column].unique().tolist())
    if len(groups) < 2:
        raise SplitError(
            f"only {len(groups)} {column} group(s) in the outer training set; "
            "cannot carve a validation set with the same grouping key"
        )
    shuffled = list(rng.permutation(groups))
    n_val_groups = max(1, min(len(groups) - 1, round(len(groups) * n_val_groups_or_frac)))
    val_groups = set(shuffled[:n_val_groups])
    is_val = sub[column].isin(val_groups).to_numpy()
    return np.sort(train_rows[~is_val]), np.sort(train_rows[is_val])


def _carve_validation_cold_both(
    frame: pd.DataFrame, train_pool: np.ndarray, val_fraction: float, seed: int
) -> tuple[np.ndarray, np.ndarray, int]:
    """Carve a cold-both validation set: unseen drugs *and* unseen protein clusters.

    Holding out only drugs would leave the validation proteins in the inner training set, so
    validation would answer the cold-drug question while the test set asks the cold-both one, and
    model selection would optimise for the wrong generalisation regime. As in the outer split, pairs
    cold in exactly one dimension belong to neither side and are discarded.
    """
    rows = np.flatnonzero(train_pool)
    if rows.size == 0:
        raise SplitError("outer training pool is empty; cannot carve a validation set")
    sub = frame.iloc[rows]
    rng = np.random.default_rng(seed)
    held: dict[str, set[str]] = {}
    for column in ("drug_group", "protein_group"):
        groups = sorted(sub[column].unique().tolist())
        if len(groups) < 2:
            raise SplitError(
                f"only {len(groups)} {column} group(s) in the outer training pool; "
                "cannot carve a cold-both validation set"
            )
        shuffled = list(rng.permutation(groups))
        n_held = max(1, min(len(groups) - 1, round(len(groups) * val_fraction)))
        held[column] = set(shuffled[:n_held])

    is_cold_drug = sub["drug_group"].isin(held["drug_group"]).to_numpy()
    is_cold_protein = sub["protein_group"].isin(held["protein_group"]).to_numpy()
    val_mask = is_cold_drug & is_cold_protein
    train_mask = ~is_cold_drug & ~is_cold_protein
    discarded = int(rows.size - val_mask.sum() - train_mask.sum())
    if val_mask.sum() == 0:
        raise SplitError("cold-both validation set is empty; too few groups for this fold")
    return np.sort(rows[train_mask]), np.sort(rows[val_mask]), discarded


def build_split(
    interactions: pd.DataFrame,
    split: str,
    *,
    dataset: str,
    seed: int,
    n_folds: int = 5,
    val_fraction: float = 0.2,
) -> SplitPlan:
    """Build all outer folds for one split design.

    ``interactions`` must already carry the entity columns ``drug_group`` (connectivity),
    ``protein_group`` (MMseqs2 cluster) and ``scaffold``; attach them with
    :func:`attach_entity_columns`.
    """
    if split not in GROUPING_KEY:
        raise SplitError(f"unknown split {split!r}; expected one of {sorted(GROUPING_KEY)}")
    required = set(GROUPING_KEY[split])
    missing = required - set(interactions.columns)
    if missing:
        raise SplitError(f"interactions are missing entity column(s): {sorted(missing)}")

    frame = interactions.reset_index(drop=True)
    n_rows = len(frame)
    folds: list[SplitFold] = []
    metadata: dict[str, object] = {}

    if split == "random_pair":
        rng = np.random.default_rng(seed)
        fold_of = rng.integers(0, n_folds, size=n_rows)
        for fold in range(n_folds):
            test_mask = fold_of == fold
            train, val = _carve_validation(
                frame, ~test_mask, None, val_fraction, seed * 1000 + fold
            )
            folds.append(SplitFold(fold, train, val, np.flatnonzero(test_mask)))

    elif split == "cold_both":
        drug_assign = _balanced_fold_assignment(_group_sizes(frame, "drug_group"), n_folds, seed)
        protein_assign = _balanced_fold_assignment(
            _group_sizes(frame, "protein_group"), n_folds, seed + 1
        )
        drug_fold = _fold_of_row(frame, "drug_group", drug_assign)
        protein_fold = _fold_of_row(frame, "protein_group", protein_assign)
        for fold in range(n_folds):
            test_mask = (drug_fold == fold) & (protein_fold == fold)
            train_pool = (drug_fold != fold) & (protein_fold != fold)
            outer_discarded = int(n_rows - test_mask.sum() - train_pool.sum())
            train, val, inner_discarded = _carve_validation_cold_both(
                frame, train_pool, val_fraction, seed * 1000 + fold
            )
            folds.append(
                SplitFold(
                    fold,
                    train,
                    val,
                    np.flatnonzero(test_mask),
                    n_discarded=outer_discarded + inner_discarded,
                )
            )
        metadata["note"] = (
            "pairs cold in exactly one dimension are discarded; see SplitFold.n_discarded"
        )

    else:
        column = GROUPING_KEY[split][0]
        assignment = _balanced_fold_assignment(_group_sizes(frame, column), n_folds, seed)
        fold_of = _fold_of_row(frame, column, assignment)
        for fold in range(n_folds):
            test_mask = fold_of == fold
            train, val = _carve_validation(
                frame, ~test_mask, column, val_fraction, seed * 1000 + fold
            )
            folds.append(SplitFold(fold, train, val, np.flatnonzero(test_mask)))
        metadata["n_groups"] = int(frame[column].nunique())

    return SplitPlan(
        dataset=dataset,
        split=split,
        seed=seed,
        n_folds=n_folds,
        folds=tuple(folds),
        grouping_key=GROUPING_KEY[split],
        metadata=metadata,
    )


def attach_entity_columns(
    interactions: pd.DataFrame, drugs: pd.DataFrame, proteins: pd.DataFrame
) -> pd.DataFrame:
    """Join the entity grouping keys onto an interaction table.

    ``drug_group`` is molecular connectivity (``inchikey_block1``) and ``protein_group`` is the
    MMseqs2 ``cluster_id``: the strictest feature-level identity available for each side.
    """
    for column, frame in (("inchikey_block1", drugs), ("cluster_id", proteins)):
        if column not in frame.columns:
            raise SplitError(f"entity table is missing {column!r}; run entity resolution first")
    merged = interactions.merge(
        drugs[["drug_id", "inchikey_block1", "scaffold"]], on="drug_id", how="left", validate="m:1"
    ).merge(
        proteins[["protein_id", "sequence_group", "cluster_id"]],
        on="protein_id",
        how="left",
        validate="m:1",
    )
    if merged[["inchikey_block1", "cluster_id"]].isna().any().any():
        raise SplitError("some interactions have no matching entity row")
    return merged.rename(columns={"inchikey_block1": "drug_group", "cluster_id": "protein_group"})


def write_split_plan(plan: SplitPlan, destination: Path) -> Path:
    """Persist a split as JSON: fold membership plus the metadata needed to reproduce it."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    payload = plan.summary() | {
        "fold_indices": [
            {
                "fold": fold.fold,
                "train": fold.train.tolist(),
                "val": fold.val.tolist(),
                "test": fold.test.tolist(),
            }
            for fold in plan.folds
        ]
    }
    destination.write_text(json.dumps(payload, sort_keys=True) + "\n", encoding="utf-8")
    return destination


def build_all_splits(
    interactions: pd.DataFrame,
    *,
    dataset: str,
    seed: int,
    n_folds: int = 5,
    val_fraction: float = 0.2,
    splits: Sequence[str] = SPLIT_NAMES,
) -> dict[str, SplitPlan]:
    """Build every requested split design for one dataset."""
    return {
        name: build_split(
            interactions,
            name,
            dataset=dataset,
            seed=seed,
            n_folds=n_folds,
            val_fraction=val_fraction,
        )
        for name in splits
    }
