"""Data-quality audit: the measurements that back every claim in ``docs/DATA_AUDIT.md``.

This module computes facts. It draws no conclusions, applies no threshold, and repairs nothing.
In particular it does **not** decide that a value is censored, does not merge duplicate entities,
and does not reconcile conflicting measurements: it quantifies them so the decision is explicit
and reviewable.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from affinitylens.data.loaders import DAVIS_CEILING_KD_NM, Dataset


@dataclass(frozen=True, slots=True)
class DuplicateGroups:
    """Identifiers that collapse onto the same feature value (structure or sequence)."""

    n_identifiers: int
    n_distinct_values: int
    n_groups_with_multiple_ids: int
    n_identifiers_in_such_groups: int
    largest_group_size: int
    examples: list[list[str]] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        return {
            "n_identifiers": self.n_identifiers,
            "n_distinct_values": self.n_distinct_values,
            "n_groups_with_multiple_ids": self.n_groups_with_multiple_ids,
            "n_identifiers_in_such_groups": self.n_identifiers_in_such_groups,
            "largest_group_size": self.largest_group_size,
            "examples": self.examples,
        }


def duplicate_groups(
    frame: pd.DataFrame, id_column: str, value_column: str, n_examples: int = 3
) -> DuplicateGroups:
    """Group identifiers by an identical feature value (canonical SMILES, or sequence)."""
    groups: dict[str, list[str]] = defaultdict(list)
    for identifier, value in zip(frame[id_column], frame[value_column], strict=True):
        groups[value].append(identifier)
    multi = [ids for ids in groups.values() if len(ids) > 1]
    multi.sort(key=len, reverse=True)
    return DuplicateGroups(
        n_identifiers=len(frame),
        n_distinct_values=len(groups),
        n_groups_with_multiple_ids=len(multi),
        n_identifiers_in_such_groups=sum(len(ids) for ids in multi),
        largest_group_size=max((len(ids) for ids in multi), default=0),
        examples=[sorted(ids) for ids in multi[:n_examples]],
    )


def label_distribution(values: pd.Series[float]) -> dict[str, Any]:
    """Summary statistics of a label column, including the mass at its extremes."""
    array = np.asarray(values, dtype=float)
    minimum = float(array.min())
    maximum = float(array.max())
    quantiles = np.quantile(array, [0.01, 0.25, 0.5, 0.75, 0.99])
    return {
        "n": int(array.size),
        "min": minimum,
        "max": maximum,
        "mean": float(array.mean()),
        "std": float(array.std(ddof=1)) if array.size > 1 else 0.0,
        "quantiles": {
            "p01": float(quantiles[0]),
            "p25": float(quantiles[1]),
            "p50": float(quantiles[2]),
            "p75": float(quantiles[3]),
            "p99": float(quantiles[4]),
        },
        "n_distinct": int(np.unique(array).size),
        "n_at_min": int((array == minimum).sum()),
        "n_at_max": int((array == maximum).sum()),
    }


def ceiling_evidence(
    kd_nm: pd.Series[float], ceiling: float = DAVIS_CEILING_KD_NM
) -> dict[str, Any]:
    """Quantify the point mass at the reporting ceiling and its discontinuity with the interior.

    The comparison that matters is the count exactly *at* the ceiling against the count in the
    decade just below it. A measurement process produces a smooth density; a reporting convention
    produces a spike. This function reports both numbers and their ratio, and asserts nothing.
    """
    array = np.asarray(kd_nm, dtype=float)
    at_ceiling = int((array == ceiling).sum())
    below = {
        "(0.5x, 1.0x) of ceiling": int(((array > ceiling * 0.5) & (array < ceiling)).sum()),
        "(0.9x, 1.0x) of ceiling": int(((array > ceiling * 0.9) & (array < ceiling)).sum()),
    }
    just_below = below["(0.9x, 1.0x) of ceiling"]
    return {
        "ceiling_kd_nm": ceiling,
        "n_total": int(array.size),
        "n_at_ceiling": at_ceiling,
        "fraction_at_ceiling": at_ceiling / array.size if array.size else 0.0,
        "n_above_ceiling": int((array > ceiling).sum()),
        "n_below_ceiling_bands": below,
        "ratio_at_ceiling_to_decade_below": (at_ceiling / just_below) if just_below else None,
    }


def threshold_counts(values: pd.Series[float], thresholds: dict[str, float]) -> dict[str, Any]:
    """Count observations at or above each named threshold.

    Thresholds are inputs to be justified by the caller, never defaults chosen here. Counting is
    not endorsing: a count says how many points fall on each side, not that the cut is meaningful.
    """
    array = np.asarray(values, dtype=float)
    return {
        name: {
            "threshold": value,
            "n_at_or_above": int((array >= value).sum()),
            "fraction_at_or_above": float((array >= value).mean()) if array.size else 0.0,
        }
        for name, value in thresholds.items()
    }


def measurement_conflicts(
    dataset: Dataset, label_column: str, entity: str, tolerance: float = 0.0
) -> dict[str, Any]:
    """How far labels disagree between identifiers that share a structure or sequence.

    For every group of identifiers with an identical feature value, and every partner they share,
    this reports the spread of the labels. A non-zero spread means a model using that feature
    cannot separate the pair: the same input carries two different targets. That is an irreducible
    error floor, and it is also a leakage hazard if the group straddles a split.
    """
    if entity == "drug":
        frame, id_column, value_column, partner = (
            dataset.drugs,
            "drug_id",
            "smiles_canonical",
            "protein_id",
        )
    elif entity == "protein":
        frame, id_column, value_column, partner = (
            dataset.proteins,
            "protein_id",
            "sequence",
            "drug_id",
        )
    else:  # pragma: no cover - guarded by the caller
        raise ValueError(f"entity must be 'drug' or 'protein', not {entity!r}")

    value_of = dict(zip(frame[id_column], frame[value_column], strict=True))
    merged = dataset.interactions.copy()
    merged["_group"] = merged[id_column].map(value_of)

    grouped = merged.groupby(["_group", partner], observed=True)[label_column]
    sizes = grouped.size()
    multi = sizes[sizes > 1]
    if multi.empty:
        return {
            "entity": entity,
            "n_shared_cells": 0,
            "n_conflicting_cells": 0,
            "max_abs_difference": 0.0,
            "mean_abs_difference": 0.0,
        }
    spreads = (grouped.max() - grouped.min()).loc[multi.index]
    conflicting = spreads[spreads > tolerance]
    return {
        "entity": entity,
        "n_shared_cells": len(multi),
        "n_conflicting_cells": len(conflicting),
        "fraction_conflicting": float(len(conflicting) / len(multi)),
        "max_abs_difference": float(spreads.max()),
        "mean_abs_difference": float(spreads.mean()),
        "mean_abs_difference_among_conflicting": (
            float(conflicting.mean()) if len(conflicting) else 0.0
        ),
    }


def audit_dataset(dataset: Dataset, label_column: str) -> dict[str, Any]:
    """Full audit of one dataset. Pure measurement; no interpretation."""
    interactions = dataset.interactions
    report: dict[str, Any] = {
        "dataset": dataset.name,
        "label_column": label_column,
        "dimensions": {
            "n_drugs": len(dataset.drugs),
            "n_proteins": len(dataset.proteins),
            "n_possible_pairs": dataset.n_possible_pairs,
            "n_observed_pairs": dataset.n_observed_pairs,
            "n_unmeasured_pairs": dataset.n_unmeasured_pairs,
            "matrix_density": dataset.n_observed_pairs / dataset.n_possible_pairs,
        },
        "integrity": {
            "n_null_labels": int(interactions[label_column].isna().sum()),
            "n_duplicate_pair_rows": int(
                interactions.duplicated(subset=["drug_id", "protein_id"]).sum()
            ),
            "n_null_smiles": int(dataset.drugs["smiles_canonical"].isna().sum()),
            "n_empty_sequences": int((dataset.proteins["sequence"].str.len() == 0).sum()),
        },
        "labels": label_distribution(interactions[label_column]),
        "duplicate_drug_structures": duplicate_groups(
            dataset.drugs, "drug_id", "smiles_canonical"
        ).as_dict(),
        "duplicate_protein_sequences": duplicate_groups(
            dataset.proteins, "protein_id", "sequence"
        ).as_dict(),
        "conflicts": {
            "by_drug_structure": measurement_conflicts(dataset, label_column, "drug"),
            "by_protein_sequence": measurement_conflicts(dataset, label_column, "protein"),
        },
    }
    if "kd_nm" in interactions:
        report["ceiling"] = ceiling_evidence(interactions["kd_nm"])
        report["labels_kd_nm"] = label_distribution(interactions["kd_nm"])
    return report
