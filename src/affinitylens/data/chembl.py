"""Reconcile the Davis benchmark file with the original per-measurement ChEMBL records.

The benchmark stores every non-binder as Kd = 10,000 nM, so a censored value and a genuine
measurement at 10,000 nM are indistinguishable *in that file*. ChEMBL document CHEMBL1908390 holds
the same 31,824 measurements with a relation per value (``=`` or ``>``). This module decides, from
evidence, which benchmark entries are censored.

Matching is **by value, not by name.** Davis drugs are PubChem CIDs and ChEMBL molecules are ChEMBL
ids, and the kinase naming conventions differ, so identifier mapping would itself be an unverified
assumption. Instead each Davis drug's full 442-value vector is compared, as a sorted multiset, with
each ChEMBL molecule's 442 values. Two drugs sharing a multiset is overwhelmingly unlikely for
continuous measurements, and ambiguity is detected and reported rather than resolved silently.

The censoring conclusion needs no protein mapping. Within one drug, if every ``>`` record sits at
10,000 nM and no ``=`` record does, then the number of benchmark entries at 10,000 nM equals the
number of censored records, and every such entry is censored by counting alone.
"""

from __future__ import annotations

import collections
import glob
import json
from pathlib import Path
from typing import Any

import pandas as pd

CEILING_KD_NM = 10_000.0
CHEMBL_DAVIS_DOCUMENT = "CHEMBL1908390"


class ChemblFormatError(RuntimeError):
    """The ChEMBL pages do not have the structure this module requires."""


def load_chembl_activities(directory: Path) -> pd.DataFrame:
    """Read the raw ChEMBL pages into one table (one row per measurement)."""
    pages = sorted(glob.glob(str(directory / "page_*.json")))
    if not pages:
        raise FileNotFoundError(f"no ChEMBL pages under {directory}; run fetch_chembl_davis.sh")
    rows: list[dict[str, Any]] = []
    for page in pages:
        with open(page, encoding="utf-8") as fh:
            payload = json.load(fh)
        for activity in payload["activities"]:
            if activity.get("document_chembl_id") != CHEMBL_DAVIS_DOCUMENT:
                raise ChemblFormatError(f"{page}: unexpected document in a Davis page")
            rows.append(
                {
                    "activity_id": activity["activity_id"],
                    "molecule_chembl_id": activity["molecule_chembl_id"],
                    "molecule_name": activity.get("molecule_pref_name"),
                    "assay_description": activity.get("assay_description"),
                    "assay_variant_mutation": activity.get("assay_variant_mutation"),
                    "standard_type": activity["standard_type"],
                    "standard_relation": activity["standard_relation"],
                    "standard_value": float(activity["standard_value"]),
                }
            )
    table = pd.DataFrame(rows)
    if set(table["standard_type"]) != {"Kd"}:
        raise ChemblFormatError(f"expected only Kd records, found {set(table['standard_type'])}")
    if not set(table["standard_relation"]) <= {"=", ">"}:
        raise ChemblFormatError(f"unexpected relations: {set(table['standard_relation'])}")
    return table


def _signature(values: pd.Series) -> tuple[float, ...]:
    return tuple(sorted(round(float(v), 6) for v in values))


def match_drugs_by_values(
    davis_interactions: pd.DataFrame, chembl: pd.DataFrame
) -> dict[str, list[str]]:
    """Map each Davis ``drug_id`` to the ChEMBL molecules with an identical value multiset."""
    by_signature: dict[tuple[float, ...], list[str]] = collections.defaultdict(list)
    for molecule, group in chembl.groupby("molecule_chembl_id", sort=True):
        by_signature[_signature(group["standard_value"])].append(str(molecule))
    return {
        str(drug_id): by_signature.get(_signature(group["kd_nm"]), [])
        for drug_id, group in davis_interactions.groupby("drug_id", sort=False)
    }


def censoring_evidence(davis_interactions: pd.DataFrame, chembl: pd.DataFrame) -> dict[str, Any]:
    """Quantify how the benchmark's ceiling entries relate to ChEMBL's censored records.

    ``verified`` is true only when every benchmark drug matched exactly one ChEMBL molecule and the
    counting argument in the module docstring holds for every drug.
    """
    matches = match_drugs_by_values(davis_interactions, chembl)
    unique = {drug: ids[0] for drug, ids in matches.items() if len(ids) == 1}
    ambiguous = sorted(drug for drug, ids in matches.items() if len(ids) > 1)
    unmatched = sorted(drug for drug, ids in matches.items() if not ids)

    n_ceiling = n_censored = n_exact_at_ceiling = 0
    n_drugs_equal = 0
    for drug, molecule in unique.items():
        records = chembl[chembl["molecule_chembl_id"] == molecule]
        at_ceiling = int(
            (
                davis_interactions.loc[davis_interactions["drug_id"] == drug, "kd_nm"]
                == CEILING_KD_NM
            ).sum()
        )
        censored = int((records["standard_relation"] == ">").sum())
        exact_at_ceiling = int(
            (
                (records["standard_relation"] == "=") & (records["standard_value"] == CEILING_KD_NM)
            ).sum()
        )
        n_ceiling += at_ceiling
        n_censored += censored
        n_exact_at_ceiling += exact_at_ceiling
        n_drugs_equal += int(at_ceiling == censored)

    censored_values = chembl.loc[chembl["standard_relation"] == ">", "standard_value"]
    matched_molecules = set(unique.values())
    dropped = chembl[~chembl["molecule_chembl_id"].isin(matched_molecules)]
    kept = chembl[chembl["molecule_chembl_id"].isin(matched_molecules)]

    def censored_fraction(frame: pd.DataFrame) -> float | None:
        return float((frame["standard_relation"] == ">").mean()) if len(frame) else None

    verified = (
        not ambiguous
        and not unmatched
        and n_exact_at_ceiling == 0
        and n_drugs_equal == len(unique)
        and set(censored_values) <= {CEILING_KD_NM}
    )
    return {
        "verified": bool(verified),
        "n_chembl_activities": len(chembl),
        "n_chembl_censored_gt": int((chembl["standard_relation"] == ">").sum()),
        "n_chembl_exact_eq": int((chembl["standard_relation"] == "=").sum()),
        "censored_threshold_values_nm": sorted({float(v) for v in censored_values}),
        "n_benchmark_drugs": len(matches),
        "n_drugs_matched_uniquely_by_values": len(unique),
        "n_drugs_ambiguous": len(ambiguous),
        "n_drugs_unmatched": len(unmatched),
        "n_benchmark_entries_at_ceiling": n_ceiling,
        "n_matched_chembl_censored": n_censored,
        "n_chembl_exact_measurements_at_ceiling": n_exact_at_ceiling,
        "n_drugs_where_ceiling_count_equals_censored_count": n_drugs_equal,
        "dropped_compounds": sorted(set(dropped["molecule_chembl_id"])),
        "dropped_compound_names": sorted(
            {str(n) for n in dropped["molecule_name"].dropna().unique()}
        ),
        "censored_fraction_retained_compounds": censored_fraction(kept),
        "censored_fraction_dropped_compounds": censored_fraction(dropped),
    }
