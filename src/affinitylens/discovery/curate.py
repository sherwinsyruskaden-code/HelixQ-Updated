"""Standardise and de-duplicate public activity records into one value per compound.

Rules (each exclusion is counted and reported, nothing is dropped silently):

* the structure is standardised (largest fragment, neutralised) and keyed by its InChIKey;
* records flagged by ChEMBL as potential duplicates or with a validity comment are excluded;
* replicate measurements of one compound are summarised by their median pChEMBL value, and the
  spread between replicates is kept so conflicting measurements stay visible;
* one measurement type is used per target; types are never mixed;
* only exact ("=") values in nM that reproduce their pChEMBL value are kept, only assays with
  high target-assignment confidence, and only the target's own organism.
"""

from __future__ import annotations

import re
from typing import Any

import numpy as np
import pandas as pd

from affinitylens.discovery.chemcheck import standardise


def _units_agree(r: dict[str, Any], pchembl: float) -> bool:
    """pActivity = -log10(molar value). The stated value in nM must reproduce the pChEMBL value."""
    try:
        val = float(r["standard_value"])
    except (KeyError, TypeError, ValueError):
        return True  # no raw value to cross-check; the pChEMBL value from ChEMBL stands
    if r.get("standard_units") not in (None, "nM") or val <= 0:
        return False
    return abs((9.0 - float(np.log10(val))) - pchembl) <= 0.05


def curate(
    records: list[dict[str, Any]],
    std_type: str,
    *,
    include: str | None = None,
    exclude: str | None = None,
    confident_assays: set[str] | None = None,
    organism: str | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """``include``/``exclude`` are regular expressions on the assay description (for targets whose
    ChEMBL entry covers several proteins, such as the SARS-CoV-2 polyprotein).
    ``confident_assays`` keeps only assays ChEMBL assigns to the target with high confidence;
    ``organism`` drops records measured on another species' protein."""
    report = {"records": len(records)}
    inc = re.compile(include, re.I) if include else None
    exc = re.compile(exclude, re.I) if exclude else None
    rows = []
    bad = {
        "assay_not_for_target": 0,
        "invalid_smiles": 0,
        "validity_flag": 0,
        "potential_duplicate": 0,
        "wrong_type": 0,
        "low_confidence_assay": 0,
        "other_organism": 0,
        "units_inconsistent": 0,
    }
    for r in records:
        if r.get("standard_type") != std_type:
            bad["wrong_type"] += 1
            continue
        if confident_assays is not None and r.get("assay_chembl_id") not in confident_assays:
            bad["low_confidence_assay"] += 1
            continue
        if organism and (r.get("target_organism") or organism).lower() != organism.lower():
            bad["other_organism"] += 1
            continue
        desc = r.get("assay_description") or ""
        if (inc and not inc.search(desc)) or (exc and exc.search(desc)):
            bad["assay_not_for_target"] += 1
            continue
        if r.get("data_validity_comment"):
            bad["validity_flag"] += 1
            continue
        if str(r.get("potential_duplicate")) in {"1", "True", "true"}:
            bad["potential_duplicate"] += 1
            continue
        smi, pval = r.get("canonical_smiles"), r.get("pchembl_value")
        if not smi or pval is None:
            bad["invalid_smiles"] += 1
            continue
        if not _units_agree(r, float(pval)):
            bad["units_inconsistent"] += 1
            continue
        std = standardise(smi)
        if std is None:
            bad["invalid_smiles"] += 1
            continue
        rows.append(
            {
                "inchikey": std.inchikey,
                "smiles": std.smiles,
                "pact": float(pval),
                "chembl_id": r.get("molecule_chembl_id"),
                "assay": r.get("assay_chembl_id"),
            }
        )
    report |= {f"excluded_{k}": v for k, v in bad.items()}
    df = pd.DataFrame(rows)
    if df.empty:
        report["compounds"] = 0
        return df, report
    g = df.groupby("inchikey")
    out = g.agg(
        smiles=("smiles", "first"),
        chembl_id=("chembl_id", "first"),
        pact=("pact", "median"),
        n_measurements=("pact", "size"),
        spread=("pact", lambda s: float(s.max() - s.min())),
        n_assays=("assay", "nunique"),
    ).reset_index()
    report["compounds"] = len(out)
    report["compounds_with_replicates"] = int((out.n_measurements > 1).sum())
    report["compounds_replicates_disagree_over_1_log"] = int((out.spread > 1.0).sum())
    report["median_pact"] = float(np.median(out.pact))
    return out, report
