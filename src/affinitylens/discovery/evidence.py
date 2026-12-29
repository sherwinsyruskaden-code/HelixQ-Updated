"""Measured evidence for a target: download, curate and store ChEMBL activities (cached)."""

from __future__ import annotations

import json
from collections.abc import Callable
from typing import Any

import pandas as pd

from affinitylens.discovery import chembl, curate
from affinitylens.discovery.sources import ROOT
from affinitylens.discovery.targets import Target

DATA = ROOT / "data" / "processed" / "targets"


def available(target: Target) -> bool:
    return (DATA / f"{target.key}.parquet").exists()


def build(
    target: Target, say: Callable[[str], None] | None = None
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Fetch and curate the measured data for ``target`` (needs ``target.chembl_target``)."""
    note = say or (lambda msg: None)
    if not target.chembl_target:
        raise ValueError("this target has no ChEMBL target id, so no measured data can be loaded")
    DATA.mkdir(parents=True, exist_ok=True)
    note("Choosing the best-covered measurement type")
    std_type, counts = chembl.best_type(target.chembl_target)
    note(f"Downloading {counts[std_type]} {std_type} records (the ChEMBL service is slow)")
    records = chembl.fetch_activities(target.chembl_target, std_type)
    note("Standardising structures and merging duplicates")
    df, report = curate.curate(
        records, std_type, include=target.assay_include, exclude=target.assay_exclude
    )
    report |= {
        "target": target.key,
        "chembl_target": target.chembl_target,
        "measurement": std_type,
        "type_counts": counts,
        "source": "ChEMBL (CC BY-SA 3.0), biochemical assays, exact nM values with pChEMBL",
    }
    df.to_parquet(DATA / f"{target.key}.parquet")
    (DATA / f"{target.key}.report.json").write_text(json.dumps(report, indent=1))
    return df, report
