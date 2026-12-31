"""Measured evidence for a target: download, curate, describe and store ChEMBL activities.

Every dataset is stored with a provenance report: what was asked, when, what came back, what was
removed and why, the endpoint definition and a hash of the final table. A refresh never destroys a
previous dataset: the old files move to ``<key>.history/`` first, and the new table replaces the
current one only after it has been written completely.
"""

from __future__ import annotations

import json
import os
import shutil
from collections.abc import Callable
from datetime import UTC, datetime
from typing import Any

import pandas as pd

from affinitylens.discovery import chembl, curate, eligibility
from affinitylens.discovery.sources import ROOT
from affinitylens.discovery.targets import Target

DATA = ROOT / "data" / "processed" / "targets"
RAW_FIELDS = (
    "activity_id", "molecule_chembl_id", "canonical_smiles", "standard_type", "standard_relation",
    "standard_value", "standard_units", "pchembl_value", "assay_chembl_id", "assay_type",
    "assay_description", "document_chembl_id", "target_chembl_id", "target_organism",
    "data_validity_comment", "potential_duplicate",
)  # fmt: skip
ENDPOINT = {
    "IC50": "half-maximal inhibitory concentration, binding assays",
    "Ki": "inhibition constant, binding assays",
    "Kd": "dissociation constant, binding assays",
}


def available(target: Target) -> bool:
    return (DATA / f"{target.key}.parquet").exists()


def dataset_hash(df: pd.DataFrame) -> str:
    """The same hash the model provenance stores, so a model can be matched to its dataset."""
    from affinitylens.discovery import targetmodel

    return targetmodel.data_hash(df)


def _atomic(path, write: Callable[[Any], None]) -> None:
    tmp = path.with_name(path.name + ".tmp")
    write(tmp)
    os.replace(tmp, path)


def _archive(key: str) -> None:
    """Keep the previous dataset, if any, so a refresh can be undone."""
    old = [DATA / f"{key}.parquet", DATA / f"{key}.report.json", DATA / f"{key}.raw.parquet"]
    if not old[0].exists():
        return
    rep = {}
    if old[1].exists():
        rep = json.loads(old[1].read_text())
    stamp = rep.get("retrieved_at") or datetime.now(UTC).isoformat(timespec="seconds")
    stamp = stamp.replace(":", "").replace("-", "")[:15]
    dest = DATA / f"{key}.history" / f"{stamp}-{(rep.get('dataset_sha256') or 'unknown')[:8]}"
    dest.mkdir(parents=True, exist_ok=True)
    for f in old:
        if f.exists():
            shutil.copy2(f, dest / f.name)


def build(
    target: Target, say: Callable[[str], None] | None = None, *, refresh: bool = False
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Fetch and curate the measured data for ``target`` (needs ``target.chembl_target``)."""
    note = say or (lambda msg: None)
    if not target.chembl_target:
        raise ValueError("this target has no ChEMBL target id, so no measured data can be loaded")
    if available(target) and not refresh:
        return (
            pd.read_parquet(DATA / f"{target.key}.parquet"),
            json.loads((DATA / f"{target.key}.report.json").read_text()),
        )
    DATA.mkdir(parents=True, exist_ok=True)
    started = datetime.now(UTC).isoformat(timespec="seconds")
    note("Counting the measured binding records for each endpoint")
    std_type, counts = chembl.best_type(target.chembl_target)
    if counts[std_type] == 0:
        raise ValueError(
            f"ChEMBL has no exact binding measurements (IC50, Ki or Kd in nM with pChEMBL) for "
            f"{target.chembl_target}."
        )
    note(f"Downloading {counts[std_type]} {std_type} records (the ChEMBL service is slow)")
    records = chembl.fetch_activities(target.chembl_target, std_type)
    note("Reading which assays ChEMBL assigns to this target with high confidence")
    good = chembl.confident_assays(target.chembl_target)
    note("Standardising structures, converting units and merging duplicates")
    df, report = curate.curate(
        records, std_type, include=target.assay_include, exclude=target.assay_exclude,
        confident_assays=good, organism=target.organism,
    )  # fmt: skip
    if df.empty:
        raise ValueError(
            "No measurements remained after filtering: " + json.dumps({
                k: v for k, v in report.items() if k.startswith("excluded_") and v
            })
        )  # fmt: skip
    q = eligibility.quality(df, report)
    elig = eligibility.assess(q, std_type)
    docs = sorted({r.get("document_chembl_id") for r in records if r.get("document_chembl_id")})
    report |= {
        "target": target.key,
        "accession": target.accession,
        "borrowed_from": (target.identification or {}).get("reference_accession"),
        "chembl_target": target.chembl_target,
        "measurement": std_type,
        "endpoint_definition": (
            f"pActivity = -log10({std_type} in mol/L) = 9 - log10(value in nM); {ENDPOINT[std_type]}; "
            "exact ('=') values only; replicate measurements of one compound are summarised by "
            "their median"
        ),
        "type_counts": counts,
        "source": "ChEMBL (CC BY-SA 3.0), biochemical assays, exact nM values with pChEMBL",
        "retrieved_at": started,
        "chembl_release": chembl.chembl_release(),
        "query": {
            "target_chembl_id": target.chembl_target,
            "standard_type": std_type,
            "standard_relation": "=",
            "standard_units": "nM",
            "pchembl_value": "not null",
            "assay_type": "B (binding)",
            "min_assay_confidence": chembl.MIN_ASSAY_CONFIDENCE,
            "organism": target.organism,
        },
        "records_raw": len(records),
        "records_retained": int(df.n_measurements.sum()),
        "filtering": [
            "binding assays only (assay type B); functional assays are not mixed in",
            f"one endpoint per target: {std_type} (the type with the most exact records)",
            f"assays with ChEMBL confidence score >= {chembl.MIN_ASSAY_CONFIDENCE} only",
            "records with a data-validity comment or flagged potential duplicate removed",
            "stated nM value must reproduce the pChEMBL value (-log10 conversion check)",
            "structures standardised (largest fragment, neutralised); invalid SMILES removed",
            "replicates of one compound merged by median; spread between replicates kept",
        ],
        "documents": len(docs),
        "document_ids_sample": docs[:20],
        "dataset_sha256": dataset_hash(df),
        "quality": q,
        "eligibility": elig,
    }
    raw = pd.DataFrame([{f: r.get(f) for f in RAW_FIELDS} for r in records])
    _archive(target.key)
    _atomic(DATA / f"{target.key}.raw.parquet", lambda p: raw.to_parquet(p))
    _atomic(DATA / f"{target.key}.parquet", lambda p: df.to_parquet(p))
    _atomic(
        DATA / f"{target.key}.report.json",
        lambda p: p.write_text(json.dumps(report, indent=1, default=str)),
    )
    return df, report
