"""The Phase 2 pipeline: raw files in, verified entity tables and audited splits out.

One command (``affinitylens data prepare``) takes a dataset from verified raw bytes to split
definitions that have passed their leakage invariants, and writes a manifest tying the outputs to
the inputs: raw digests, entity-resolution parameters, MMseqs2 version, seed and row counts.

Everything written here goes to ``data/processed/`` and is git-ignored and regenerable. The raw tree
is never touched.

The leakage audit is part of the pipeline, not a separate optional step: a split that violates its
own design never reaches disk.
"""

from __future__ import annotations

import json
import platform
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd

from affinitylens import __version__
from affinitylens.data.audit import audit_dataset
from affinitylens.data.chembl import censoring_evidence, load_chembl_activities
from affinitylens.data.entities import drug_entities, entity_summary, protein_entities
from affinitylens.data.leakage import audit_plan, summarise_reports
from affinitylens.data.loaders import load
from affinitylens.data.manifest import verify
from affinitylens.data.splits import (
    SPLIT_NAMES,
    attach_entity_columns,
    build_all_splits,
    write_split_plan,
)

#: Label column per dataset, with its scale.
LABEL_COLUMN = {"davis": "pkd", "kiba": "kiba_score"}

PREPARE_MANIFEST_VERSION = 1


@dataclass(frozen=True, slots=True)
class PreparedDataset:
    """In-memory result of preparation, mirroring what was written to disk."""

    dataset: str
    interactions: pd.DataFrame
    drugs: pd.DataFrame
    proteins: pd.DataFrame
    output_dir: Path
    manifest: dict[str, object]


def prepared_paths(output_dir: Path, dataset: str) -> dict[str, Path]:
    """Canonical output locations for one dataset."""
    root = output_dir / dataset
    return {
        "root": root,
        "interactions": root / "interactions.parquet",
        "drugs": root / "drugs.parquet",
        "proteins": root / "proteins.parquet",
        "splits": root / "splits",
        "leakage": root / "leakage_report.json",
        "manifest": root / "prepare_manifest.json",
    }


def prepare_dataset(
    dataset: str,
    *,
    raw_dir: Path,
    output_dir: Path,
    seed: int,
    n_folds: int = 5,
    val_fraction: float = 0.2,
    min_seq_id: float = 0.4,
    coverage: float = 0.8,
    mmseqs_threads: int = 1,
    splits: tuple[str, ...] = SPLIT_NAMES,
) -> PreparedDataset:
    """Verify, load, resolve entities, build splits, audit leakage and persist the result."""
    if dataset not in LABEL_COLUMN:
        raise ValueError(f"unknown dataset {dataset!r}; expected one of {sorted(LABEL_COLUMN)}")

    raw_checks = verify(raw_dir)
    loaded = load(dataset, raw_dir)

    proteins, clustering = protein_entities(
        loaded.proteins,
        min_seq_id=min_seq_id,
        coverage=coverage,
        threads=mmseqs_threads,
    )
    drugs = drug_entities(loaded.drugs)
    interactions = attach_entity_columns(loaded.interactions, drugs, proteins)

    censoring: dict[str, object] = {"applicable": False}
    if dataset == "davis":
        # ``censored`` is the benchmark's ceiling flag *promoted* to a censoring flag, and only
        # with evidence: ChEMBL's per-measurement relations must show every ceiling entry is a
        # ``>`` record. Without the ChEMBL pages the flag is still written (the primary source
        # states the convention) but the manifest records that it was NOT independently verified.
        interactions["censored"] = interactions["at_assay_ceiling"]
        chembl_dir = raw_dir / "chembl_davis"
        if (chembl_dir / "SHA256SUMS").is_file():
            censoring = {
                "applicable": True,
                **censoring_evidence(interactions, load_chembl_activities(chembl_dir)),
            }
        else:
            censoring = {"applicable": True, "verified": False, "reason": "chembl pages absent"}

    plans = build_all_splits(
        interactions,
        dataset=dataset,
        seed=seed,
        n_folds=n_folds,
        val_fraction=val_fraction,
        splits=splits,
    )

    leakage: dict[str, object] = {}
    for name, plan in plans.items():
        reports = audit_plan(interactions, plan)  # raises if the design is violated
        leakage[name] = {
            "summary": summarise_reports(reports),
            "fold_sizes": [fold.sizes() | {"fold": fold.fold} for fold in plan.folds],
        }

    paths = prepared_paths(output_dir, dataset)
    paths["root"].mkdir(parents=True, exist_ok=True)
    paths["splits"].mkdir(parents=True, exist_ok=True)
    interactions.to_parquet(paths["interactions"], index=False)
    drugs.to_parquet(paths["drugs"], index=False)
    proteins.to_parquet(paths["proteins"], index=False)
    for name, plan in plans.items():
        write_split_plan(plan, paths["splits"] / f"{name}.json")
    paths["leakage"].write_text(json.dumps(leakage, indent=2, sort_keys=True) + "\n", "utf-8")

    manifest: dict[str, object] = {
        "prepare_manifest_version": PREPARE_MANIFEST_VERSION,
        "affinitylens_version": __version__,
        "dataset": dataset,
        "prepared_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "python": platform.python_version(),
        "seed": seed,
        "entity_resolution": clustering.as_metadata(),
        "split_parameters": {
            "n_folds": n_folds,
            "val_fraction": val_fraction,
            "splits": list(splits),
        },
        "raw_inputs": [
            {"file": c.entry.relative_path, "sha256": c.actual_sha256} for c in raw_checks
        ],
        "rows": {
            "interactions": len(interactions),
            "drugs": len(drugs),
            "proteins": len(proteins),
        },
        "entities": entity_summary(drugs, proteins),
        "censoring": censoring,
        "label_column": LABEL_COLUMN[dataset],
        "splits_built": sorted(plans),
    }
    paths["manifest"].write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", "utf-8")

    return PreparedDataset(
        dataset=dataset,
        interactions=interactions,
        drugs=drugs,
        proteins=proteins,
        output_dir=paths["root"],
        manifest=manifest,
    )


def load_prepared(dataset: str, output_dir: Path) -> PreparedDataset:
    """Re-read a prepared dataset from disk, without recomputing anything."""
    paths = prepared_paths(output_dir, dataset)
    if not paths["manifest"].is_file():
        raise FileNotFoundError(
            f"{dataset} is not prepared at {paths['root']}; run `affinitylens data prepare`"
        )
    return PreparedDataset(
        dataset=dataset,
        interactions=pd.read_parquet(paths["interactions"]),
        drugs=pd.read_parquet(paths["drugs"]),
        proteins=pd.read_parquet(paths["proteins"]),
        output_dir=paths["root"],
        manifest=json.loads(paths["manifest"].read_text(encoding="utf-8")),
    )


def load_split(dataset: str, split: str, output_dir: Path) -> dict[str, object]:
    """Read one split definition from disk."""
    path = prepared_paths(output_dir, dataset)["splits"] / f"{split}.json"
    if not path.is_file():
        raise FileNotFoundError(f"split {split!r} not found for {dataset} at {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def dataset_report(prepared: PreparedDataset) -> dict[str, object]:
    """Audit figures for a prepared dataset, reusing the Phase 1 audit."""
    from affinitylens.data.loaders import Dataset

    dataset = Dataset(
        name=prepared.dataset,
        interactions=prepared.interactions,
        drugs=prepared.drugs,
        proteins=prepared.proteins,
        n_possible_pairs=int(len(prepared.drugs) * len(prepared.proteins)),
    )
    return audit_dataset(dataset, LABEL_COLUMN[prepared.dataset])
