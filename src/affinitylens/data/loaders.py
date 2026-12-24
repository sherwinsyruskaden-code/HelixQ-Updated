"""Readers that turn the raw matrices into tidy long-format tables.

Design rules, all of which exist to keep later phases honest:

* **Original identifiers are preserved verbatim.** Davis protein keys keep their mutation and
  phosphorylation annotations (``ABL1(T315I)p``); KIBA keeps ChEMBL and UniProt accessions. No
  key is normalised, deduplicated or renamed here.
* **Original label values are preserved.** Davis keeps ``kd_nm`` exactly as published; ``pkd`` is
  added as a derived column, not a replacement.
* **Nothing is imputed, dropped or merged.** Unmeasured KIBA pairs are simply absent from the long
  table, and the count of absent pairs is reported rather than filled in.
* **Row and column order comes from the JSON key order**, which is how the upstream matrices are
  indexed. The loaders assert that the matrix shape matches the number of identifiers, so a
  mismatch fails loudly instead of silently shifting every label by one.

The ``at_assay_ceiling`` flag on Davis is deliberately named for what it *measures* (the value sits
at the assay's reporting limit), not for what it is believed to *mean* (right-censored
non-binding). See ``docs/DATA_AUDIT.md`` for the evidence separating those two statements.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from affinitylens.data.sources import DAVIS_AFFINITY, KIBA_AFFINITY

#: Kd (nM) at which the Davis panel stops reporting a numeric value.
DAVIS_CEILING_KD_NM = 10_000.0

#: pKd corresponding to :data:`DAVIS_CEILING_KD_NM`, i.e. -log10(1e4 / 1e9).
DAVIS_CEILING_PKD = 5.0


class RawDataFormatError(RuntimeError):
    """A raw file does not have the structure the loader requires."""


@dataclass(frozen=True, slots=True)
class Dataset:
    """One benchmark dataset in long form, with its entity tables."""

    name: str
    interactions: pd.DataFrame
    drugs: pd.DataFrame
    proteins: pd.DataFrame
    n_possible_pairs: int
    """Rows x columns of the source matrix, i.e. pairs that *could* have been measured."""

    @property
    def n_observed_pairs(self) -> int:
        return len(self.interactions)

    @property
    def n_unmeasured_pairs(self) -> int:
        return self.n_possible_pairs - self.n_observed_pairs


def pkd_from_kd_nm(kd_nm: pd.Series[float] | np.ndarray) -> np.ndarray:
    """Convert Kd in nanomolar to pKd, as defined by Davis et al. (2011): -log10(Kd / 1e9)."""
    return -np.log10(np.asarray(kd_nm, dtype=float) / 1e9)


def _load_json_mapping(path: Path) -> dict[str, str]:
    with path.open(encoding="utf-8") as fh:
        mapping = json.load(fh)
    if not isinstance(mapping, dict):
        raise RawDataFormatError(
            f"{path.name}: expected a JSON object, got {type(mapping).__name__}"
        )
    return mapping


def _read_matrix(path: Path, separator: str | None) -> np.ndarray:
    rows: list[list[float]] = []
    with path.open(encoding="utf-8") as fh:
        for lineno, raw_line in enumerate(fh, start=1):
            line = raw_line.replace("\r", "").strip()
            if not line:
                continue
            fields = line.split(separator) if separator else line.split()
            try:
                rows.append([float(value) for value in fields])
            except ValueError as exc:  # pragma: no cover - guards a corrupt download
                raise RawDataFormatError(f"{path.name}:{lineno}: non-numeric field") from exc
    if not rows:
        raise RawDataFormatError(f"{path.name}: no data rows")
    widths = {len(row) for row in rows}
    if len(widths) != 1:
        raise RawDataFormatError(f"{path.name}: ragged matrix, row widths {sorted(widths)}")
    return np.array(rows, dtype=float)


def _entity_frame(
    canonical: dict[str, str], isomeric: dict[str, str], id_column: str
) -> pd.DataFrame:
    if list(canonical) != list(isomeric):
        raise RawDataFormatError("canonical and isomeric ligand files list different identifiers")
    return pd.DataFrame(
        {
            id_column: list(canonical),
            "smiles_canonical": list(canonical.values()),
            "smiles_isomeric": [isomeric[key] for key in canonical],
        }
    )


def _check_shape(matrix: np.ndarray, n_drugs: int, n_proteins: int, dataset: str) -> None:
    if matrix.shape != (n_drugs, n_proteins):
        raise RawDataFormatError(
            f"{dataset}: matrix shape {matrix.shape} does not match "
            f"{n_drugs} drugs x {n_proteins} proteins"
        )


def load_davis(raw_dir: Path) -> Dataset:
    """Load Davis as a long table of Kd measurements.

    Davis is a complete matrix: every drug-protein pair carries a value, so the long table has
    exactly rows x columns entries and ``n_unmeasured_pairs`` is zero. A missing value would be a
    format error, not a modelling decision, so it is reported as such.
    """
    root = raw_dir / "davis"
    canonical = _load_json_mapping(root / "ligands_can.txt")
    isomeric = _load_json_mapping(root / "ligands_iso.txt")
    proteins = _load_json_mapping(root / "proteins.txt")
    matrix = _read_matrix(root / DAVIS_AFFINITY, separator=None)
    _check_shape(matrix, len(canonical), len(proteins), "davis")

    drug_ids = list(canonical)
    protein_ids = list(proteins)
    n_missing = int(np.isnan(matrix).sum())
    if n_missing:
        raise RawDataFormatError(
            f"davis: expected a complete matrix, found {n_missing} missing entries"
        )

    drug_index, protein_index = np.meshgrid(
        np.arange(len(drug_ids)), np.arange(len(protein_ids)), indexing="ij"
    )
    kd = matrix.ravel()
    interactions = pd.DataFrame(
        {
            "drug_id": [drug_ids[i] for i in drug_index.ravel()],
            "protein_id": [protein_ids[j] for j in protein_index.ravel()],
            "kd_nm": kd,
            "pkd": pkd_from_kd_nm(kd),
        }
    )
    interactions["at_assay_ceiling"] = interactions["kd_nm"] == DAVIS_CEILING_KD_NM

    return Dataset(
        name="davis",
        interactions=interactions,
        drugs=_entity_frame(canonical, isomeric, "drug_id"),
        proteins=pd.DataFrame(
            {"protein_id": protein_ids, "sequence": [proteins[k] for k in protein_ids]}
        ),
        n_possible_pairs=matrix.size,
    )


def load_kiba(raw_dir: Path) -> Dataset:
    """Load KIBA as a long table of the measured pairs only.

    KIBA is sparse: unmeasured pairs are ``nan`` in the matrix and are **omitted** from the long
    table rather than imputed. ``n_unmeasured_pairs`` records how many were omitted.
    """
    root = raw_dir / "kiba"
    canonical = _load_json_mapping(root / "ligands_can.txt")
    isomeric = _load_json_mapping(root / "ligands_iso.txt")
    proteins = _load_json_mapping(root / "proteins.txt")
    matrix = _read_matrix(root / KIBA_AFFINITY, separator="\t")
    _check_shape(matrix, len(canonical), len(proteins), "kiba")

    drug_ids = list(canonical)
    protein_ids = list(proteins)
    observed = np.argwhere(~np.isnan(matrix))
    interactions = pd.DataFrame(
        {
            "drug_id": [drug_ids[i] for i, _ in observed],
            "protein_id": [protein_ids[j] for _, j in observed],
            "kiba_score": [float(matrix[i, j]) for i, j in observed],
        }
    )

    return Dataset(
        name="kiba",
        interactions=interactions,
        drugs=_entity_frame(canonical, isomeric, "drug_id"),
        proteins=pd.DataFrame(
            {"protein_id": protein_ids, "sequence": [proteins[k] for k in protein_ids]}
        ),
        n_possible_pairs=matrix.size,
    )


LOADERS = {"davis": load_davis, "kiba": load_kiba}


def load(dataset: str, raw_dir: Path) -> Dataset:
    """Load one dataset by name."""
    try:
        loader = LOADERS[dataset]
    except KeyError:
        raise ValueError(
            f"unknown dataset {dataset!r}; expected one of {sorted(LOADERS)}"
        ) from None
    return loader(raw_dir)
