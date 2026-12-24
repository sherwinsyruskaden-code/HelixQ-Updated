"""Entity feature matrices with content-addressed caching, and pair-matrix assembly.

Features are computed once per *entity* (68 or 2,111 drugs; 442 or 229 proteins), never per pair,
and cached under ``data/processed/features/<dataset>/``. The cache key hashes the entity inputs and
the featuriser parameters, so a changed SMILES, sequence or setting can never serve stale features.
Pair matrices are assembled on demand by indexing, so the 118,254-pair KIBA matrix is never stored.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from affinitylens.features import drug as drug_features
from affinitylens.features import protein as protein_features

DRUG_FEATURES = ("morgan", "descriptors")
PROTEIN_FEATURES = ("aac_dpc", "esm2_35m", "esm2_150m")


def _key(kind: str, payload: list[str], params: dict[str, object]) -> str:
    digest = hashlib.sha256()
    digest.update(json.dumps({"kind": kind, "params": params}, sort_keys=True).encode())
    for item in payload:
        digest.update(b"\x00" + item.encode("utf-8"))
    return digest.hexdigest()[:20]


def _cached(cache_dir: Path, kind: str, payload: list[str], params, compute) -> np.ndarray:
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / f"{kind}-{_key(kind, payload, params)}.npy"
    if path.is_file():
        return np.load(path)
    matrix = compute()
    tmp = path.with_suffix(".tmp.npy")
    np.save(tmp, matrix)
    tmp.replace(path)
    return matrix


def drug_matrix(drugs: pd.DataFrame, kind: str, cache_dir: Path) -> np.ndarray:
    """One row per drug, in the row order of ``drugs``."""
    smiles = drugs["smiles_canonical"].tolist()
    if kind == "morgan":
        params = {"radius": drug_features.MORGAN_RADIUS, "bits": drug_features.MORGAN_BITS}
        return _cached(cache_dir, kind, smiles, params, lambda: drug_features.morgan_counts(smiles))
    if kind == "descriptors":
        return _cached(cache_dir, kind, smiles, {}, lambda: drug_features.rdkit_descriptors(smiles))
    raise ValueError(f"unknown drug features {kind!r}; expected one of {DRUG_FEATURES}")


def protein_matrix(proteins: pd.DataFrame, kind: str, cache_dir: Path) -> np.ndarray:
    """One row per protein, in the row order of ``proteins``."""
    sequences = proteins["sequence"].tolist()
    if kind == "aac_dpc":
        return _cached(
            cache_dir, kind, sequences, {}, lambda: protein_features.sequence_features(sequences)
        )
    if kind in ("esm2_35m", "esm2_150m"):
        from affinitylens.features import esm

        spec = esm.SPECS[kind]
        params = {
            "revision": spec.revision,
            "window": esm.MAX_RESIDUES,
            "stride": esm.STRIDE,
            "pool": "mean-overlap-averaged",
        }
        return _cached(
            cache_dir, kind, sequences, params, lambda: esm.esm2_embeddings(sequences, spec)
        )
    raise ValueError(f"unknown protein features {kind!r}; expected one of {PROTEIN_FEATURES}")


class PairFeatures:
    """Assembles ``[drug features | protein features]`` rows for arbitrary interaction rows."""

    def __init__(
        self,
        interactions: pd.DataFrame,
        drug_ids: list[str],
        protein_ids: list[str],
        drug_blocks: list[np.ndarray],
        protein_blocks: list[np.ndarray],
    ) -> None:
        drug_index = {d: i for i, d in enumerate(drug_ids)}
        protein_index = {p: i for i, p in enumerate(protein_ids)}
        self._drug_row = interactions["drug_id"].map(drug_index).to_numpy(dtype=np.int64)
        self._protein_row = interactions["protein_id"].map(protein_index).to_numpy(dtype=np.int64)
        self._drug = np.hstack(drug_blocks) if drug_blocks else np.zeros((len(drug_ids), 0), "f4")
        self._protein = (
            np.hstack(protein_blocks) if protein_blocks else np.zeros((len(protein_ids), 0), "f4")
        )

    @property
    def n_features(self) -> int:
        return int(self._drug.shape[1] + self._protein.shape[1])

    def drug_entity(self, indices: np.ndarray) -> np.ndarray:
        """Index of each interaction row's drug in the entity table (``drugs`` row order)."""
        return self._drug_row[indices]

    def protein_block(self, indices: np.ndarray) -> np.ndarray:
        return self._protein[self._protein_row[indices]].astype(np.float32, copy=False)

    @property
    def n_drug_features(self) -> int:
        return int(self._drug.shape[1])

    def rows(self, indices: np.ndarray) -> np.ndarray:
        """Dense ``float32`` matrix for the given interaction-row indices."""
        return np.hstack(
            [self._drug[self._drug_row[indices]], self._protein[self._protein_row[indices]]]
        ).astype(np.float32, copy=False)


def build_pair_features(
    interactions: pd.DataFrame,
    drugs: pd.DataFrame,
    proteins: pd.DataFrame,
    *,
    drug_kinds: tuple[str, ...],
    protein_kinds: tuple[str, ...],
    cache_dir: Path,
) -> PairFeatures:
    return PairFeatures(
        interactions,
        drugs["drug_id"].tolist(),
        proteins["protein_id"].tolist(),
        [drug_matrix(drugs, kind, cache_dir) for kind in drug_kinds],
        [protein_matrix(proteins, kind, cache_dir) for kind in protein_kinds],
    )
