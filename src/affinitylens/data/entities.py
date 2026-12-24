"""Entity resolution: what counts as "the same drug" and "the same protein".

Phase 1 established that identifiers lie. 442 Davis protein identifiers carry 379 distinct
sequences, and 2,111 KIBA drug identifiers carry 2,068 distinct structures, with the duplicates
disagreeing on up to 4.75 pKd units. A split keyed on an identifier therefore leaks: the same
feature vector appears on both sides under two names.

This module computes the grouping keys that splits must actually use. Each key answers a different
notion of sameness, and the split invariant table in ``docs/METHODOLOGY.md`` says which key each
split type must hold disjoint.

Protein keys
------------
``sequence_group``
    Exact sequence identity. Two identifiers with byte-identical sequences are indistinguishable to
    every sequence-based model, so they are one entity.
``cluster_id``
    MMseqs2 cluster at a configured identity and coverage. Homologous kinases share binding-site
    chemistry; holding out a protein whose close homologue is in training measures memorisation of
    a family, not generalisation to an unseen target.

Drug keys
---------
``inchikey``
    The full InChIKey: distinguishes stereoisomers.
``inchikey_block1``
    The first InChIKey block, which encodes molecular connectivity only. Stereoisomers share it, so
    this is the key that stops a stereochemical variant straddling a split.
``scaffold``
    Bemis-Murcko scaffold, written **without stereochemistry** so that stereoisomers (which share
    a connectivity block) always share a scaffold group. **Acyclic molecules have no scaffold** and
    are given a singleton group
    each (``ACYCLIC:<inchikey_block1>``) rather than being silently pooled into one giant "empty
    scaffold" group, which would be a leakage hole in the other direction.

Every function here is deterministic and depends only on its inputs: no randomness, no ordering by
hash, no reliance on dict iteration order beyond the input's own order.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

#: Marker prefix for molecules that have no ring system and therefore no Murcko scaffold.
ACYCLIC_SCAFFOLD_PREFIX = "ACYCLIC:"

#: Marker for a structure RDKit could not parse. Such rows are kept and reported, never dropped.
UNPARSEABLE = "UNPARSEABLE"


class EntityResolutionError(RuntimeError):
    """Entity resolution could not be completed (e.g. MMseqs2 is unavailable or failed)."""


@dataclass(frozen=True, slots=True)
class ClusteringResult:
    """Outcome of clustering protein sequences."""

    representative_of: Mapping[str, str]
    """Maps each input sequence id to its cluster representative id."""

    n_clusters: int
    min_seq_id: float
    coverage: float
    coverage_mode: int
    mmseqs_version: str

    def as_metadata(self) -> dict[str, object]:
        return {
            "n_clusters": self.n_clusters,
            "min_seq_id": self.min_seq_id,
            "coverage": self.coverage,
            "coverage_mode": self.coverage_mode,
            "mmseqs_version": self.mmseqs_version,
        }


def sequence_groups(proteins: pd.DataFrame) -> pd.Series:
    """Map each ``protein_id`` to a stable id for its exact sequence.

    The representative is the lexicographically smallest identifier carrying that sequence, so the
    grouping is independent of row order and reproducible across runs.
    """
    by_sequence: dict[str, list[str]] = {}
    for protein_id, sequence in zip(proteins["protein_id"], proteins["sequence"], strict=True):
        by_sequence.setdefault(sequence, []).append(protein_id)
    representative = {protein_id: min(ids) for ids in by_sequence.values() for protein_id in ids}
    return pd.Series(
        [representative[pid] for pid in proteins["protein_id"]],
        index=proteins.index,
        name="sequence_group",
    )


def write_fasta(destination: Path, records: Iterable[tuple[str, str]]) -> int:
    """Write a FASTA file; returns the number of records written."""
    count = 0
    with destination.open("w", encoding="utf-8") as fh:
        for identifier, sequence in records:
            fh.write(f">{identifier}\n")
            for start in range(0, len(sequence), 60):
                fh.write(sequence[start : start + 60] + "\n")
            count += 1
    return count


def mmseqs_version(executable: str = "mmseqs") -> str:
    """Version string of the MMseqs2 binary, for the run manifest."""
    binary = shutil.which(executable)
    if binary is None:
        raise EntityResolutionError(f"{executable!r} is not on PATH; see docs/ENVIRONMENT.md")
    result = subprocess.run([binary, "version"], capture_output=True, text=True, check=False)
    if result.returncode != 0:
        raise EntityResolutionError(f"`{executable} version` failed: {result.stderr.strip()}")
    return result.stdout.strip()


def cluster_sequences(
    proteins: pd.DataFrame,
    *,
    min_seq_id: float,
    coverage: float,
    coverage_mode: int = 0,
    threads: int = 1,
    executable: str = "mmseqs",
    work_dir: Path | None = None,
) -> ClusteringResult:
    """Cluster protein sequences with MMseqs2 ``easy-cluster``.

    Only **distinct sequences** are clustered; identifiers sharing a sequence inherit the cluster of
    that sequence. Clustering is run single-threaded by default because MMseqs2's parallel path can
    reorder cluster representatives, and a split definition must be byte-reproducible.
    """
    binary = shutil.which(executable)
    if binary is None:
        raise EntityResolutionError(f"{executable!r} is not on PATH; see docs/ENVIRONMENT.md")
    version = mmseqs_version(executable)

    groups = sequence_groups(proteins)
    sequence_of: dict[str, str] = {}
    for group, sequence in zip(groups, proteins["sequence"], strict=True):
        sequence_of.setdefault(group, sequence)

    with tempfile.TemporaryDirectory(dir=work_dir) as tmp:
        tmp_path = Path(tmp)
        fasta = tmp_path / "input.fasta"
        write_fasta(fasta, sorted(sequence_of.items()))
        prefix = tmp_path / "clustered"
        command = [
            binary, "easy-cluster", str(fasta), str(prefix), str(tmp_path / "work"),
            "--min-seq-id", str(min_seq_id),
            "-c", str(coverage),
            "--cov-mode", str(coverage_mode),
            "--threads", str(threads),
            "-v", "1",
        ]  # fmt: skip
        result = subprocess.run(command, capture_output=True, text=True, check=False)
        if result.returncode != 0:
            raise EntityResolutionError(
                f"mmseqs easy-cluster failed (exit {result.returncode}): "
                f"{result.stderr.strip()[:500]}"
            )
        tsv = prefix.with_name(prefix.name + "_cluster.tsv")
        if not tsv.is_file():
            raise EntityResolutionError(f"mmseqs produced no cluster table at {tsv}")
        cluster_of_sequence: dict[str, str] = {}
        for line in tsv.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            representative, member = line.split("\t")[:2]
            cluster_of_sequence[member] = representative

    missing = set(sequence_of) - set(cluster_of_sequence)
    if missing:
        raise EntityResolutionError(
            f"mmseqs did not assign {len(missing)} sequence(s) to a cluster, "
            f"e.g. {sorted(missing)[:3]}"
        )

    representative_of = {
        protein_id: cluster_of_sequence[group]
        for protein_id, group in zip(proteins["protein_id"], groups, strict=True)
    }
    return ClusteringResult(
        representative_of=representative_of,
        n_clusters=len(set(cluster_of_sequence.values())),
        min_seq_id=min_seq_id,
        coverage=coverage,
        coverage_mode=coverage_mode,
        mmseqs_version=version,
    )


def protein_entities(
    proteins: pd.DataFrame,
    *,
    min_seq_id: float,
    coverage: float,
    threads: int = 1,
    executable: str = "mmseqs",
) -> tuple[pd.DataFrame, ClusteringResult]:
    """Protein entity table: identifier, sequence group and MMseqs2 cluster."""
    clustering = cluster_sequences(
        proteins,
        min_seq_id=min_seq_id,
        coverage=coverage,
        threads=threads,
        executable=executable,
    )
    table = proteins.copy()
    table["sequence_group"] = sequence_groups(proteins).to_numpy()
    table["cluster_id"] = [clustering.representative_of[pid] for pid in proteins["protein_id"]]
    table["sequence_length"] = table["sequence"].str.len()
    return table, clustering


def drug_entities(drugs: pd.DataFrame, smiles_column: str = "smiles_canonical") -> pd.DataFrame:
    """Drug entity table: InChIKey, connectivity block and Murcko scaffold.

    RDKit is imported lazily so that importing this module does not require the chemistry stack.
    Molecules RDKit cannot parse are marked :data:`UNPARSEABLE` and kept, so the count is visible
    rather than silently reducing the dataset.
    """
    from rdkit import Chem, RDLogger
    from rdkit.Chem.Scaffolds import MurckoScaffold

    RDLogger.DisableLog("rdApp.*")  # parse failures are reported in the table, not on stderr

    inchikeys: list[str] = []
    blocks: list[str] = []
    scaffolds: list[str] = []
    n_rings: list[int] = []

    for smiles in drugs[smiles_column]:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            inchikeys.append(UNPARSEABLE)
            blocks.append(UNPARSEABLE)
            scaffolds.append(UNPARSEABLE)
            n_rings.append(-1)
            continue
        key = Chem.MolToInchiKey(mol)
        block = key.split("-")[0] if key else UNPARSEABLE
        inchikeys.append(key or UNPARSEABLE)
        blocks.append(block)
        ring_count = mol.GetRingInfo().NumRings()
        n_rings.append(ring_count)
        if ring_count == 0:
            # No ring system means no Bemis-Murcko scaffold. One singleton group per molecule,
            # never a shared "empty scaffold" bucket.
            scaffolds.append(f"{ACYCLIC_SCAFFOLD_PREFIX}{block}")
            continue
        scaffold_mol = MurckoScaffold.GetScaffoldForMol(mol)
        # Stereo-free: enantiomers share a connectivity block, so they must share a scaffold group
        # too, or a scaffold split could place them on opposite sides.
        scaffold_smiles = (
            Chem.MolToSmiles(scaffold_mol, isomericSmiles=False) if scaffold_mol is not None else ""
        )
        scaffolds.append(scaffold_smiles or f"{ACYCLIC_SCAFFOLD_PREFIX}{block}")

    table = drugs.copy()
    table["inchikey"] = inchikeys
    table["inchikey_block1"] = blocks
    table["scaffold"] = scaffolds
    table["n_rings"] = n_rings
    table["is_acyclic"] = table["scaffold"].str.startswith(ACYCLIC_SCAFFOLD_PREFIX)
    return table


def entity_summary(drugs: pd.DataFrame, proteins: pd.DataFrame) -> dict[str, object]:
    """Counts that describe how far identifiers collapse onto entities."""
    return {
        "drugs": {
            "n_identifiers": len(drugs),
            "n_distinct_smiles": int(drugs["smiles_canonical"].nunique()),
            "n_distinct_inchikey": int(drugs["inchikey"].nunique()),
            "n_distinct_connectivity": int(drugs["inchikey_block1"].nunique()),
            "n_distinct_scaffolds": int(drugs["scaffold"].nunique()),
            "n_acyclic": int(drugs["is_acyclic"].sum()),
            "n_unparseable": int((drugs["inchikey"] == UNPARSEABLE).sum()),
            "n_connectivity_groups_with_stereoisomers": int(
                (drugs.groupby("inchikey_block1")["inchikey"].nunique() > 1).sum()
            ),
        },
        "proteins": {
            "n_identifiers": len(proteins),
            "n_sequence_groups": int(proteins["sequence_group"].nunique()),
            "n_clusters": int(proteins["cluster_id"].nunique()),
            "sequence_length_min": int(proteins["sequence_length"].min()),
            "sequence_length_max": int(proteins["sequence_length"].max()),
            "sequence_length_median": float(proteins["sequence_length"].median()),
        },
    }
