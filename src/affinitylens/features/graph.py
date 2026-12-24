"""RDKit molecular graphs as dense tensors for a plain-PyTorch message-passing network."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from rdkit import Chem

_ELEMENTS = (6, 7, 8, 9, 15, 16, 17, 35, 53)  # C N O F P S Cl Br I; everything else -> "other"
_HYBRID = (
    Chem.HybridizationType.SP,
    Chem.HybridizationType.SP2,
    Chem.HybridizationType.SP3,
)
ATOM_DIM = len(_ELEMENTS) + 1 + 6 + 5 + 3 + 1 + 1 + 1  # = 27


def _atom_features(atom: Chem.Atom) -> list[float]:
    z = atom.GetAtomicNum()
    onehot = [float(z == e) for e in _ELEMENTS] + [float(z not in _ELEMENTS)]
    degree = [float(atom.GetDegree() == d) for d in range(6)]
    hydrogens = [float(atom.GetTotalNumHs() == h) for h in range(5)]
    hybrid = [float(atom.GetHybridization() == h) for h in _HYBRID]
    return [
        *onehot,
        *degree,
        *hydrogens,
        *hybrid,
        float(atom.GetFormalCharge()),
        float(atom.GetIsAromatic()),
        float(atom.IsInRing()),
    ]


@dataclass(frozen=True, slots=True)
class MolGraphs:
    """All molecules concatenated: node features, directed edges, and each node's molecule index."""

    x: np.ndarray  # (n_nodes, ATOM_DIM) float32
    edge_src: np.ndarray  # (n_edges,) int64, both directions of every bond
    edge_dst: np.ndarray
    node_mol: np.ndarray  # (n_nodes,) int64
    n_mols: int


def build_graphs(smiles: Sequence[str]) -> MolGraphs:
    xs: list[np.ndarray] = []
    src: list[int] = []
    dst: list[int] = []
    node_mol: list[int] = []
    offset = 0
    for i, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None or mol.GetNumAtoms() == 0:
            raise ValueError(f"cannot build a graph for SMILES {smi!r}")
        xs.append(np.array([_atom_features(a) for a in mol.GetAtoms()], dtype=np.float32))
        for bond in mol.GetBonds():
            a, b = bond.GetBeginAtomIdx() + offset, bond.GetEndAtomIdx() + offset
            src += [a, b]
            dst += [b, a]
        node_mol += [i] * mol.GetNumAtoms()
        offset += mol.GetNumAtoms()
    return MolGraphs(
        np.vstack(xs),
        np.array(src, dtype=np.int64),
        np.array(dst, dtype=np.int64),
        np.array(node_mol, dtype=np.int64),
        len(smiles),
    )
