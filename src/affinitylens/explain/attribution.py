"""Model attribution by occlusion: which fingerprint bits and sequence segments move a prediction.

These are *model attributions*: how the saved ensemble's output changes when part of its input is
removed. They are not evidence of a binding mechanism, a binding site or causal importance, and
they are not experimental validation. Occlusion is model-agnostic (works for ridge, XGBoost and
neural rows) but not additive: single-part effects do not sum to the full effect.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np

from affinitylens.features.drug import MORGAN_BITS, MORGAN_RADIUS

#: Maps (drug feature matrix, protein feature matrix) to predictions, one per row.
VariantScorer = Callable[[np.ndarray, np.ndarray], np.ndarray]
#: Maps a list of protein sequences to predictions for the fixed drug.
SequenceScorer = Callable[[Sequence[str]], np.ndarray]


@dataclass(frozen=True)
class BitEffect:
    bit: int
    count: float  # raw occurrences of the substructure in the molecule
    delta: float  # prediction(full) - prediction(bit removed)
    environments: tuple[tuple[int, int], ...]  # (centre atom, radius)


def morgan_environments(smiles: str) -> dict[int, list[tuple[int, int]]]:
    """Folded-bit -> [(centre atom, radius)] for the exact fingerprint the models consume."""
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("cannot parse SMILES")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=MORGAN_RADIUS, fpSize=MORGAN_BITS)
    ao = rdFingerprintGenerator.AdditionalOutput()
    ao.AllocateBitInfoMap()
    gen.GetCountFingerprint(mol, additionalOutput=ao)
    return {int(b): [(int(a), int(r)) for a, r in envs] for b, envs in ao.GetBitInfoMap().items()}


def bit_occlusion(
    score: VariantScorer, drug_vec: np.ndarray, protein_vec: np.ndarray, smiles: str
) -> list[BitEffect]:
    """Effect of zeroing each present Morgan bit (the first ``MORGAN_BITS`` drug features)."""
    envs = morgan_environments(smiles)
    bits = sorted(envs)
    if not bits:
        return []
    variants = np.repeat(drug_vec[None, :], len(bits) + 1, axis=0)
    for i, b in enumerate(bits, start=1):
        variants[i, b] = 0.0
    prot = np.repeat(protein_vec[None, :], len(bits) + 1, axis=0)
    pred = score(variants, prot)
    return [
        BitEffect(b, float(np.expm1(drug_vec[b])), float(pred[0] - pred[i]), tuple(envs[b]))
        for i, b in enumerate(bits, start=1)
    ]


def atom_weights(smiles: str, effects: Sequence[BitEffect]) -> np.ndarray:
    """Spread each bit's effect evenly over the atoms of the substructures that carry it."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    w = np.zeros(mol.GetNumAtoms())
    for e in effects:
        members: list[set[int]] = []
        for centre, radius in e.environments:
            atoms = {centre}
            if radius > 0:
                for bond_id in Chem.FindAtomEnvironmentOfRadiusN(mol, radius, centre):
                    bond = mol.GetBondWithIdx(bond_id)
                    atoms |= {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()}
            members.append(atoms)
        share = e.delta / max(1, len(members))  # one share per occurrence
        for atoms in members:
            for a in atoms:
                w[a] += share / len(atoms)
    return w


def window_plan(length: int, window: int, max_windows: int) -> list[tuple[int, int]]:
    """Non-skipping windows (start, stop) covering the sequence, at most ``max_windows`` of them."""
    if length <= 0:
        raise ValueError("empty sequence")
    window = max(1, min(window, length))
    while True:  # widen the window until the half-overlapping plan fits the cap
        stride = max(1, window // 2)
        starts = list(range(0, max(1, length - window + 1), stride))
        if starts[-1] + window < length:
            starts.append(length - window)
        if len(starts) <= max_windows or window >= length:
            break
        window += max(1, window // 4)
    return [(s, min(length, s + window)) for s in starts]


def residue_occlusion(
    score: SequenceScorer, sequence: str, *, window: int = 15, max_windows: int = 120
) -> tuple[np.ndarray, float, list[tuple[int, int]]]:
    """Per-residue effect of deleting each overlapping segment.

    Returns ``(per_residue, base_prediction, windows)``. ``per_residue[i]`` is the mean over the
    windows covering residue ``i`` of ``prediction(full) - prediction(segment deleted)``; positive
    means removing that region lowers the predicted affinity.
    """
    plan = window_plan(len(sequence), window, max_windows)
    variants = [sequence] + [sequence[:s] + sequence[e:] for s, e in plan]
    pred = np.asarray(score(variants), dtype=float)
    deltas = pred[0] - pred[1:]
    total = np.zeros(len(sequence))
    count = np.zeros(len(sequence))
    for (s, e), d in zip(plan, deltas, strict=True):
        total[s:e] += d
        count[s:e] += 1
    return total / np.maximum(count, 1), float(pred[0]), plan
