"""Protein sequence featurisers: amino-acid composition, dipeptide composition and length.

These are alignment-free and depend only on the sequence. Two identifiers sharing a sequence get
identical features, which is exactly why Phase 2 splits on sequence clusters.
"""

from __future__ import annotations

from collections.abc import Sequence
from itertools import pairwise

import numpy as np

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
_INDEX = {aa: i for i, aa in enumerate(AMINO_ACIDS)}


def aac(sequence: str) -> np.ndarray:
    """Frequency of each of the 20 standard amino acids (non-standard residues are ignored)."""
    counts = np.zeros(20, dtype=np.float32)
    for residue in sequence:
        index = _INDEX.get(residue)
        if index is not None:
            counts[index] += 1.0
    total = counts.sum()
    return counts / total if total else counts


def dpc(sequence: str) -> np.ndarray:
    """Frequency of each of the 400 ordered dipeptides."""
    counts = np.zeros(400, dtype=np.float32)
    for first, second in pairwise(sequence):
        i, j = _INDEX.get(first), _INDEX.get(second)
        if i is not None and j is not None:
            counts[i * 20 + j] += 1.0
    total = counts.sum()
    return counts / total if total else counts


def sequence_features(sequences: Sequence[str]) -> np.ndarray:
    """``[AAC (20) | DPC (400) | log1p(length) (1)]`` per sequence, ``float32``."""
    out = np.zeros((len(sequences), 421), dtype=np.float32)
    for row, sequence in enumerate(sequences):
        out[row, :20] = aac(sequence)
        out[row, 20:420] = dpc(sequence)
        out[row, 420] = np.log1p(len(sequence))
    return out
