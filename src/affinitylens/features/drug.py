"""Drug featurisers: Morgan count fingerprints and RDKit 2-D descriptors.

Both are deterministic functions of the SMILES alone. A molecule RDKit cannot parse yields an
all-zero row rather than being dropped, so row alignment with the entity table is never broken.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

MORGAN_RADIUS = 2
MORGAN_BITS = 1024


def morgan_counts(
    smiles: Sequence[str], radius: int = MORGAN_RADIUS, n_bits: int = MORGAN_BITS
) -> np.ndarray:
    """Folded Morgan (ECFP-like) *count* fingerprints, ``log1p``-compressed, ``float32``."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator

    RDLogger.DisableLog("rdApp.*")
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
    out = np.zeros((len(smiles), n_bits), dtype=np.float32)
    for row, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        out[row] = np.log1p(generator.GetCountFingerprintAsNumPy(mol).astype(np.float32))
    return out


def descriptor_names() -> list[str]:
    from rdkit.Chem import Descriptors

    return [name for name, _ in Descriptors.descList]


def rdkit_descriptors(smiles: Sequence[str]) -> np.ndarray:
    """All RDKit 2-D descriptors as ``float32``; non-finite values become 0 and are clipped.

    Clipping to +-1e6 keeps a handful of pathological values (e.g. ``Ipc``) from dominating a
    linear model; tree models are unaffected.
    """
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors

    RDLogger.DisableLog("rdApp.*")
    functions = [function for _, function in Descriptors.descList]
    out = np.zeros((len(smiles), len(functions)), dtype=np.float64)
    for row, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        for column, function in enumerate(functions):
            try:
                out[row, column] = function(mol)
            except Exception:
                out[row, column] = 0.0
    out[~np.isfinite(out)] = 0.0
    return np.clip(out, -1e6, 1e6).astype(np.float32)
