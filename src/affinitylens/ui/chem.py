"""Parsed-input summaries shown before a prediction is run."""

from __future__ import annotations

import base64
from collections import Counter

from affinitylens.infer.predict import QueryError

_AA = "ACDEFGHIKLMNPQRSTVWY"


def describe_molecule(smiles: str) -> dict[str, str]:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors

    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles.strip()) if smiles.strip() else None
    if mol is None:
        raise QueryError("RDKit cannot parse this SMILES")
    return {
        "Canonical SMILES": Chem.MolToSmiles(mol),
        "Formula": rdMolDescriptors.CalcMolFormula(mol),
        "Molecular weight": f"{Descriptors.MolWt(mol):.1f} Da",
        "Heavy atoms": str(mol.GetNumHeavyAtoms()),
        "Rings": str(rdMolDescriptors.CalcNumRings(mol)),
        "H-bond donors / acceptors": f"{Lipinski.NumHDonors(mol)} / {Lipinski.NumHAcceptors(mol)}",
        "Crippen logP": f"{Descriptors.MolLogP(mol):.2f}",
    }


def depiction_svg(smiles: str, size: tuple[int, int] = (360, 240)) -> str:
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise QueryError("RDKit cannot parse this SMILES")
    drawer = rdMolDraw2D.MolDraw2DSVG(*size)
    drawer.drawOptions().clearBackground = False
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def svg_data_uri(svg: str) -> str:
    return "data:image/svg+xml;base64," + base64.b64encode(svg.encode()).decode()


def describe_protein(sequence: str) -> dict[str, str]:
    seq = "".join(sequence.split()).upper()
    if not seq:
        raise QueryError("protein sequence is empty")
    counts = Counter(seq)
    top = ", ".join(f"{a} {100 * n / len(seq):.1f} %" for a, n in counts.most_common(4))
    nonstandard = sorted(set(seq) - set(_AA))
    return {
        "Length": f"{len(seq)} residues",
        "Most frequent residues": top,
        "Non-standard letters": ", ".join(nonstandard) if nonstandard else "none",
        "Starts with": seq[:20] + ("..." if len(seq) > 20 else ""),
    }


def nearest_drugs(smiles: str, drugs, k: int = 5):
    """The ``k`` dataset drugs with the highest Morgan Tanimoto similarity to ``smiles``.

    ``drugs`` is the prepared drug table (``drug_id``, ``smiles_canonical``). Similarity is a
    structural fingerprint comparison, not evidence of a shared binding mode.
    """
    import pandas as pd
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    query = Chem.MolFromSmiles(smiles)
    if query is None:
        raise QueryError("RDKit cannot parse this SMILES")
    qfp = gen.GetFingerprint(query)
    sims = []
    for smi in drugs["smiles_canonical"]:
        mol = Chem.MolFromSmiles(smi)
        sims.append(DataStructs.TanimotoSimilarity(qfp, gen.GetFingerprint(mol)) if mol else 0.0)
    out = pd.DataFrame(
        {
            "drug_id": drugs["drug_id"].to_numpy(),
            "similarity": sims,
            "smiles": drugs["smiles_canonical"].to_numpy(),
        }
    )
    return out.sort_values("similarity", ascending=False).head(k).reset_index(drop=True)


def attribution_svg(smiles: str, weights, size: tuple[int, int] = (460, 340)) -> str:
    """2-D depiction with atoms shaded by signed model-attribution weight.

    Teal: removing the substructure lowers the prediction. Amber: removing it raises it.
    Shade strength is relative to the largest absolute weight in this molecule.
    """
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise QueryError("cannot parse SMILES")
    w = np.asarray(weights, dtype=float)
    top = float(np.abs(w).max()) or 1.0
    colours, atoms = {}, []
    for i, v in enumerate(w):
        strength = min(1.0, abs(v) / top)
        if strength < 0.08:
            continue
        base = (0.04, 0.42, 0.42) if v > 0 else (0.80, 0.45, 0.05)
        colours[i] = tuple(1 - strength * 0.75 * (1 - c) for c in base)
        atoms.append(i)
    drawer = rdMolDraw2D.MolDraw2DSVG(*size)
    drawer.drawOptions().useBWAtomPalette()
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol, highlightAtoms=atoms,
                                       highlightAtomColors=colours, highlightBonds=[])  # fmt: skip
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def png_data_uri(smiles: str, size: tuple[int, int] = (180, 130)) -> str:
    """A small PNG depiction as a data URI (table cells render PNG more reliably than SVG)."""
    import io

    from rdkit import Chem
    from rdkit.Chem import Draw

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    buf = io.BytesIO()
    Draw.MolToImage(mol, size=size).save(buf, format="PNG")
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def max_similarity_to_known(smiles: list[str], known: list[str]):
    """Largest Morgan Tanimoto similarity of each SMILES to any molecule in ``known`` (numpy)."""
    import numpy as np
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

    def fps(items):
        out = []
        for s in items:
            m = Chem.MolFromSmiles(s)
            out.append(gen.GetFingerprint(m) if m else None)
        return out

    ref = [f for f in fps(known) if f is not None]
    result = np.full(len(smiles), np.nan)
    for i, f in enumerate(fps(smiles)):
        if f is not None and ref:
            result[i] = max(DataStructs.BulkTanimotoSimilarity(f, ref))
    return result
