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
