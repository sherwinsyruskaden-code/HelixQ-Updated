"""Structure validation, standardisation, descriptors and documented feasibility checks.

What these checks are *not*: a drug-likeness or synthetic-accessibility score does not show that a
compound is safe, effective or manufacturable. They remove structures that are clearly invalid or
carry well-documented problems and they flag the rest. Every rejection carries a reason.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

from rdkit import Chem, RDLogger
from rdkit.Chem import QED, Crippen, Descriptors, Lipinski, RDConfig, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

ALLOWED_ELEMENTS = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}  # H C N O F P S Cl Br I

# Every threshold, with the reason it was chosen. Shown in the app's Methods text.
RULES: dict[str, dict[str, Any]] = {
    "heavy_atoms": {
        "min": 8,
        "max": 70,
        "why": "Below 8 heavy atoms a molecule is a fragment, above 70 it is outside the size of "
        "small-molecule drugs and of the training compounds' descriptor range.",
    },
    "sa_score_max": {
        "value": 6.0,
        "why": "Synthetic accessibility score (Ertl and Schuffenhauer 2009; 1 easy to 10 hard). "
        "Values above 6 are conventionally treated as difficult. It is a fragment-frequency "
        "estimate, not a route to the compound.",
    },
    "pains": {
        "why": "PAINS substructures (Baell and Holloway 2010) are assay-interference motifs; "
        "compounds with them are excluded as unreliable leads.",
    },
    "brenk": {
        "why": "Brenk filters flag reactive or unstable groups. They are warnings and lower the "
        "ranking score; they do not reject, because some are acceptable in real drugs.",
    },
    "lipinski": {
        "why": "Rule of five violations are reported as a warning only: many protease and "
        "kinase inhibitors lie outside it.",
    },
    "elements": {
        "why": "Only H, C, N, O, F, P, S, Cl, Br, I are supported; the descriptors and the "
        "fingerprints were not built for metals or exotic elements.",
    },
}


@dataclass(frozen=True)
class Standardised:
    smiles: str
    inchikey: str
    mol: Chem.Mol


def standardise(smiles: str) -> Standardised | None:
    """Parse, keep the largest fragment, neutralise, return canonical SMILES and InChIKey."""
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    try:
        mol = Chem.MolFromSmiles(smiles.strip())
        if mol is None or mol.GetNumAtoms() == 0:
            return None
        mol = rdMolStandardize.Cleanup(mol)
        mol = rdMolStandardize.LargestFragmentChooser().choose(mol)
        mol = rdMolStandardize.Uncharger().uncharge(mol)
        Chem.SanitizeMol(mol)
        key = Chem.MolToInchiKey(mol)
        if not key:
            return None
        return Standardised(Chem.MolToSmiles(mol), key, mol)
    except (ValueError, RuntimeError):
        return None


def connectivity_block(inchikey: str) -> str:
    """First InChIKey block: the skeleton, shared by stereoisomers and isotopologues."""
    return inchikey.split("-")[0]


@lru_cache(maxsize=1)
def _sascorer():
    path = f"{RDConfig.RDContribDir}/SA_Score"
    if path not in sys.path:
        sys.path.append(path)
    import sascorer  # type: ignore[import-not-found]

    return sascorer


@lru_cache(maxsize=1)
def _catalog(name: str) -> FilterCatalog:
    p = FilterCatalogParams()
    p.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, name))
    return FilterCatalog(p)


def descriptors(mol: Chem.Mol) -> dict[str, float]:
    return {
        "mol_weight": Descriptors.MolWt(mol),
        "logp": Crippen.MolLogP(mol),
        "hbd": float(Lipinski.NumHDonors(mol)),
        "hba": float(Lipinski.NumHAcceptors(mol)),
        "tpsa": rdMolDescriptors.CalcTPSA(mol),
        "rot_bonds": float(Lipinski.NumRotatableBonds(mol)),
        "rings": float(rdMolDescriptors.CalcNumRings(mol)),
        "heavy_atoms": float(mol.GetNumHeavyAtoms()),
        "fsp3": rdMolDescriptors.CalcFractionCSP3(mol),
        "qed": float(QED.qed(mol)),
    }


def assess(smiles: str) -> dict[str, Any]:
    """Validity, descriptors, feasibility status with reasons and warnings for one SMILES."""
    out: dict[str, Any] = {
        "input_smiles": smiles,
        "valid": False,
        "feasibility": "failed",
        "fail_reasons": [],
        "warnings": [],
    }
    std = standardise(smiles)
    if std is None:
        out["fail_reasons"].append("invalid structure: RDKit cannot parse or sanitise it")
        return out
    mol = std.mol
    out |= {"valid": True, "smiles": std.smiles, "inchikey": std.inchikey}
    d = descriptors(mol)
    out |= d
    fails: list[str] = out["fail_reasons"]
    warns: list[str] = out["warnings"]

    elems = {a.GetAtomicNum() for a in mol.GetAtoms()}
    if not elems <= ALLOWED_ELEMENTS:
        names = sorted(
            Chem.GetPeriodicTable().GetElementSymbol(z) for z in elems - ALLOWED_ELEMENTS
        )
        fails.append(f"unsupported element(s): {', '.join(names)}")
    n = int(d["heavy_atoms"])
    lo, hi = RULES["heavy_atoms"]["min"], RULES["heavy_atoms"]["max"]
    if not lo <= n <= hi:
        fails.append(f"size outside {lo}-{hi} heavy atoms ({n})")
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        fails.append("radical atoms present")

    try:
        sa = float(_sascorer().calculateScore(mol))
        out["sa_score"] = sa
        if sa > RULES["sa_score_max"]["value"]:
            fails.append(f"hard to synthesise (SA score {sa:.1f} > 6)")
    except (ValueError, RuntimeError, KeyError):
        out["sa_score"] = None
        out["feasibility"] = "insufficient_evidence"
        warns.append("synthetic accessibility could not be computed")

    pains = [e.GetDescription() for e in _catalog("PAINS").GetMatches(mol)]
    if pains:
        fails.append("PAINS alert: " + ", ".join(sorted(set(pains))))
    brenk = sorted({e.GetDescription() for e in _catalog("BRENK").GetMatches(mol)})
    if brenk:
        warns.append("reactive/unstable group: " + ", ".join(brenk))
    violations = sum([d["mol_weight"] > 500, d["logp"] > 5, d["hbd"] > 5, d["hba"] > 10])
    if violations >= 2:
        warns.append(f"breaks {violations} of Lipinski's four rules")
    out["n_warnings"] = len(brenk) + (1 if violations >= 2 else 0)
    if fails:
        out["feasibility"] = "failed"
    elif out["feasibility"] != "insufficient_evidence":
        out["feasibility"] = "passed"
    return out
