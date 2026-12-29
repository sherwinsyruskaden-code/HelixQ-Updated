"""Candidate generation: fragment recombination and medicinal-chemistry analogues of known actives.

What this is, plainly: the generators start from compounds *already measured as active against the
chosen target* and (1) recombine their BRICS fragments (Degen et al. 2008, retrosynthetically
motivated bond cuts) and (2) apply small, named analogue transformations (halogen swap, methyl or
methoxy scan, ring-nitrogen scan, N-methylation). Nothing is a trained generative model, and
nothing here shows that a product is active: scoring comes later. Every output row carries its
provenance (method, parents, seed, settings, software versions).
"""

from __future__ import annotations

import itertools
import random
import time
from typing import Any

import pandas as pd
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import BRICS, AllChem

from affinitylens.discovery.chemcheck import standardise

RDLogger.DisableLog("rdApp.*")
VERSION = "1"
MAX_HEAVY = 55

# (name, reaction SMARTS). Each is applied once per matching site.
TRANSFORMS: list[tuple[str, str]] = [
    ("aromatic H to F", "[cH:1]>>[c:1]F"),
    ("aromatic H to Cl", "[cH:1]>>[c:1]Cl"),
    ("aromatic H to methyl", "[cH:1]>>[c:1][CH3]"),
    ("aromatic H to methoxy", "[cH:1]>>[c:1]O[CH3]"),
    ("F to Cl", "[c:1]F>>[c:1]Cl"),
    ("Cl to F", "[c:1]Cl>>[c:1]F"),
    ("Cl to methyl", "[c:1]Cl>>[c:1][CH3]"),
    ("Br to Cl", "[c:1]Br>>[c:1]Cl"),
    ("methyl to ethyl", "[CH3:1][c:2]>>[CH2:1]([CH3])[c:2]"),
    ("phenol OH to methoxy", "[OH:1][c:2]>>[O:1]([CH3])[c:2]"),
    ("methoxy to OH", "[CH3][O:1][c:2]>>[OH:1][c:2]"),
    ("ring CH to N", "[cH:1]>>[n:1]"),
    ("N-methylation", "[NX3;H1;!$(N-[a]):1]>>[N:1][CH3]"),
]
_RXNS = [(n, AllChem.ReactionFromSmarts(s)) for n, s in TRANSFORMS]


def _versions() -> str:
    return f"affinitylens.generate v{VERSION}; RDKit {rdkit.__version__}"


def analogues(actives: pd.DataFrame, *, top: int, seed: int) -> list[dict[str, Any]]:
    """Single-step analogues of the ``top`` most potent actives."""
    parents = actives.sort_values("pact", ascending=False).head(top)
    out = []
    for _, row in parents.iterrows():
        mol = Chem.MolFromSmiles(row.smiles)
        if mol is None:
            continue
        for name, rxn in _RXNS:
            seen = set()
            for prods in rxn.RunReactants((mol,)):
                p = prods[0]
                try:
                    Chem.SanitizeMol(p)
                except (ValueError, RuntimeError):
                    continue
                smi = Chem.MolToSmiles(p)
                if smi in seen or p.GetNumHeavyAtoms() > MAX_HEAVY:
                    continue
                seen.add(smi)
                out.append(
                    {
                        "smiles": smi,
                        "method": f"analogue: {name}",
                        "parents": [row.chembl_id],
                        "seed": seed,
                        "settings": {"transform": name, "parent_rank_pool": top},
                    }
                )
    return out


def brics_products(
    actives: pd.DataFrame, *, top: int, n_fragments: int, limit: int, seed: int, seconds: float = 60
) -> list[dict[str, Any]]:
    """Recombine BRICS fragments drawn from the most potent actives."""
    rng = random.Random(seed)
    parents = actives.sort_values("pact", ascending=False).head(top)
    frags: set[str] = set()
    for smi in parents.smiles:
        m = Chem.MolFromSmiles(smi)
        if m is not None:
            frags |= BRICS.BRICSDecompose(m, minFragmentSize=3)
    pool = sorted(frags)
    rng.shuffle(pool)
    chosen = pool[:n_fragments]
    mols = [Chem.MolFromSmiles(f) for f in chosen]
    mols = [m for m in mols if m is not None]
    import numpy as np

    np.random.seed(seed)  # BRICSBuild scrambles with the global generators
    random.seed(seed)
    t0, out, seen = time.perf_counter(), [], set()
    for p in itertools.islice(
        BRICS.BRICSBuild(mols, onlyCompleteMols=True, scrambleReagents=True), limit * 4
    ):
        if time.perf_counter() - t0 > seconds or len(out) >= limit:
            break
        try:
            Chem.SanitizeMol(p)
        except (ValueError, RuntimeError):
            continue
        if p.GetNumHeavyAtoms() > MAX_HEAVY or p.GetNumHeavyAtoms() < 12:
            continue
        smi = Chem.MolToSmiles(p)
        if smi in seen:
            continue
        seen.add(smi)
        out.append(
            {
                "smiles": smi,
                "method": "BRICS recombination",
                "parents": [],
                "seed": seed,
                "settings": {
                    "fragments_available": len(pool),
                    "fragments_used": len(mols),
                    "fragment_source": f"top {top} most potent known actives",
                },
            }
        )
    return out


def generate(
    actives: pd.DataFrame,
    *,
    seed: int = 0,
    n_brics: int = 1500,
    analogue_parents: int = 120,
    brics_parents: int = 60,
    brics_fragments: int = 70,
) -> pd.DataFrame:
    """Candidate pool with provenance. Known actives themselves are *not* included."""
    rows = analogues(actives, top=analogue_parents, seed=seed)
    rows += brics_products(
        actives, top=brics_parents, n_fragments=brics_fragments, limit=n_brics, seed=seed
    )
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["generator"] = _versions()
    df.insert(0, "candidate_id", [f"AL-{seed:02d}-{i:05d}" for i in range(len(df))])
    return df


def dedupe_against(df: pd.DataFrame, known_keys: set[str]) -> tuple[pd.DataFrame, dict[str, int]]:
    """Standardise, drop invalid and duplicate structures; mark exact matches to known actives."""
    counts = {"generated": len(df), "invalid": 0, "duplicate": 0}
    keep, seen = [], {}
    for rec in df.to_dict("records"):
        std = standardise(rec["smiles"])
        if std is None:
            counts["invalid"] += 1
            continue
        flat = std.inchikey.split("-")[0]  # stereo variants of one structure count once
        if flat in seen:
            counts["duplicate"] += 1
            seen[flat]["also_made_by"].append(rec["method"])
            continue
        rec |= {"smiles": std.smiles, "inchikey": std.inchikey, "also_made_by": []}
        rec["is_known_active"] = std.inchikey in known_keys
        seen[flat] = rec
        keep.append(rec)
    counts["unique_valid"] = len(keep)
    return pd.DataFrame(keep), counts
