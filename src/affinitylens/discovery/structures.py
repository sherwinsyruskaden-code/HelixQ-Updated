"""Experimental protein structures for the demonstration targets (RCSB PDB, read-only).

A structure is shown only after it is checked against the target: the PDB chain must match the
target's UniProt sequence (MMseqs2 identity >= 90 % over >= 70 % of the chain) and carry a
drug-sized ligand. What is shown is the *experimental* complex with the ligand that was
crystallised, not a prediction and not a pose for any generated candidate. No docking is done.
"""

from __future__ import annotations

import contextlib
import math
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

from affinitylens.discovery import sources
from affinitylens.discovery.targets import Target

# Reference complexes chosen by hand from the literature; each is verified at load time.
REFERENCE_PDB = {
    "covid19_mpro": "6W63",  # Mpro with the non-covalent inhibitor X77
    "cancer_egfr": "1M17",  # EGFR kinase domain with erlotinib
    "hiv_protease": "1HSG",  # HIV-1 protease with indinavir
    "alzheimers_ache": "4EY7",  # human acetylcholinesterase with donepezil
}
RCSB_FILES = "https://files.rcsb.org/download"
RCSB_API = "https://data.rcsb.org/rest/v1/core"
MIN_IDENTITY, MIN_COVERAGE, POCKET_ANGSTROM = 0.90, 0.70, 5.0
_SKIP = {
    "HOH", "DOD", "NA", "CL", "K", "MG", "ZN", "CA", "MN", "SO4", "PO4", "GOL", "EDO", "PEG",
    "ACT", "DMS", "FMT", "TRS", "BME", "NAG", "NO3", "IOD", "BR", "PGE", "PG4", "MPD", "EPE",
}  # fmt: skip
_AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}  # fmt: skip
_COV = {
    1: 0.31,
    6: 0.76,
    7: 0.71,
    8: 0.66,
    9: 0.57,
    15: 1.07,
    16: 1.05,
    17: 1.02,
    35: 1.2,
    53: 1.39,
}
_Z = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "P": 15, "S": 16, "CL": 17, "BR": 35, "I": 53}


class StructureError(RuntimeError):
    """The structure could not be read or does not match the target."""


def _bonds(z: list[int], xyz: np.ndarray) -> list[list[int]]:
    out = []
    for i in range(len(z)):
        for j in range(i + 1, len(z)):
            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            if 0.4 < d < 1.25 * (_COV.get(z[i], 0.8) + _COV.get(z[j], 0.8)) * 0.92 + 0.15:
                out.append([i, j, 1])
    return out


def _parse(text: str) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    atoms, het = [], []
    for ln in text.splitlines():
        rec = ln[:6].strip()
        if rec not in {"ATOM", "HETATM"} or ln[16] not in " A":
            continue
        el = (ln[76:78].strip() or ln[12:16].strip()[:1]).upper()
        a = {
            "name": ln[12:16].strip(), "res": ln[17:20].strip(), "chain": ln[21],
            "num": int(ln[22:26]), "z": _Z.get(el, 6),
            "xyz": (float(ln[30:38]), float(ln[38:46]), float(ln[46:54])),
        }  # fmt: skip
        if a["z"] == 1:
            continue
        (atoms if rec == "ATOM" else het).append(a)
    return atoms, het


def _identity(chain_seq: str, target_seq: str) -> tuple[float, float]:
    """(identity, coverage of the PDB chain) by MMseqs2 local alignment."""
    if shutil.which("mmseqs") is None:
        raise StructureError("mmseqs is not available to verify the structure")
    with tempfile.TemporaryDirectory() as tmp:
        q, r, out = Path(tmp) / "q.fa", Path(tmp) / "r.fa", Path(tmp) / "o.tsv"
        q.write_text(f">pdb\n{chain_seq}\n")
        r.write_text(f">target\n{target_seq}\n")
        subprocess.run(
            ["mmseqs", "easy-search", str(q), str(r), str(out), str(Path(tmp) / "t"),
             "--format-output", "fident,qcov", "-s", "7.5", "-e", "1e-3", "-v", "1"],
            check=True, capture_output=True,
        )  # fmt: skip
        rows = [ln.split("\t") for ln in out.read_text().splitlines() if ln.strip()]
    if not rows:
        return 0.0, 0.0
    best = max(rows, key=lambda x: float(x[0]) * float(x[1]))
    return float(best[0]), float(best[1])


def load(target: Target, pdb_id: str | None = None) -> dict[str, Any]:
    """Fetch, verify and reduce an experimental complex for ``target`` (ready for the viewer)."""
    hinted = next((n[4:] for n in target.notes if n.startswith("pdb:")), "")
    pid = (pdb_id or REFERENCE_PDB.get(target.key, "") or hinted).upper()
    if not pid:
        raise StructureError("No reference structure is registered for this target.")
    try:
        text = sources.get_text(f"{RCSB_FILES}/{pid}.pdb")
        meta = sources.get_json(f"{RCSB_API}/entry/{pid}")
    except sources.SourceError as exc:
        raise StructureError(f"Could not download {pid}: {exc}") from exc
    atoms, het = _parse(text)
    seqres: dict[str, list[str]] = {}
    for ln in text.splitlines():
        if ln.startswith("SEQRES"):
            seqres.setdefault(ln[11], []).extend(ln[19:].split())
    ligs: dict[tuple[str, str, int], list[dict[str, Any]]] = {}
    for h in het:
        if h["res"] not in _SKIP:
            ligs.setdefault((h["chain"], h["res"], h["num"]), []).append(h)
    ligs = {k: v for k, v in ligs.items() if len(v) >= 8}
    if not ligs:
        raise StructureError(f"{pid} has no drug-sized ligand.")
    # Pick the protein chain that matches the target, then the largest ligand touching it.
    best = None
    for chain in sorted(seqres):
        seq = "".join(_AA3.get(r, "X") for r in seqres[chain])
        if len(seq) < 50:
            continue
        ident, cov = _identity(seq, target.sequence)
        if ident < MIN_IDENTITY or cov < MIN_COVERAGE:
            continue
        cxyz = np.array([a["xyz"] for a in atoms if a["chain"] == chain])
        touching = [
            k
            for k, v in ligs.items()
            if np.linalg.norm(
                cxyz[:, None, :] - np.array([a["xyz"] for a in v])[None], axis=2
            ).min()
            < 4.0
        ]
        if touching:
            best = (chain, max(touching, key=lambda k: len(ligs[k])), ident, cov)
            break
    if best is None:
        raise StructureError(f"{pid} does not match this target's sequence; not shown.")
    chain, key, ident, cov = best
    lig = ligs[key]
    lxyz = np.array([a["xyz"] for a in lig])
    prot = [a for a in atoms if a["chain"] == chain]
    ca = [a for a in prot if a["name"] == "CA"]
    pxyz = np.array([a["xyz"] for a in prot])
    near = np.linalg.norm(pxyz[:, None, :] - lxyz[None, :, :], axis=2).min(axis=1) < POCKET_ANGSTROM
    pocket_res = {(a["num"], a["res"]) for a, n in zip(prot, near, strict=True) if n}
    pocket = [a for a in prot if (a["num"], a["res"]) in pocket_res]
    centre = lxyz.mean(axis=0)

    def rel(a: dict[str, Any]) -> list[float]:
        return [round(float(v), 2) for v in (np.array(a["xyz"]) - centre)]

    pz = [a["z"] for a in pocket]
    pxy = np.array([rel(a) for a in pocket])
    # keep bonds inside each residue only (side chains), found by distance
    pbonds = []
    by_res: dict[int, list[int]] = {}
    for i, a in enumerate(pocket):
        by_res.setdefault(a["num"], []).append(i)
    for idx in by_res.values():
        sub = _bonds([pz[i] for i in idx], pxy[idx])
        pbonds += [[idx[a], idx[b], 1] for a, b, _ in sub]
    lz = [a["z"] for a in lig]
    lrel = np.array([rel(a) for a in lig])
    name = ""
    with contextlib.suppress(sources.SourceError, KeyError):
        name = sources.get_json(f"{RCSB_API}/chemcomp/{key[1]}")["chem_comp"]["name"]
    res = (meta.get("rcsb_entry_info") or {}).get("resolution_combined") or [None]
    return {
        "pdb_id": pid,
        "title": (meta.get("struct") or {}).get("title", ""),
        "method": ((meta.get("exptl") or [{}])[0]).get("method", ""),
        "resolution": res[0],
        "chain": chain,
        "identity": round(ident, 3),
        "coverage": round(cov, 3),
        "ligand_id": key[1],
        "ligand_name": name.title() if name else key[1],
        "ligand": {"atoms": lz, "xyz": lrel.round(2).tolist(), "bonds": _bonds(lz, lrel)},
        "pocket": {"atoms": pz, "xyz": pxy.tolist(), "bonds": pbonds},
        "ca": [rel(a) for a in ca],
        "n_residues": len(ca),
        "n_pocket_residues": len(pocket_res),
        "max_extent": round(float(max(math.dist(p, (0, 0, 0)) for p in [rel(a) for a in ca])), 1),
    }
