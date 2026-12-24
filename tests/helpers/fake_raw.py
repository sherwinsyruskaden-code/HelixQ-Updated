"""Builders for a miniature raw data tree.

These fixtures are **synthetic and deliberately tiny**. They exercise parsing, shape checking and
audit arithmetic without touching the real datasets, so the unit suite runs in CI where the licensed
files are absent. They are not a sample of Davis or KIBA and no number derived from them describes
either dataset.
"""

from __future__ import annotations

import json
from pathlib import Path

# Three drugs, two of which share a canonical SMILES (so duplicate-structure logic has something
# to find), and three proteins, two of which share a sequence.
DAVIS_DRUGS = {"100": "CCO", "200": "CCN", "300": "CCO"}
DAVIS_DRUGS_ISO = {"100": "CCO", "200": "CC[NH2]", "300": "CCO"}
DAVIS_PROTEINS = {"AAA": "MKV", "BBB(T1I)": "MKV", "CCC": "MGG"}

# Row order follows DAVIS_DRUGS, column order follows DAVIS_PROTEINS.
# Column 0 and 1 share a sequence and disagree for drug 100 (1.0 vs 10.0 nM), which is a
# measurement conflict the audit must report rather than reconcile.
DAVIS_KD_ROWS = [
    [1.0, 10.0, 10000.0],
    [10000.0, 10000.0, 9500.0],
    [100.0, 100.0, 10000.0],
]

KIBA_DRUGS = {"CHEMBL1": "CCO", "CHEMBL2": "CCN"}
KIBA_DRUGS_ISO = {"CHEMBL1": "CCO", "CHEMBL2": "CC[NH2]"}
KIBA_PROTEINS = {"P00001": "MKV", "P00002": "MGG"}
KIBA_ROWS = [
    [0.0, 11.1],
    [float("nan"), 17.2],
]


def _write_json(path: Path, mapping: dict[str, str]) -> None:
    path.write_text(json.dumps(mapping), encoding="utf-8")


def write_davis(raw_dir: Path, kd_rows: list[list[float]] | None = None) -> Path:
    """Write a miniature Davis tree; returns the dataset directory."""
    root = raw_dir / "davis"
    root.mkdir(parents=True, exist_ok=True)
    _write_json(root / "ligands_can.txt", DAVIS_DRUGS)
    _write_json(root / "ligands_iso.txt", DAVIS_DRUGS_ISO)
    _write_json(root / "proteins.txt", DAVIS_PROTEINS)
    rows = DAVIS_KD_ROWS if kd_rows is None else kd_rows
    body = "\n".join(" ".join(f"{value:g}" for value in row) for row in rows)
    (root / "drug-target_interaction_affinities_Kd__Davis_et_al.2011v1.txt").write_text(
        body + "\n", encoding="utf-8"
    )
    return root


def write_kiba(raw_dir: Path, rows: list[list[float]] | None = None) -> Path:
    """Write a miniature KIBA tree, including the upstream CRLF line endings."""
    root = raw_dir / "kiba"
    root.mkdir(parents=True, exist_ok=True)
    _write_json(root / "ligands_can.txt", KIBA_DRUGS)
    _write_json(root / "ligands_iso.txt", KIBA_DRUGS_ISO)
    _write_json(root / "proteins.txt", KIBA_PROTEINS)
    body = "\r\n".join(
        "\t".join("nan" if value != value else f"{value:g}" for value in row)
        for row in (KIBA_ROWS if rows is None else rows)
    )
    (root / "kiba_binding_affinity_v2.txt").write_text(body + "\r\n", encoding="utf-8")
    return root
