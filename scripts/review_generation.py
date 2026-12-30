"""Diversity review of generated candidates from a finished discovery run.

Usage: python scripts/review_generation.py [run_dir ...]   (default: newest run of each demo target)

For every run it reports, per generation method (analogue transform, BRICS recombination): how many
valid candidates it produced, how many distinct scaffolds, mean distance to the parent (analogues
only), mean pairwise similarity inside the method, the share predicted at or above the median
measured active, the share that survived novelty checking, and the share of the shortlist.
"""

from __future__ import annotations

import contextlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem.Scaffolds import MurckoScaffold

from affinitylens.discovery import targetmodel

ROOT = Path(__file__).resolve().parents[1]


def _family(m: str) -> str:
    return "BRICS" if m.upper().startswith("BRICS") else "analogue"


def review(run: Path) -> pd.DataFrame:
    df = pd.read_csv(run / "all_candidates.csv")
    sl = set(pd.read_csv(run / "shortlist.csv").candidate_id)
    floor = float(df.pred.median())
    with contextlib.suppress(OSError, KeyError, ValueError):
        floor = json.loads((run / "run.json").read_text())["selection"]["floor"]
    df["family"] = df.method.map(_family)
    df["scaffold"] = [
        MurckoScaffold.MurckoScaffoldSmiles(smiles=s) if Chem.MolFromSmiles(s) else ""
        for s in df.smiles
    ]
    rows = []
    for fam, g in df.groupby("family"):
        fps = targetmodel.bit_fps(g.smiles.sample(min(len(g), 300), random_state=0).tolist())
        sims = [
            np.mean(DataStructs.BulkTanimotoSimilarity(f, fps[i + 1 :]))
            for i, f in enumerate(fps[:-1])
            if i + 1 < len(fps)
        ]
        rows.append(
            {
                "family": fam,
                "candidates": len(g),
                "distinct_scaffolds": g.scaffold.nunique(),
                "mean_pairwise_similarity": round(float(np.mean(sims)), 3),
                "share_at_or_above_median_active": round(float((g.pred >= floor).mean()), 3),
                "searched": int((g.novelty != "not_checked").sum()),
                "potentially_novel": int((g.novelty == "potentially_novel").sum()),
                "in_shortlist": int(g.candidate_id.isin(sl).sum()),
            }
        )
    out = pd.DataFrame(rows)
    out.insert(0, "run", run.name)
    return out


def main(argv: list[str]) -> None:
    runs = [Path(a) for a in argv] or [
        sorted((ROOT / "runs" / "discovery").glob(f"{k}-*"))[-1]
        for k in ("covid19_mpro", "cancer_egfr", "hiv_protease", "alzheimers_ache")
    ]
    pd.set_option("display.width", 200)
    pd.set_option("display.max_columns", 20)
    print(pd.concat([review(r) for r in runs]).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1:])
