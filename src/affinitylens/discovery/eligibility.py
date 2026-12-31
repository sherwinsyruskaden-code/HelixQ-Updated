"""Is a curated dataset good enough to train and check a model on? Several evidence-based tests.

One compound count is not enough. A target with 400 near-identical compounds, or whose activities
all lie within half a log unit, cannot be validated on held-out scaffolds. A dataset is eligible
only if every test below passes; each result and the reason it matters is returned for display.

The thresholds are deliberately modest and fixed. They are not tuned to make a particular target
pass; a target that fails is reported as ``insufficient_data`` with the failing tests named.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

MIN_COMPOUNDS = 150  # below this a 5-fold scaffold-grouped validation is too noisy to read
MIN_SCAFFOLD_GROUPS = 30  # folds need whole scaffolds held out
MIN_SCAFFOLD_FRACTION = 0.10  # many compounds on very few scaffolds is one chemical series
MIN_ACTIVITY_SD = 0.5  # log units; below this a mean predictor is about as good as any model
MIN_ACTIVITY_RANGE = 2.0  # log units between the 5th and 95th percentile

STATES = (
    "insufficient_data", "dataset_preparation", "training", "validation", "validated",
    "exploratory", "failed", "unavailable",
)  # fmt: skip

TESTS = {
    "compounds": f"at least {MIN_COMPOUNDS} unique compounds",
    "scaffolds": f"at least {MIN_SCAFFOLD_GROUPS} distinct Bemis-Murcko scaffolds",
    "scaffold_fraction": f"scaffolds are at least {MIN_SCAFFOLD_FRACTION:.0%} of compounds",
    "activity_spread": f"activity standard deviation at least {MIN_ACTIVITY_SD} log units",
    "activity_range": f"5th to 95th percentile range at least {MIN_ACTIVITY_RANGE} log units",
    "one_endpoint": "a single assay endpoint (IC50, Ki or Kd) is used",
}


def quality(df: pd.DataFrame, report: dict[str, Any]) -> dict[str, Any]:
    """Descriptive statistics of a curated table (one row per unique compound)."""
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit.Chem.Scaffolds import MurckoScaffold

    if df.empty:
        return {"compounds": 0}
    scaf = {
        MurckoScaffold.MurckoScaffoldSmiles(mol=m) if m is not None else ""
        for m in (Chem.MolFromSmiles(s) for s in df.smiles)
    }
    y = df.pact.to_numpy(float)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    sample = df.smiles.sample(min(len(df), 400), random_state=0).tolist()
    fps = [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in sample]
    nn = [
        max(DataStructs.BulkTanimotoSimilarity(f, fps[:i] + fps[i + 1 :]))
        for i, f in enumerate(fps)
        if len(fps) > 1
    ]
    raw = max(1, int(report.get("records", len(df))))
    return {
        "compounds": len(df),
        "scaffolds": len(scaf),
        "scaffold_fraction": round(len(scaf) / len(df), 3),
        "activity": {
            "mean": round(float(y.mean()), 2),
            "sd": round(float(y.std()), 2),
            "min": round(float(y.min()), 2),
            "max": round(float(y.max()), 2),
            "p05": round(float(np.percentile(y, 5)), 2),
            "p50": round(float(np.percentile(y, 50)), 2),
            "p95": round(float(np.percentile(y, 95)), 2),
        },
        "mean_nearest_neighbour_similarity": round(float(np.mean(nn)), 3) if nn else None,
        "records_per_compound": round(raw / len(df), 2),
        "replicate_share": round(float((df.n_measurements > 1).mean()), 3),
        "conflict_share": round(float((df.spread > 1.0).mean()), 3),
    }


def assess(q: dict[str, Any], endpoint: str | None) -> dict[str, Any]:
    """Run every test on :func:`quality` output; ``eligible`` needs all of them."""
    a = q.get("activity") or {}
    results = {
        "compounds": q.get("compounds", 0) >= MIN_COMPOUNDS,
        "scaffolds": q.get("scaffolds", 0) >= MIN_SCAFFOLD_GROUPS,
        "scaffold_fraction": q.get("scaffold_fraction", 0) >= MIN_SCAFFOLD_FRACTION,
        "activity_spread": a.get("sd", 0) >= MIN_ACTIVITY_SD,
        "activity_range": (a.get("p95", 0) - a.get("p05", 0)) >= MIN_ACTIVITY_RANGE,
        "one_endpoint": bool(endpoint),
    }
    failed = [k for k, ok in results.items() if not ok]
    return {
        "eligible": not failed,
        "state": "dataset_ready" if not failed else "insufficient_data",
        "tests": [{"test": k, "rule": TESTS[k], "ok": ok} for k, ok in results.items()],
        "failed": failed,
        "reasons": [f"Fails: {TESTS[k]}." for k in failed],
    }
