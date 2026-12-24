"""Choose the app's model per (dataset, design) from *validation* scores, never from test scores.

For each regime the row with the lowest mean validation primary metric (Davis ``c_rmse``, KIBA
RMSE) among feature-based families that can score an arbitrary SMILES/sequence pair is chosen.
The sealed test results are then only *attached* for display (error and conformal half-width), so
the displayed test interval is not optimistic from selecting on it.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

#: Rows the app can run on an arbitrary pair (needs no entity-specific lookup, no GNN, and for
#: Davis only the plain label treatment so the output is a point estimate of pKd).
ALLOWED_ROWS = ("ridge", "xgb", "mlp", "twotower", "xgb_esm", "mlp_esm", "twotower_esm")
DESIGNS = ("random_pair", "cold_drug", "scaffold", "cold_protein", "cold_both")
PRIMARY = {"davis": "c_rmse", "kiba": "rmse"}


def build_registry(runs_dir: Path, reports_dir: Path) -> dict:
    registry: dict = {
        "selection": "lowest mean validation primary metric; test results attached for display only"
    }
    for dataset, metric in PRIMARY.items():
        test = json.loads((reports_dir / f"{dataset}_test_results.json").read_text())
        registry[dataset] = {}
        for design in DESIGNS:
            scores: dict[str, float] = {}
            for row in ALLOWED_ROWS:
                files = sorted((runs_dir / "results" / dataset / row).glob(f"{design}_fold*.json"))
                if len(files) == 5:
                    vals = [json.loads(f.read_text())["val_selected"][metric] for f in files]
                    scores[row] = float(np.mean(vals))
            if not scores:
                continue
            best = min(scores, key=scores.get)
            entry = test["splits"][design]["rows"][best]
            registry[dataset][design] = {
                "row": best,
                "validation_primary": scores[best],
                "validation_scores": scores,
                "test_primary_ci": entry["primary_ci"],
                "conformal_half_width_90": entry["conformal_alpha0.1"]["mean_half_width"],
                "conformal_empirical_coverage_90": entry["conformal_alpha0.1"][
                    "mean_empirical_coverage"
                ],
                "checkpoints": [f"models/{dataset}/{best}/{design}_fold{k}" for k in range(5)],
            }
    return registry


def load_registry(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))
