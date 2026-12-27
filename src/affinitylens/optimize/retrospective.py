"""Retrospective candidate pools built from sealed out-of-fold cold-drug test predictions.

For one target protein the pool is every drug measured against it. ``mu`` is the mean of two
heterogeneous models (two-tower and XGBoost) and ``sigma`` half their gap: a model-disagreement
signal, not a calibrated uncertainty. Because each pair is a held-out test prediction (the drug was
unseen by the fold model), scoring a selection against the *measured* values is an honest
retrospective check of a selector. Nothing is tuned on these pools.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from affinitylens.data.prepare import load_prepared
from affinitylens.optimize.pool import CandidatePool, tanimoto_matrix

MODELS = ("twotower", "xgb")
LABEL = {"davis": "pkd", "kiba": "kiba_score"}


def prediction_frame(dataset: str, root: Path) -> pd.DataFrame:
    prep = load_prepared(dataset, root / "data" / "processed")
    preds = []
    for model in MODELS:
        p = pd.read_parquet(root / "runs" / "predictions" / dataset / f"{model}__cold_drug.parquet")
        preds.append(p[p.part == "test"].set_index("row_idx")["pred"].rename(model))
    return prep.interactions.join(pd.concat(preds, axis=1), how="inner")


def eligible_proteins(frame: pd.DataFrame, minimum: int = 40) -> list[str]:
    counts = frame.groupby("protein_id").size()
    return sorted(counts[counts >= minimum].index.tolist())


def build_pool(
    dataset: str, protein_id: str, root: Path, cap: int = 150, seed: int = 0,
    frame: pd.DataFrame | None = None,
) -> CandidatePool:  # fmt: skip
    prep = load_prepared(dataset, root / "data" / "processed")
    frame = prediction_frame(dataset, root) if frame is None else frame
    sub = frame[frame.protein_id == protein_id]
    if sub.empty:
        raise ValueError(f"no measured pairs for protein {protein_id}")
    if len(sub) > cap:
        sub = sub.sample(cap, random_state=seed)
    scores = sub[list(MODELS)]
    smiles = prep.drugs.set_index("drug_id")["smiles_canonical"].loc[sub.drug_id]
    return CandidatePool(
        sub.drug_id.tolist(),
        scores.mean(axis=1).to_numpy(),
        (scores.max(axis=1) - scores.min(axis=1)).to_numpy() / 2.0,
        tanimoto_matrix(smiles.tolist()),
        sub[LABEL[dataset]].to_numpy(float),
        extra={"smiles": smiles.tolist(), "protein_id": protein_id},
    )


def sample_proteins(frame: pd.DataFrame, n: int, seed: int = 0) -> list[str]:
    eligible = eligible_proteins(frame)
    rng = np.random.default_rng(seed)
    return sorted(rng.choice(eligible, size=min(n, len(eligible)), replace=False).tolist())
