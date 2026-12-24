"""Error analysis by structural novelty and affinity band, and XGBoost TreeSHAP attribution.

Everything here consumes the predictions written under the evaluation lock; it explains the
frozen test results and selects nothing.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd

from affinitylens.features import drug as drug_features
from affinitylens.features.protein import AMINO_ACIDS

NOVELTY_BINS = (0.0, 0.3, 0.4, 0.5, 0.6, 1.0001)


def tanimoto_nearest(query_bits: np.ndarray, ref_bits: np.ndarray) -> np.ndarray:
    """Max Tanimoto similarity of each query row to any reference row (binary fingerprints)."""
    q = query_bits.astype(np.float32)
    r = ref_bits.astype(np.float32)
    inter = q @ r.T
    union = q.sum(1, keepdims=True) + r.sum(1)[None, :] - inter
    return (inter / np.maximum(union, 1e-9)).max(axis=1)


def morgan_bits(smiles: Sequence[str]) -> np.ndarray:
    return drug_features.morgan_counts(smiles) > 0


def novelty_table(
    sim: np.ndarray, sq_err: np.ndarray, bins: Sequence[float] = NOVELTY_BINS
) -> pd.DataFrame:
    """RMSE of a per-pair squared loss within bins of nearest-training-drug similarity."""
    cut = pd.cut(pd.Series(sim), bins=list(bins), right=False)
    frame = pd.DataFrame({"bin": cut, "sq": sq_err})
    grouped = frame.groupby("bin", observed=True)["sq"]
    return pd.DataFrame({"n": grouped.size(), "rmse": np.sqrt(grouped.mean())}).reset_index()


def band_table(y: np.ndarray, sq_err: np.ndarray, n_bands: int = 4) -> pd.DataFrame:
    """RMSE within quantile bands of the true label (shows regression toward the mean)."""
    band = pd.qcut(pd.Series(y), n_bands, duplicates="drop")
    frame = pd.DataFrame({"band": band, "sq": sq_err})
    grouped = frame.groupby("band", observed=True)["sq"]
    return pd.DataFrame({"n": grouped.size(), "rmse": np.sqrt(grouped.mean())}).reset_index()


def protein_feature_names() -> list[str]:
    dpc = [a + b for a in AMINO_ACIDS for b in AMINO_ACIDS]
    return [f"AAC_{a}" for a in AMINO_ACIDS] + [f"DPC_{d}" for d in dpc] + ["log_length"]


def feature_names(n_morgan: int = drug_features.MORGAN_BITS) -> list[str]:
    return (
        [f"morgan_{i}" for i in range(n_morgan)]
        + [f"desc_{n}" for n in drug_features.descriptor_names()]
        + protein_feature_names()
    )


def block_of(name: str) -> str:
    if name.startswith("morgan_"):
        return "drug: Morgan counts"
    if name.startswith("desc_"):
        return "drug: RDKit descriptors"
    return "protein: AAC/DPC/length"


def shap_blocks(booster, matrix: np.ndarray, names: list[str], top: int = 8) -> dict:
    """Mean |TreeSHAP| per feature block and the top single features (native xgboost contribs)."""
    import xgboost as xgb

    contrib = booster.predict(xgb.DMatrix(matrix), pred_contribs=True)[:, :-1]
    mean_abs = np.abs(contrib).mean(axis=0)
    total = mean_abs.sum()
    blocks: dict[str, float] = {}
    for name, value in zip(names, mean_abs, strict=True):
        blocks[block_of(name)] = blocks.get(block_of(name), 0.0) + float(value)
    order = np.argsort(mean_abs)[::-1][:top]
    return {
        "block_share": {k: v / total for k, v in blocks.items()},
        "top_features": [(names[i], float(mean_abs[i] / total)) for i in order],
    }
