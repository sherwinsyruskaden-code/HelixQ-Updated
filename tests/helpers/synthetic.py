"""Synthetic task data for model tests (additive truth plus a protein-specific term)."""

import numpy as np
import pandas as pd

from affinitylens.features.store import PairFeatures
from affinitylens.models import TaskData


def make_task(n_drugs=12, n_prot=10, censor_above=None, seed=0) -> TaskData:
    rng = np.random.default_rng(seed)
    d_feat = rng.normal(size=(n_drugs, 4)).astype("f4")
    p_feat = rng.normal(size=(n_prot, 3)).astype("f4")
    rows = [(d, p) for d in range(n_drugs) for p in range(n_prot)]
    df = pd.DataFrame(rows, columns=["di", "pi"])
    df["drug_id"] = "d" + df.di.astype(str)
    df["protein_id"] = "p" + df.pi.astype(str)
    df["drug_group"] = df["drug_id"]
    df["protein_group"] = df["protein_id"]
    pkd = 6.0 + d_feat[df.di, 0] + 0.5 * p_feat[df.pi, 1] + 0.1 * rng.normal(size=len(df))
    df["pkd"] = np.maximum(pkd, 5.0) if censor_above else pkd
    df["censored"] = (pkd <= 5.0) if censor_above else False
    df["kd_nm"] = 10.0 ** (9.0 - df["pkd"])
    feats = PairFeatures(
        df, [f"d{i}" for i in range(n_drugs)], [f"p{i}" for i in range(n_prot)], [d_feat], [p_feat]
    )
    return TaskData(df, feats, "pkd", "censored", "kd_nm")


def split(task, frac=0.7, seed=1):
    idx = np.random.default_rng(seed).permutation(len(task.interactions))
    cut = int(frac * len(idx))
    return np.sort(idx[:cut]), np.sort(idx[cut:])
