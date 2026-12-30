"""Target-specific affinity model trained on curated public measurements for one protein.

This is a *ligand-based* model: it learns which structures were potent against this one target in
ChEMBL biochemical assays. It is not the Davis/KIBA model and does not read the protein sequence.
It is validated with scaffold-grouped cross-validation (a new compound is rarely a close relative of
a training compound), compared with two baselines, and given a cross-conformal 90 % interval whose width depends on the applicability domain (nearest-training similarity
above or below ``AD_MIN_SIMILARITY``); see reports/v3/uncertainty_discovery.md for why.

Status rules (conventions, not derived constants): ``validated`` when the lower 95 % bound of the
out-of-fold Spearman correlation is at least 0.30 *and* the model beats the train-mean predictor with
a paired interval excluding zero; otherwise ``exploratory``. The predicted values are model output,
not measurements.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
from xgboost import XGBRegressor

from affinitylens.discovery.sources import ROOT

RDLogger.DisableLog("rdApp.*")
log = logging.getLogger(__name__)
RUNS = ROOT / "runs" / "targets"
FP_BITS = 2048
AD_MIN_SIMILARITY = 0.35  # applicability-domain convention: nearest training compound Tanimoto
SPEARMAN_MIN = 0.30
MIN_BIN = 30  # fewest residuals needed to give a domain bin its own interval width
XGB: dict[str, Any] = dict(  # noqa: C408
    n_estimators=250, max_depth=6, learning_rate=0.06, subsample=0.8, colsample_bytree=0.4,
    min_child_weight=2, tree_method="hist", n_jobs=4, verbosity=0,
)  # fmt: skip


DESCRIPTORS = [
    "MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors", "NumRotatableBonds", "NumRings",
    "HeavyAtomCount", "FractionCSP3",
]  # fmt: skip
VALIDATION = {"folds": 5, "members": 3, "bootstrap": 1000, "grouping": "Bemis-Murcko scaffold"}


def data_hash(df: pd.DataFrame) -> str:
    """Fingerprint of the curated training data (structures and values)."""
    import hashlib

    h = hashlib.sha256()
    for k, v in sorted(zip(df.inchikey, df.pact, strict=True)):
        h.update(f"{k}:{v:.4f}\n".encode())
    return h.hexdigest()


def provenance(
    df: pd.DataFrame, *, key: str, seed: int, after_training: bool = False
) -> dict[str, Any]:
    """What a model was built from, so its validation can be reproduced and audited."""
    import platform
    import subprocess
    from datetime import UTC, datetime

    import rdkit
    import sklearn
    import xgboost

    try:
        commit = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=5,
        ).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        commit = ""
    return {
        "target": key, "seed": seed, "n_compounds": len(df), "data_sha256": data_hash(df),
        "data_source": "ChEMBL biochemical assays, curated by discovery/curate.py",
        "features": {"fingerprint": "Morgan count, radius 2", "bits": FP_BITS, "descriptors": DESCRIPTORS},
        "xgboost_params": dict(XGB), "n_members": 5, "validation": VALIDATION,
        "versions": {"python": platform.python_version(), "rdkit": rdkit.__version__,
                     "xgboost": xgboost.__version__, "scikit-learn": sklearn.__version__},
        "code_commit": commit, "recorded_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "recorded_after_training": after_training,
    }  # fmt: skip


def featurise(smiles: list[str]) -> np.ndarray:
    """Morgan count fingerprint (r=2, 2048) plus nine simple descriptors."""
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=FP_BITS)
    rows = []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        if m is None:
            raise ValueError(f"cannot parse {s!r}")
        fp = gen.GetCountFingerprintAsNumPy(m).astype(np.float32)
        d = np.array(
            [
                Descriptors.MolWt(m), Descriptors.MolLogP(m), rdMolDescriptors.CalcTPSA(m),
                Lipinski.NumHDonors(m), Lipinski.NumHAcceptors(m), Lipinski.NumRotatableBonds(m),
                rdMolDescriptors.CalcNumRings(m), m.GetNumHeavyAtoms(),
                rdMolDescriptors.CalcFractionCSP3(m),
            ],
            dtype=np.float32,
        )  # fmt: skip
        rows.append(np.concatenate([fp, d]))
    return np.vstack(rows)


def bit_fps(smiles: list[str]):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=FP_BITS)
    return [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]


def scaffolds(smiles: list[str]) -> list[str]:
    out = []
    for s in smiles:
        try:
            out.append(MurckoScaffold.MurckoScaffoldSmiles(smiles=s))
        except (ValueError, RuntimeError):
            out.append("")
    return out


def _fit(X: np.ndarray, y: np.ndarray, n: int, seed: int) -> list[XGBRegressor]:
    members = []
    for i in range(n):
        m = XGBRegressor(random_state=seed * 100 + i, **XGB)
        members.append(m.fit(X, y))
    return members


def _predict(members: list[XGBRegressor], X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    P = np.vstack([m.predict(X) for m in members])
    return P.mean(0), P.std(0)


def _knn(train_fps, y_train, test_fps, k: int = 5) -> np.ndarray:
    out = np.empty(len(test_fps))
    for i, f in enumerate(test_fps):
        sim = np.asarray(DataStructs.BulkTanimotoSimilarity(f, train_fps))
        idx = np.argsort(-sim)[:k]
        w = sim[idx] + 1e-6
        out[i] = float((w * y_train[idx]).sum() / w.sum())
    return out


def _rmse(a, b) -> float:
    return float(np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2)))


def cross_validate(
    df: pd.DataFrame, *, folds: int = 5, members: int = 3, boot: int = 1000, seed: int = 0
) -> dict[str, Any]:
    """Scaffold-grouped out-of-fold evaluation with bootstrap-over-scaffolds intervals."""
    smiles, y = df.smiles.tolist(), df.pact.to_numpy(float)
    X, fps = featurise(smiles), bit_fps(smiles)
    groups = np.array(scaffolds(smiles))
    oof, knn = np.full(len(y), np.nan), np.full(len(y), np.nan)
    base = np.full(len(y), np.nan)
    fold_id = np.zeros(len(y), int)
    oof_sim = np.full(len(y), np.nan)
    for f, (tr, te) in enumerate(GroupKFold(folds).split(X, y, groups)):
        mem = _fit(X[tr], y[tr], members, seed)
        oof[te] = _predict(mem, X[te])[0]
        knn[te] = _knn([fps[i] for i in tr], y[tr], [fps[i] for i in te])
        base[te] = y[tr].mean()
        tr_fps = [fps[i] for i in tr]
        oof_sim[te] = [max(DataStructs.BulkTanimotoSimilarity(fps[i], tr_fps)) for i in te]
        fold_id[te] = f
        log.info("fold %d/%d done", f + 1, folds)
    uniq, inv = np.unique(groups, return_inverse=True)
    rng = np.random.default_rng(seed)

    def stats(idx_weights):
        w = idx_weights
        r = lambda p: np.sqrt((w * (p - y) ** 2).sum() / w.sum())  # noqa: E731
        return r(oof), r(base), r(knn)

    boots = []
    for _ in range(boot):
        wg = np.bincount(rng.integers(0, len(uniq), len(uniq)), minlength=len(uniq))
        w = wg[inv].astype(float)
        if w.sum() == 0:
            continue
        rm, rb, rk = stats(w)
        rep = np.repeat(np.arange(len(y)), w.astype(int))
        s = spearmanr(oof[rep], y[rep]).statistic
        boots.append((rm, rb, rk, s))
    B = np.array(boots)
    ci = lambda v: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]  # noqa: E731
    rm, rb, rk = _rmse(oof, y), _rmse(base, y), _rmse(knn, y)
    sp = float(spearmanr(oof, y).statistic)
    sp_ci = ci(B[:, 3])
    d_mean, d_knn = ci(B[:, 0] - B[:, 1]), ci(B[:, 0] - B[:, 2])
    resid = np.abs(oof - y)
    inside = oof_sim >= AD_MIN_SIMILARITY

    def width(r: np.ndarray, fallback: float | None = None) -> float:
        if len(r) < MIN_BIN and fallback is not None:
            return fallback
        return float(np.quantile(r, min(1.0, 0.9 * (len(r) + 1) / len(r))))

    q = width(resid)
    q_in, q_out = width(resid[inside], q), width(resid[~inside], q)
    cov, cov_da = [], []
    for f in range(folds):
        other, mine = fold_id != f, fold_id == f
        qf = width(resid[other])
        cov.append(float((resid[mine] <= qf).mean()))
        qi = width(resid[other & inside], qf)
        qo = width(resid[other & ~inside], qf)
        cov_da.append(float((resid[mine] <= np.where(inside[mine], qi, qo)).mean()))
    validated = bool(sp_ci[0] >= SPEARMAN_MIN and d_mean[1] < 0.0)
    return {
        "n_compounds": len(y),
        "n_scaffold_groups": len(uniq),
        "folds": folds,
        "rmse": rm, "rmse_ci": ci(B[:, 0]),
        "rmse_train_mean_baseline": rb, "rmse_nearest_neighbour_baseline": rk,
        "spearman": sp, "spearman_ci": sp_ci,
        "model_minus_mean_rmse_ci": d_mean, "model_minus_knn_rmse_ci": d_knn,
        "beats_nearest_neighbour": bool(d_knn[1] < 0.0),
        "conformal_half_width_90": q, "conformal_coverage_by_fold": cov,
        "conformal_half_width_90_in_domain": q_in, "conformal_half_width_90_out_of_domain": q_out,
        "conformal_coverage_by_fold_domain_aware": cov_da,
        "share_out_of_domain": float((~inside).mean()),
        "status": "validated" if validated else "exploratory",
        "status_rule": f"Spearman lower 95% bound >= {SPEARMAN_MIN} and RMSE better than the "
        "train-mean baseline with a paired interval excluding zero",
    }  # fmt: skip


@dataclass
class TargetModel:
    members: list[XGBRegressor]
    train_smiles: list[str]
    train_pact: np.ndarray
    metrics: dict[str, Any]
    meta: dict[str, Any] = field(default_factory=dict)
    _fps: Any = None

    @property
    def half_width(self) -> float:
        return float(self.metrics["conformal_half_width_90"])

    def half_widths(self, in_domain: np.ndarray) -> np.ndarray:
        """Interval half-width per compound: its own for in-domain and out-of-domain compounds.

        Models validated before the domain-aware widths existed only have the single width.
        """
        w_in = float(self.metrics.get("conformal_half_width_90_in_domain", self.half_width))
        w_out = float(self.metrics.get("conformal_half_width_90_out_of_domain", self.half_width))
        return np.where(in_domain, w_in, w_out)

    def predict(self, smiles: list[str]) -> pd.DataFrame:
        mu, sd = _predict(self.members, featurise(smiles))
        if self._fps is None:
            self._fps = bit_fps(self.train_smiles)
        all_sims = [
            np.asarray(DataStructs.BulkTanimotoSimilarity(f, self._fps)) for f in bit_fps(smiles)
        ]
        idx = np.array([int(a.argmax()) for a in all_sims])
        sims = np.array([float(a.max()) for a in all_sims])
        inside = sims >= AD_MIN_SIMILARITY
        hw = self.half_widths(inside)
        return pd.DataFrame(
            {
                "smiles": smiles, "pred": mu, "spread": sd,
                "low": mu - hw, "high": mu + hw, "half_width": hw,
                "nearest_training_similarity": sims,
                "nearest_measured_smiles": [self.train_smiles[i] for i in idx],
                "nearest_measured_pact": self.train_pact[idx],
                "in_domain": inside,
            }
        )  # fmt: skip

    def __getstate__(self):
        d = dict(self.__dict__)
        d["_fps"] = None
        return d


def train(df: pd.DataFrame, *, key: str, seed: int = 0, validate: bool = True) -> TargetModel:
    metrics = cross_validate(df, seed=seed) if validate else {"status": "exploratory"}
    X, y = featurise(df.smiles.tolist()), df.pact.to_numpy(float)
    model = TargetModel(
        _fit(X, y, 5, seed), df.smiles.tolist(), y, metrics,
        {"key": key, "seed": seed, "xgboost": dict(XGB), "n_members": 5,
         "provenance": provenance(df, key=key, seed=seed)},
    )  # fmt: skip
    return model


def save(model: TargetModel, key: str) -> Path:
    d = RUNS / key
    d.mkdir(parents=True, exist_ok=True)
    joblib.dump(model, d / "model.joblib")
    import json

    (d / "metrics.json").write_text(json.dumps(model.metrics | {"meta": model.meta}, indent=1))
    return d


def load(key: str) -> TargetModel | None:
    p = RUNS / key / "model.joblib"
    return joblib.load(p) if p.exists() else None
