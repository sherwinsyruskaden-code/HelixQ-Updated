"""Feature-free baselines: the global mean and an additive entity-bias model.

They matter because they define "no skill". A model that cannot beat the additive bias baseline has
learned only how permissive each drug and protein is, not how they *interact*. On cold splits the
bias of an unseen entity is unknown, so it falls back to zero (the global mean).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import ClassVar

import numpy as np

from affinitylens.models.base import Model, TaskData, training_rows


class MeanModel(Model):
    family: ClassVar[str] = "mean"

    def __init__(self, label_mode: str = "plain", **hparams) -> None:
        super().__init__(label_mode, **hparams)
        self.mean_: float | None = None

    def fit(self, task: TaskData, train: np.ndarray, val: np.ndarray) -> MeanModel:
        rows = training_rows(task, train, self.label_mode)
        self.mean_ = float(task.labels(rows).mean())
        return self

    def predict(self, task: TaskData, rows: np.ndarray) -> np.ndarray:
        if self.mean_ is None:
            raise RuntimeError("model is not fitted")
        return np.full(len(rows), self.mean_)

    def save(self, directory: Path) -> None:
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "model.json").write_text(
            json.dumps({"mean": self.mean_, "label_mode": self.label_mode}), encoding="utf-8"
        )

    @classmethod
    def load(cls, directory: Path) -> MeanModel:
        payload = json.loads((directory / "model.json").read_text(encoding="utf-8"))
        model = cls(payload["label_mode"])
        model.mean_ = payload["mean"]
        return model


class AdditiveBiasModel(Model):
    """``y = mu + b_drug + b_protein`` with shrinkage ``lam``, fitted by alternating updates.

    Entities are keyed by their *group* (connectivity block / MMseqs2 cluster), the same keys the
    splits hold out, so an unseen group is exactly an entity with no learned bias.
    """

    family: ClassVar[str] = "bias"
    DRUG_KEY = "drug_group"
    PROTEIN_KEY = "protein_group"
    _SWEEPS = 25

    def __init__(self, label_mode: str = "plain", lam: float = 1.0, **hparams) -> None:
        super().__init__(label_mode, lam=lam, **hparams)
        self.lam = float(lam)
        self.mu_: float | None = None
        self.drug_bias_: dict[str, float] = {}
        self.protein_bias_: dict[str, float] = {}

    @staticmethod
    def _shrunk_means(keys: np.ndarray, residual: np.ndarray, lam: float) -> dict[str, float]:
        sums: dict[str, float] = {}
        counts: dict[str, int] = {}
        for key, value in zip(keys.tolist(), residual.tolist(), strict=True):
            sums[key] = sums.get(key, 0.0) + value
            counts[key] = counts.get(key, 0) + 1
        return {key: sums[key] / (counts[key] + lam) for key in sums}

    def fit(self, task: TaskData, train: np.ndarray, val: np.ndarray) -> AdditiveBiasModel:
        rows = training_rows(task, train, self.label_mode)
        y = task.labels(rows)
        drugs = task.group(self.DRUG_KEY, rows).astype(str)
        proteins = task.group(self.PROTEIN_KEY, rows).astype(str)
        self.mu_ = float(y.mean())
        db: dict[str, float] = {}
        pb: dict[str, float] = {}
        for _ in range(self._SWEEPS):
            drug_term = np.array([db.get(k, 0.0) for k in drugs])
            pb = self._shrunk_means(proteins, y - self.mu_ - drug_term, self.lam)
            protein_term = np.array([pb.get(k, 0.0) for k in proteins])
            db = self._shrunk_means(drugs, y - self.mu_ - protein_term, self.lam)
        self.drug_bias_, self.protein_bias_ = db, pb
        return self

    def predict(self, task: TaskData, rows: np.ndarray) -> np.ndarray:
        if self.mu_ is None:
            raise RuntimeError("model is not fitted")
        drugs = task.group(self.DRUG_KEY, rows).astype(str)
        proteins = task.group(self.PROTEIN_KEY, rows).astype(str)
        return (
            self.mu_
            + np.array([self.drug_bias_.get(k, 0.0) for k in drugs])
            + np.array([self.protein_bias_.get(k, 0.0) for k in proteins])
        )

    def save(self, directory: Path) -> None:
        directory.mkdir(parents=True, exist_ok=True)
        payload = {
            "mu": self.mu_,
            "lam": self.lam,
            "label_mode": self.label_mode,
            "drug_bias": self.drug_bias_,
            "protein_bias": self.protein_bias_,
        }
        (directory / "model.json").write_text(json.dumps(payload, sort_keys=True), encoding="utf-8")

    @classmethod
    def load(cls, directory: Path) -> AdditiveBiasModel:
        payload = json.loads((directory / "model.json").read_text(encoding="utf-8"))
        model = cls(payload["label_mode"], lam=payload["lam"])
        model.mu_ = payload["mu"]
        model.drug_bias_ = payload["drug_bias"]
        model.protein_bias_ = payload["protein_bias"]
        return model
