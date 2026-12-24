"""The model interface shared by every baseline, and the task data they are fitted on."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from pathlib import Path
from typing import Any, ClassVar

import numpy as np
import pandas as pd

from affinitylens.features.store import PairFeatures

#: Davis ceiling, in nM. A censored pair has a true Kd strictly greater than this.
CEILING_KD_NM = 10_000.0

LABEL_MODES = ("plain", "exact_only", "aft", "tobit")


@dataclass(frozen=True, slots=True)
class TaskData:
    """Everything a model may look at, addressed by interaction-row index.

    Models receive *indices* and read labels through this object, so a test fold's labels are
    simply never requested during development.
    """

    interactions: pd.DataFrame
    features: PairFeatures
    label_column: str
    censored_column: str | None = None
    kd_column: str | None = None
    drug_smiles: tuple[str, ...] | None = None  # in PairFeatures drug-entity order

    def labels(self, rows: np.ndarray) -> np.ndarray:
        return self.interactions[self.label_column].to_numpy(dtype=np.float64)[rows]

    def censored(self, rows: np.ndarray) -> np.ndarray:
        if self.censored_column is None:
            return np.zeros(len(rows), dtype=bool)
        return self.interactions[self.censored_column].to_numpy(dtype=bool)[rows]

    def kd_nm(self, rows: np.ndarray) -> np.ndarray:
        if self.kd_column is None:
            raise ValueError("this task has no Kd column; AFT training needs Kd in nM")
        return self.interactions[self.kd_column].to_numpy(dtype=np.float64)[rows]

    def group(self, column: str, rows: np.ndarray) -> np.ndarray:
        return self.interactions[column].to_numpy()[rows]


def training_rows(task: TaskData, rows: np.ndarray, label_mode: str) -> np.ndarray:
    """Rows a model is trained on under a label mode.

    ``plain``       every row, label taken at face value (for Davis this is the *legacy* protocol,
                    the ceiling treated as an exact pKd of 5.0)
    ``exact_only``  censored rows removed
    ``aft``         every row, censored rows entering as interval-censored labels (XGBoost)
    ``tobit``       every row, censored rows entering as a one-sided Gaussian likelihood (neural)
    """
    if label_mode not in LABEL_MODES:
        raise ValueError(f"unknown label mode {label_mode!r}; expected one of {LABEL_MODES}")
    if label_mode == "exact_only":
        return rows[~task.censored(rows)]
    return rows


class Model(ABC):
    """A fitted-on-demand predictor of the label column (pKd, or KIBA score)."""

    family: ClassVar[str]

    def __init__(self, label_mode: str = "plain", **hparams: Any) -> None:
        if label_mode not in LABEL_MODES:
            raise ValueError(f"unknown label mode {label_mode!r}")
        self.label_mode = label_mode
        self.hparams = dict(hparams)

    @abstractmethod
    def fit(self, task: TaskData, train: np.ndarray, val: np.ndarray) -> Model:
        """Fit on ``train``; ``val`` may drive early stopping but is never the test fold."""

    @abstractmethod
    def predict(self, task: TaskData, rows: np.ndarray) -> np.ndarray:
        """Predict the label for interaction rows."""

    @abstractmethod
    def save(self, directory: Path) -> None: ...

    @classmethod
    @abstractmethod
    def load(cls, directory: Path) -> Model: ...
