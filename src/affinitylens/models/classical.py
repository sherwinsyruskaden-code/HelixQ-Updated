"""Feature-based classical models: ridge regression and gradient-boosted trees.

XGBoost supports three label modes. ``aft`` is the censoring-aware one: it fits an accelerated
failure-time model on Kd (nM) with a log-normal error, so a censored Davis pair enters as the
interval ``Kd in (10,000, inf)`` instead of as a fabricated exact value. This is the Tobit model
on log Kd, with trees as the mean function.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import ClassVar

import joblib
import numpy as np
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from affinitylens.models.base import CEILING_KD_NM, Model, TaskData, training_rows


class RidgeModel(Model):
    family: ClassVar[str] = "ridge"

    def __init__(self, label_mode: str = "plain", alpha: float = 10.0, **hparams) -> None:
        super().__init__(label_mode, alpha=alpha, **hparams)
        self.pipeline_ = None

    def fit(self, task: TaskData, train: np.ndarray, val: np.ndarray) -> RidgeModel:
        if self.label_mode in ("aft", "tobit"):
            raise ValueError("ridge has no censored-label mode; use plain or exact_only")
        rows = training_rows(task, train, self.label_mode)
        self.pipeline_ = make_pipeline(StandardScaler(), Ridge(alpha=self.hparams["alpha"]))
        self.pipeline_.fit(task.features.rows(rows), task.labels(rows))
        return self

    def predict(self, task: TaskData, rows: np.ndarray) -> np.ndarray:
        if self.pipeline_ is None:
            raise RuntimeError("model is not fitted")
        return self.pipeline_.predict(task.features.rows(rows)).astype(np.float64)

    def save(self, directory: Path) -> None:
        directory.mkdir(parents=True, exist_ok=True)
        joblib.dump({"pipeline": self.pipeline_, "label_mode": self.label_mode,
                     "hparams": self.hparams}, directory / "model.joblib")  # fmt: skip

    @classmethod
    def load(cls, directory: Path) -> RidgeModel:
        payload = joblib.load(directory / "model.joblib")
        model = cls(payload["label_mode"], **payload["hparams"])
        model.pipeline_ = payload["pipeline"]
        return model


class XGBModel(Model):
    family: ClassVar[str] = "xgboost"

    DEFAULTS: ClassVar[dict[str, float]] = {
        "max_depth": 6,
        "eta": 0.1,
        "subsample": 0.8,
        "colsample_bytree": 0.4,
        "min_child_weight": 1.0,
        "reg_lambda": 1.0,
        "n_estimators": 800,
        "early_stopping_rounds": 30,
        "aft_scale": 2.0,
        "nthread": 8,
        "seed": 0,
    }

    def __init__(self, label_mode: str = "plain", **hparams) -> None:
        super().__init__(label_mode, **hparams)
        self.booster_ = None
        self.best_iteration_: int | None = None

    def _setting(self, name: str):
        return self.hparams.get(name, self.DEFAULTS[name])

    def _dmatrix(self, task: TaskData, rows: np.ndarray, *, with_labels: bool):
        import xgboost as xgb

        matrix = xgb.DMatrix(task.features.rows(rows), nthread=int(self._setting("nthread")))
        if not with_labels:
            return matrix
        if self.label_mode == "aft":
            kd = task.kd_nm(rows)
            censored = task.censored(rows)
            lower = np.where(censored, CEILING_KD_NM, kd)
            upper = np.where(censored, np.inf, kd)
            matrix.set_float_info("label_lower_bound", lower)
            matrix.set_float_info("label_upper_bound", upper)
        else:
            matrix.set_label(task.labels(rows))
        return matrix

    def _params(self) -> dict[str, object]:
        params: dict[str, object] = {
            "tree_method": "hist",
            "max_depth": int(self._setting("max_depth")),
            "eta": float(self._setting("eta")),
            "subsample": float(self._setting("subsample")),
            "colsample_bytree": float(self._setting("colsample_bytree")),
            "min_child_weight": float(self._setting("min_child_weight")),
            "reg_lambda": float(self._setting("reg_lambda")),
            "nthread": int(self._setting("nthread")),
            "seed": int(self._setting("seed")),
        }
        if self.label_mode == "aft":
            params |= {
                "objective": "survival:aft",
                "aft_loss_distribution": "normal",
                "aft_loss_distribution_scale": float(self._setting("aft_scale")),
                "eval_metric": "aft-nloglik",
            }
        else:
            params |= {"objective": "reg:squarederror", "eval_metric": "rmse"}
        return params

    def fit(self, task: TaskData, train: np.ndarray, val: np.ndarray) -> XGBModel:
        if self.label_mode == "tobit":
            raise ValueError("xgboost censoring uses the aft label mode, not tobit")
        import xgboost as xgb

        fit_rows = training_rows(task, train, self.label_mode)
        # Early stopping watches the validation split under the *same* label mode as training.
        watch_rows = training_rows(task, val, self.label_mode)
        dtrain = self._dmatrix(task, fit_rows, with_labels=True)
        dval = self._dmatrix(task, watch_rows, with_labels=True)
        self.booster_ = xgb.train(
            self._params(),
            dtrain,
            num_boost_round=int(self._setting("n_estimators")),
            evals=[(dval, "val")],
            early_stopping_rounds=int(self._setting("early_stopping_rounds")),
            verbose_eval=False,
        )
        self.best_iteration_ = int(self.booster_.best_iteration)
        return self

    def predict(self, task: TaskData, rows: np.ndarray) -> np.ndarray:
        import xgboost as xgb  # noqa: F401

        if self.booster_ is None:
            raise RuntimeError("model is not fitted")
        raw = self.booster_.predict(
            self._dmatrix(task, rows, with_labels=False),
            iteration_range=(0, (self.best_iteration_ or 0) + 1),
        ).astype(np.float64)
        if self.label_mode == "aft":
            # AFT predicts the median Kd in nM; convert back to pKd = -log10(Kd / 1e9).
            return 9.0 - np.log10(np.maximum(raw, 1e-9))
        return raw

    def save(self, directory: Path) -> None:
        directory.mkdir(parents=True, exist_ok=True)
        self.booster_.save_model(str(directory / "model.ubj"))
        (directory / "meta.json").write_text(
            json.dumps(
                {
                    "label_mode": self.label_mode,
                    "hparams": self.hparams,
                    "best_iteration": self.best_iteration_,
                },
                sort_keys=True,
            ),
            encoding="utf-8",
        )

    @classmethod
    def load(cls, directory: Path) -> XGBModel:
        import xgboost as xgb

        meta = json.loads((directory / "meta.json").read_text(encoding="utf-8"))
        model = cls(meta["label_mode"], **meta["hparams"])
        model.booster_ = xgb.Booster()
        model.booster_.load_model(str(directory / "model.ubj"))
        model.best_iteration_ = meta["best_iteration"]
        return model
