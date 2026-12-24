"""Predictive models behind one interface.

Status: IMPLEMENTED (Phase 3) for the mean, additive-bias, ridge and XGBoost baselines. Neural
models arrive in Phase 5; the GNN (Phase 7) is conditional on a validation gate.
"""

from affinitylens.models.base import LABEL_MODES, Model, TaskData, training_rows
from affinitylens.models.baselines import AdditiveBiasModel, MeanModel
from affinitylens.models.classical import RidgeModel, XGBModel

MODEL_FAMILIES: dict[str, type[Model]] = {
    "mean": MeanModel,
    "bias": AdditiveBiasModel,
    "ridge": RidgeModel,
    "xgboost": XGBModel,
}

__all__ = [
    "LABEL_MODES",
    "MODEL_FAMILIES",
    "AdditiveBiasModel",
    "MeanModel",
    "Model",
    "RidgeModel",
    "TaskData",
    "XGBModel",
    "training_rows",
]
