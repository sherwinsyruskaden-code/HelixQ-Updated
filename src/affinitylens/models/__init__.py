"""Predictive models behind one interface.

Status: IMPLEMENTED. Phase 3: mean, additive-bias, ridge and XGBoost baselines. Phase 5: MLP and
two-tower networks (bf16 autocast, optional Tobit censoring loss). The GNN (Phase 7) is
conditional on a validation gate.

The neural families need PyTorch, which lives in the optional ``ml`` dependency layer; without it
they are simply absent from ``MODEL_FAMILIES`` rather than failing at import.
"""

from importlib.util import find_spec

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

if find_spec("torch") is not None:
    from affinitylens.models.gnn import GNNModel
    from affinitylens.models.neural import MLPModel, TwoTowerModel

    MODEL_FAMILIES |= {"mlp": MLPModel, "twotower": TwoTowerModel, "gnn": GNNModel}
    __all__ += ["GNNModel", "MLPModel", "TwoTowerModel"]
