"""Neural affinity models on the Phase 3 feature set: an MLP and a two-tower network.

Both train on standardised features, use bf16 autocast on CUDA, early-stop on validation loss and
are seeded. The ``tobit`` label mode is the censoring-aware option for Davis: an exact pair
contributes a Gaussian negative log-likelihood, a censored pair (true pKd below the bound)
contributes ``-log Phi((bound - mu) / sigma)``. ``sigma`` is a fixed hyperparameter, not learned,
so the loss cannot be gamed by inflating it.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any, ClassVar

import numpy as np
import torch
from torch import nn

from affinitylens.device import autocast, get_device
from affinitylens.models.base import Model, TaskData, training_rows

log = logging.getLogger(__name__)

#: Strict upper bound of a censored Davis pKd.
CENSORING_BOUND_PKD = 5.0


class _MLP(nn.Module):
    def __init__(self, n_in: int, hidden: tuple[int, ...], dropout: float) -> None:
        super().__init__()
        layers: list[nn.Module] = []
        width = n_in
        for h in hidden:
            layers += [nn.Linear(width, h), nn.ReLU(), nn.Dropout(dropout)]
            width = h
        self.body = nn.Sequential(*layers)
        self.out_features = width

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.body(x)


class _Net(nn.Module):
    """``tower=False``: one MLP on the concatenated features. ``True``: one MLP per entity."""

    def __init__(self, n_drug: int, n_total: int, tower: bool, width: int, dropout: float) -> None:
        super().__init__()
        self.n_drug = n_drug
        self.tower = tower
        if tower:
            self.drug = _MLP(n_drug, (width, width // 2), dropout)
            self.protein = _MLP(n_total - n_drug, (width, width // 2), dropout)
            self.head = nn.Sequential(
                nn.Linear(self.drug.out_features * 2, width // 2),
                nn.ReLU(),
                nn.Linear(width // 2, 1),
            )
        else:
            self.body = _MLP(n_total, (width, width // 2), dropout)
            self.head = nn.Linear(self.body.out_features, 1)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        if self.tower:
            z = torch.cat([self.drug(x[:, : self.n_drug]), self.protein(x[:, self.n_drug :])], 1)
        else:
            z = self.body(x)
        return self.head(z).squeeze(-1)


def _loss(
    mode: str, pred: torch.Tensor, y: torch.Tensor, censored: torch.Tensor, sigma: float
) -> torch.Tensor:
    if mode != "tobit":
        return torch.mean((pred - y) ** 2)
    z_exact = (y - pred) / sigma
    nll_exact = 0.5 * z_exact**2
    nll_cens = -torch.special.log_ndtr((CENSORING_BOUND_PKD - pred) / sigma)
    return torch.mean(torch.where(censored, nll_cens, nll_exact))


class NeuralModel(Model):
    family: ClassVar[str] = "neural"
    TOWER: ClassVar[bool] = False

    DEFAULTS: ClassVar[dict[str, float]] = {
        "width": 512,
        "dropout": 0.2,
        "lr": 1e-3,
        "weight_decay": 1e-4,
        "batch_size": 512,
        "max_epochs": 60,
        "patience": 8,
        "sigma": 1.0,
        "seed": 0,
    }

    def __init__(self, label_mode: str = "plain", **hparams: Any) -> None:
        super().__init__(label_mode, **hparams)
        if label_mode == "aft":
            raise ValueError("neural models use the tobit label mode, not aft")
        self.net_: _Net | None = None
        self.mean_: np.ndarray | None = None
        self.std_: np.ndarray | None = None
        self.y_offset_: float = 0.0
        self.dims_: tuple[int, int] | None = None
        self.epochs_: int | None = None

    def _s(self, name: str):
        return self.hparams.get(name, self.DEFAULTS[name])

    @property
    def n_params(self) -> int | None:
        return None if self.net_ is None else sum(p.numel() for p in self.net_.parameters())

    @staticmethod
    def _device() -> torch.device:
        return get_device()

    def _tensor(self, task: TaskData, rows: np.ndarray, device: torch.device) -> torch.Tensor:
        x = (task.features.rows(rows) - self.mean_) / self.std_
        return torch.from_numpy(x.astype(np.float32)).to(device)

    def _forward(self, x: torch.Tensor, device: torch.device) -> torch.Tensor:
        with autocast(device):
            out = self.net_(x)
        return out.float() + self.y_offset_

    def fit(self, task: TaskData, train: np.ndarray, val: np.ndarray) -> NeuralModel:
        seed = int(self._s("seed"))
        torch.manual_seed(seed)
        np.random.seed(seed)
        device = self._device()
        log.info("training %s on %s", self.family, device)
        fit_rows = training_rows(task, train, self.label_mode)
        watch_rows = training_rows(task, val, self.label_mode)

        raw = task.features.rows(fit_rows)
        self.mean_ = raw.mean(0)
        self.std_ = np.where(raw.std(0) < 1e-6, 1.0, raw.std(0)).astype(np.float32)
        self.y_offset_ = float(task.labels(fit_rows).mean())
        self.dims_ = (task.features.n_drug_features, task.features.n_features)
        self.net_ = _Net(
            *self.dims_, self.TOWER, int(self._s("width")), float(self._s("dropout"))
        ).to(device)

        def to_t(rows: np.ndarray):
            y = torch.from_numpy(task.labels(rows).astype(np.float32)).to(device)
            c = torch.from_numpy(task.censored(rows)).to(device)
            return self._tensor(task, rows, device), y, c

        x_tr, y_tr, c_tr = to_t(fit_rows)
        x_va, y_va, c_va = to_t(watch_rows)
        sigma = float(self._s("sigma"))
        opt = torch.optim.AdamW(
            self.net_.parameters(),
            lr=float(self._s("lr")),
            weight_decay=float(self._s("weight_decay")),
        )
        gen = torch.Generator(device="cpu").manual_seed(seed)
        batch = int(self._s("batch_size"))
        best, best_state, stale = float("inf"), None, 0
        for epoch in range(int(self._s("max_epochs"))):
            self.net_.train()
            order = torch.randperm(len(x_tr), generator=gen).to(device)
            for start in range(0, len(order), batch):
                idx = order[start : start + batch]
                opt.zero_grad(set_to_none=True)
                pred = self._forward(x_tr[idx], device)
                _loss(self.label_mode, pred, y_tr[idx], c_tr[idx], sigma).backward()
                opt.step()
            self.net_.eval()
            with torch.no_grad():
                val_loss = float(
                    _loss(self.label_mode, self._forward(x_va, device), y_va, c_va, sigma)
                )
            if val_loss < best - 1e-5:
                best, stale, self.epochs_ = val_loss, 0, epoch + 1
                best_state = {k: v.detach().clone() for k, v in self.net_.state_dict().items()}
            else:
                stale += 1
                if stale >= int(self._s("patience")):
                    break
        self.net_.load_state_dict(best_state)
        self.net_.eval()
        return self

    def predict(self, task: TaskData, rows: np.ndarray) -> np.ndarray:
        if self.net_ is None:
            raise RuntimeError("model is not fitted")
        device = next(self.net_.parameters()).device
        out: list[np.ndarray] = []
        with torch.no_grad():
            for start in range(0, len(rows), 8192):
                x = self._tensor(task, rows[start : start + 8192], device)
                out.append(self._forward(x, device).cpu().numpy())
        return np.concatenate(out).astype(np.float64)

    def predict_mc(
        self, task: TaskData, rows: np.ndarray, n_samples: int = 30, seed: int = 0
    ) -> np.ndarray:
        """Monte-Carlo dropout: ``(n_samples, len(rows))`` predictions with dropout left on.

        The network has no batch-norm, so switching to train mode only activates dropout. The
        original eval mode is restored afterwards.
        """
        if self.net_ is None:
            raise RuntimeError("model is not fitted")
        device = next(self.net_.parameters()).device
        gen = torch.Generator(device="cpu").manual_seed(seed)
        draws = np.empty((n_samples, len(rows)))
        self.net_.train()
        try:
            with torch.no_grad():
                for start in range(0, len(rows), 8192):
                    x = self._tensor(task, rows[start : start + 8192], device)
                    for t in range(n_samples):
                        torch.manual_seed(int(torch.randint(0, 2**31 - 1, (1,), generator=gen)))
                        draws[t, start : start + len(x)] = self._forward(x, device).cpu().numpy()
        finally:
            self.net_.eval()
        return draws

    def save(self, directory: Path) -> None:
        directory.mkdir(parents=True, exist_ok=True)
        torch.save(self.net_.state_dict(), directory / "weights.pt")
        np.savez(directory / "scaler.npz", mean=self.mean_, std=self.std_)
        meta = {
            "label_mode": self.label_mode,
            "hparams": self.hparams,
            "y_offset": self.y_offset_,
            "dims": list(self.dims_),
            "epochs": self.epochs_,
            "tower": self.TOWER,
        }
        (directory / "meta.json").write_text(json.dumps(meta, sort_keys=True), encoding="utf-8")

    @classmethod
    def load(cls, directory: Path) -> NeuralModel:
        meta = json.loads((directory / "meta.json").read_text(encoding="utf-8"))
        model = cls(meta["label_mode"], **meta["hparams"])
        scaler = np.load(directory / "scaler.npz")
        model.mean_, model.std_ = scaler["mean"], scaler["std"]
        model.y_offset_ = meta["y_offset"]
        model.dims_ = tuple(meta["dims"])
        model.epochs_ = meta["epochs"]
        device = cls._device()
        model.net_ = _Net(
            *model.dims_, cls.TOWER, int(model._s("width")), float(model._s("dropout"))
        ).to(device)
        model.net_.load_state_dict(torch.load(directory / "weights.pt", map_location=device))
        model.net_.eval()
        return model


class MLPModel(NeuralModel):
    family: ClassVar[str] = "mlp"
    TOWER: ClassVar[bool] = False


class TwoTowerModel(NeuralModel):
    family: ClassVar[str] = "twotower"
    TOWER: ClassVar[bool] = True
