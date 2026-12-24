"""A small GIN-style graph network for the drug, with a protein-vector tower (pure PyTorch).

No torch-geometric (ADR 0008). All drugs of the dataset are embedded in one batched forward pass
per step and indexed by pair; only drugs of training pairs receive gradient, and no normalisation
layer mixes statistics across molecules, so unseen drugs cannot leak through the shared pass.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, ClassVar

import numpy as np
import torch
from torch import nn

from affinitylens.features.graph import ATOM_DIM, MolGraphs, build_graphs
from affinitylens.models.base import Model, TaskData, training_rows
from affinitylens.models.neural import _MLP, _loss


class _GIN(nn.Module):
    def __init__(self, hidden: int, layers: int) -> None:
        super().__init__()
        self.inp = nn.Linear(ATOM_DIM, hidden)
        self.mlps = nn.ModuleList(
            nn.Sequential(nn.Linear(hidden, hidden), nn.ReLU(), nn.Linear(hidden, hidden))
            for _ in range(layers)
        )
        self.eps = nn.Parameter(torch.zeros(layers))
        self.out_features = 2 * hidden

    def forward(self, g: dict[str, torch.Tensor], n_mols: int) -> torch.Tensor:
        h = torch.relu(self.inp(g["x"]))
        for i, mlp in enumerate(self.mlps):
            agg = torch.zeros_like(h).index_add_(0, g["dst"], h[g["src"]])
            h = h + torch.relu(mlp((1 + self.eps[i]) * h + agg))
        total = torch.zeros(n_mols, h.shape[1], device=h.device, dtype=h.dtype).index_add_(
            0, g["mol"], h
        )
        count = torch.zeros(n_mols, device=h.device, dtype=h.dtype).index_add_(
            0, g["mol"], torch.ones(h.shape[0], device=h.device, dtype=h.dtype)
        )
        return torch.cat([total, total / count.clamp(min=1).unsqueeze(1)], dim=1)


class _GNNNet(nn.Module):
    def __init__(self, n_protein: int, hidden: int, layers: int, width: int, dropout: float):
        super().__init__()
        self.gin = _GIN(hidden, layers)
        self.protein = _MLP(n_protein, (width, width // 2), dropout)
        self.head = nn.Sequential(
            nn.Linear(self.gin.out_features + self.protein.out_features, width // 2),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(width // 2, 1),
        )

    def forward(self, g, n_mols, drug_idx, protein_x):
        drug = self.gin(g, n_mols)[drug_idx]
        return self.head(torch.cat([drug, self.protein(protein_x)], 1)).squeeze(-1)


class GNNModel(Model):
    family: ClassVar[str] = "gnn"
    DEFAULTS: ClassVar[dict[str, float]] = {
        "hidden": 96,
        "layers": 3,
        "width": 256,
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
        self.net_: _GNNNet | None = None
        self.n_protein_: int | None = None
        self.mean_: np.ndarray | None = None
        self.std_: np.ndarray | None = None
        self.y_offset_ = 0.0
        self.epochs_: int | None = None
        self._graphs: MolGraphs | None = None
        self._graph_cache: dict[str, torch.Tensor] | None = None

    def _s(self, name: str):
        return self.hparams.get(name, self.DEFAULTS[name])

    @property
    def n_params(self) -> int | None:
        return None if self.net_ is None else sum(p.numel() for p in self.net_.parameters())

    def _prepare_graphs(self, task: TaskData, device: torch.device) -> None:
        if task.drug_smiles is None:
            raise ValueError("GNN needs TaskData.drug_smiles")
        if self._graphs is None or self._graphs.n_mols != len(task.drug_smiles):
            self._graphs = build_graphs(task.drug_smiles)
        g = self._graphs
        self._graph_cache = {
            "x": torch.from_numpy(g.x).to(device),
            "src": torch.from_numpy(g.edge_src).to(device),
            "dst": torch.from_numpy(g.edge_dst).to(device),
            "mol": torch.from_numpy(g.node_mol).to(device),
        }

    def _forward(self, task, rows, device, train_tensors=None):
        drug_idx = torch.from_numpy(task.features.drug_entity(rows)).to(device)
        px = (task.features.protein_block(rows) - self.mean_) / self.std_
        px = torch.from_numpy(px.astype(np.float32)).to(device)
        with torch.autocast(device.type, dtype=torch.bfloat16, enabled=device.type == "cuda"):
            out = self.net_(self._graph_cache, self._graphs.n_mols, drug_idx, px)
        return out.float() + self.y_offset_

    def fit(self, task: TaskData, train: np.ndarray, val: np.ndarray) -> GNNModel:
        seed = int(self._s("seed"))
        torch.manual_seed(seed)
        np.random.seed(seed)
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        fit_rows = training_rows(task, train, self.label_mode)
        watch_rows = training_rows(task, val, self.label_mode)
        self._prepare_graphs(task, device)
        raw = task.features.protein_block(fit_rows)
        self.mean_ = raw.mean(0)
        self.std_ = np.where(raw.std(0) < 1e-6, 1.0, raw.std(0)).astype(np.float32)
        self.y_offset_ = float(task.labels(fit_rows).mean())
        self.n_protein_ = raw.shape[1]
        self.net_ = _GNNNet(
            self.n_protein_,
            int(self._s("hidden")),
            int(self._s("layers")),
            int(self._s("width")),
            float(self._s("dropout")),
        ).to(device)

        def targets(rows):
            y = torch.from_numpy(task.labels(rows).astype(np.float32)).to(device)
            return y, torch.from_numpy(task.censored(rows)).to(device)

        y_tr, c_tr = targets(fit_rows)
        y_va, c_va = targets(watch_rows)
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
            order = torch.randperm(len(fit_rows), generator=gen).numpy()
            for start in range(0, len(order), batch):
                sel = order[start : start + batch]
                opt.zero_grad(set_to_none=True)
                pred = self._forward(task, fit_rows[sel], device)
                sel_t = torch.from_numpy(sel).to(device)
                _loss(self.label_mode, pred, y_tr[sel_t], c_tr[sel_t], sigma).backward()
                opt.step()
            self.net_.eval()
            with torch.no_grad():
                val_loss = float(
                    _loss(
                        self.label_mode,
                        self._forward(task, watch_rows, device),
                        y_va,
                        c_va,
                        sigma,
                    )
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
        if self._graph_cache is None:
            self._prepare_graphs(task, device)
        out = []
        with torch.no_grad():
            for start in range(0, len(rows), 8192):
                out.append(self._forward(task, rows[start : start + 8192], device).cpu().numpy())
        return np.concatenate(out).astype(np.float64)

    def save(self, directory: Path) -> None:
        directory.mkdir(parents=True, exist_ok=True)
        torch.save(self.net_.state_dict(), directory / "weights.pt")
        np.savez(directory / "scaler.npz", mean=self.mean_, std=self.std_)
        meta = {
            "label_mode": self.label_mode,
            "hparams": self.hparams,
            "y_offset": self.y_offset_,
            "n_protein": self.n_protein_,
            "epochs": self.epochs_,
            "n_params": self.n_params,
        }
        (directory / "meta.json").write_text(json.dumps(meta, sort_keys=True), encoding="utf-8")

    @classmethod
    def load(cls, directory: Path) -> GNNModel:
        meta = json.loads((directory / "meta.json").read_text(encoding="utf-8"))
        model = cls(meta["label_mode"], **meta["hparams"])
        scaler = np.load(directory / "scaler.npz")
        model.mean_, model.std_ = scaler["mean"], scaler["std"]
        model.y_offset_, model.n_protein_, model.epochs_ = (
            meta["y_offset"],
            meta["n_protein"],
            meta["epochs"],
        )
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        model.net_ = _GNNNet(
            model.n_protein_,
            int(model._s("hidden")),
            int(model._s("layers")),
            int(model._s("width")),
            float(model._s("dropout")),
        ).to(device)
        model.net_.load_state_dict(torch.load(directory / "weights.pt", map_location=device))
        model.net_.eval()
        return model
