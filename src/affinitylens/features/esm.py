"""Frozen ESM-2 protein embeddings, cached once per sequence set.

Method (fixed before any model comparison; see ``docs/ESM2.md``):

* Encoder: a pinned ``facebook/esm2_*`` checkpoint (``SPECS``: 35M, plus 150M as a comparison),
  safetensors weights, frozen, evaluated in fp16 on CUDA when available.
* **Long sequences**: ESM-2 accepts at most 1,022 residues (1,024 tokens with CLS and EOS).
  Longer sequences are cut into windows of 1,022 residues with stride 511. Each residue's
  embedding is the *average over every window covering it*, so no residue is dropped and
  window edges (where context is one-sided) are down-weighted by overlap.
* Pooling: mean of the residue embeddings (CLS/EOS excluded), ``spec.dim`` dims (480 for 35M,
  640 for 150M).
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

MAX_RESIDUES = 1022
STRIDE = 511


@dataclass(frozen=True, slots=True)
class EsmSpec:
    """A pinned ESM-2 checkpoint: repository, exact revision and the safetensors digest."""

    kind: str
    repo: str
    revision: str
    dim: int
    safetensors_sha256: str

    @property
    def directory(self) -> Path:
        return Path("data/external") / self.repo.split("/")[1]


SPECS: dict[str, EsmSpec] = {
    "esm2_35m": EsmSpec(
        "esm2_35m", "facebook/esm2_t12_35M_UR50D", "6fbf070e65b0b7291e7bbcd451118c216cff79d8",
        480, "e35647818e0e064351d4531ed480d225a002567b4b2b93ad3a9246d753150fc0",
    ),
    "esm2_150m": EsmSpec(
        "esm2_150m", "facebook/esm2_t30_150M_UR50D", "a695f6045e2e32885fa60af20c13cb35398ce30c",
        640, "c3f1da8aea53bddd32c246c86168c23b9fd72341fb9db9a94436f855f5053566",
    ),
}  # fmt: skip

#: Maps a residue string (<= MAX_RESIDUES) to an array of shape (len, dim).
Encoder = Callable[[str], np.ndarray]


def window_starts(length: int, window: int = MAX_RESIDUES, stride: int = STRIDE) -> list[int]:
    """Start offsets of overlapping windows covering ``length`` residues (last one flush right)."""
    if length <= window:
        return [0]
    starts = list(range(0, length - window + 1, stride))
    if starts[-1] + window < length:
        starts.append(length - window)
    return starts


def pool_sequence(
    sequence: str, encode: Encoder, window: int = MAX_RESIDUES, stride: int = STRIDE
) -> np.ndarray:
    """Mean over residues of the overlap-averaged residue embeddings."""
    total: np.ndarray | None = None
    counts = np.zeros(len(sequence), dtype=np.float64)
    for start in window_starts(len(sequence), window, stride):
        chunk = encode(sequence[start : start + window])
        if total is None:
            total = np.zeros((len(sequence), chunk.shape[1]), dtype=np.float64)
        total[start : start + len(chunk)] += chunk
        counts[start : start + len(chunk)] += 1.0
    if total is None or (counts == 0).any():
        raise ValueError("windows do not cover the sequence")
    return (total / counts[:, None]).mean(axis=0)


def _load_encoder(model_dir: Path) -> Encoder:
    import torch
    from transformers import AutoTokenizer, EsmModel

    from affinitylens.device import get_device

    device = get_device()
    dtype = torch.float16 if device.type == "cuda" else torch.float32
    tokenizer = AutoTokenizer.from_pretrained(str(model_dir), local_files_only=True)
    model = EsmModel.from_pretrained(
        str(model_dir), local_files_only=True, dtype=dtype, add_pooling_layer=False
    )
    model.to(device).eval()

    @torch.no_grad()
    def encode(residues: str) -> np.ndarray:
        batch = tokenizer(residues, return_tensors="pt").to(device)
        hidden = model(**batch).last_hidden_state[0, 1:-1]  # drop CLS and EOS
        return hidden.float().cpu().numpy()

    return encode


_ENCODERS: dict[tuple[str, str], Encoder] = {}


def cached_encoder(model_dir: Path) -> Encoder:
    """One resident encoder per (weights, device); a device change drops the old one first."""
    from affinitylens import device as dev
    from affinitylens.device import get_device

    key = (str(model_dir), str(get_device()))
    if key not in _ENCODERS:
        _ENCODERS.clear()
        dev.release()
        _ENCODERS[key] = _load_encoder(model_dir)
    return _ENCODERS[key]


def esm2_embeddings(sequences: Sequence[str], spec: EsmSpec = SPECS["esm2_35m"]) -> np.ndarray:
    """One float32 vector (``spec.dim``) per sequence, in order."""
    model_dir = spec.directory
    if not (model_dir / "model.safetensors").is_file():
        raise FileNotFoundError(
            f"{model_dir}/model.safetensors missing; run scripts/fetch_esm2.py {spec.kind}"
        )
    encode = cached_encoder(model_dir)
    return np.stack([pool_sequence(s, encode) for s in sequences]).astype(np.float32)
