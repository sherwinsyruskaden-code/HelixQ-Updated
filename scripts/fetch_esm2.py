"""Download a frozen ESM-2 encoder once, safetensors only, and verify its SHA-256.

Usage: ``python scripts/fetch_esm2.py [esm2_35m|esm2_150m]``. Pickle-based ``pytorch_model.bin`` and
``tf_model.h5`` are deliberately never fetched: loading a pickle executes code. Revisions and
digests are pinned in ``affinitylens.features.esm.SPECS`` (inspected 2026-12-24: MIT licence,
ungated, repository now listed under the ``biohub`` organisation).
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

from huggingface_hub import snapshot_download

from affinitylens.features.esm import SPECS

FILES = ["config.json", "model.safetensors", "special_tokens_map.json", "tokenizer_config.json",
         "vocab.txt"]  # fmt: skip


def main(kind: str = "esm2_35m") -> int:
    spec = SPECS[kind]
    path = Path(
        snapshot_download(
            spec.repo, revision=spec.revision, allow_patterns=FILES, local_dir=spec.directory
        )
    )
    digest = hashlib.sha256((path / "model.safetensors").read_bytes()).hexdigest()
    if digest != spec.safetensors_sha256:
        print(f"error: model.safetensors digest {digest} != pinned {spec.safetensors_sha256}")
        return 2
    print(f"ok: {path} (model.safetensors sha256 verified)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(*sys.argv[1:]))
