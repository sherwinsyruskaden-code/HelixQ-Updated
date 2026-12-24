"""Write reports/final/registry.json (validation-selected row per dataset and design)."""

import json
from pathlib import Path

from affinitylens.registry import build_registry

registry = build_registry(Path("runs"), Path("reports/final"))
Path("reports/final/registry.json").write_text(json.dumps(registry, indent=2), encoding="utf-8")
for ds in ("davis", "kiba"):
    print(ds, {d: e["row"] for d, e in registry[ds].items()})
