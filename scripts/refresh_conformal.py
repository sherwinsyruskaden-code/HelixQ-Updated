"""Recompute the validation record (including domain-aware interval widths) of saved target models.

Re-runs the same scaffold-grouped cross-validation with the same seed on the stored curated data
and writes the result into the saved model and its ``metrics.json``. The ensemble members are not
retrained, so predictions do not change; only the recorded intervals and validation numbers do.
"""

from __future__ import annotations

import json
import sys

import pandas as pd

from affinitylens.discovery import targetmodel as tm
from affinitylens.discovery.sources import ROOT


def main(keys: list[str]) -> None:
    for key in keys:
        model = tm.load(key)
        if model is None:
            print(f"{key}: no saved model, skipped")
            continue
        df = pd.read_parquet(ROOT / "data" / "processed" / "targets" / f"{key}.parquet")
        old = model.metrics
        new = tm.cross_validate(df, seed=model.meta.get("seed", 0))
        drift = abs(new["spearman"] - old["spearman"])
        print(f"{key}: spearman {old['spearman']:.4f} -> {new['spearman']:.4f} (drift {drift:.4f})")
        if drift > 0.01 or new["status"] != old["status"]:
            print(f"{key}: validation changed materially, not overwriting")
            continue
        model.metrics = new
        if "provenance" not in model.meta and model.meta.get("n_compounds") == len(df):
            # the checkpoint predates provenance records; they describe the data it matches now
            model.meta["provenance"] = tm.provenance(
                df, key=key, seed=model.meta.get("seed", 0), after_training=True
            )
        tm.save(model, key)
        print(json.dumps({k: new[k] for k in new if "half_width" in k}))


if __name__ == "__main__":
    main(
        sys.argv[1:] or ["covid19_mpro", "hiv_protease", "alzheimers_ache", "cancer_egfr", "p24941"]
    )
