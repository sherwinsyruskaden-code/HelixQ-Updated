"""Train and validate the per-target affinity models for the demonstration targets.

Run after scripts/build_target_data.py. CPU only; one target at a time; prints the validation
summary (scaffold-grouped cross-validation) and writes runs/targets/<key>/{model.joblib,metrics.json}.
Usage: python scripts/train_target_models.py [target_key ...]
"""

from __future__ import annotations

import logging
import sys

import pandas as pd

from affinitylens.discovery import evidence, targetmodel, targets

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")

if __name__ == "__main__":
    wanted = set(sys.argv[1:])
    for t in targets.load_demos():
        if wanted and t.key not in wanted:
            continue
        if not evidence.available(t):
            print(t.key, "no curated data; run scripts/build_target_data.py", flush=True)
            continue
        df = pd.read_parquet(evidence.DATA / f"{t.key}.parquet")
        model = targetmodel.train(df, key=t.key)
        model.meta["n_compounds"] = len(df)
        targetmodel.save(model, t.key)
        m = model.metrics
        print(
            t.key,
            len(df),
            m["status"],
            f"rho={m['spearman']:.2f}",
            f"rmse={m['rmse']:.2f}",
            flush=True,
        )
