"""Error analysis and TreeSHAP on the frozen test predictions (reports/final/explain.json)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from affinitylens.data.prepare import LABEL_COLUMN, load_prepared, load_split
from affinitylens.explain.analysis import (
    band_table,
    feature_names,
    morgan_bits,
    novelty_table,
    shap_blocks,
)
from affinitylens.models import XGBModel
from affinitylens.stats import pair_losses
from affinitylens.train.experiment import load_experiment
from affinitylens.train.runner import build_task

DATA, RUNS = Path("data"), Path("runs")
out: dict = {}
cfg = load_experiment(Path("configs/classical.yaml"))
for dataset in ("davis", "kiba"):
    prepared = load_prepared(dataset, DATA / "processed")
    inter, drugs = prepared.interactions, prepared.drugs
    label = inter[LABEL_COLUMN[dataset]].to_numpy(float)
    cens = inter["censored"].to_numpy(bool) if dataset == "davis" else None
    bits = morgan_bits(drugs["smiles_canonical"].tolist())
    drug_pos = {d: i for i, d in enumerate(drugs["drug_id"])}
    d_idx = inter["drug_id"].map(drug_pos).to_numpy()
    res: dict = {"novelty": {}, "bands": {}, "shap": {}}
    for row in ("xgb", "twotower"):
        for split in ("cold_drug", "scaffold"):
            pred = pd.read_parquet(RUNS / "predictions" / dataset / f"{row}__{split}.parquet")
            plan = load_split(dataset, split, DATA / "processed")
            sims, sqs, ys = [], [], []
            for fe in plan["fold_indices"]:
                t = pred[(pred.part == "test") & (pred.fold == fe["fold"])].sort_values("row_idx")
                idx = t.row_idx.to_numpy()
                train_drugs = np.unique(d_idx[np.asarray(fe["train"])])
                from affinitylens.explain.analysis import tanimoto_nearest

                sims.append(tanimoto_nearest(bits[d_idx[idx]], bits[train_drugs]))
                loss = pair_losses(
                    label[idx], t.pred.to_numpy(), cens[idx] if cens is not None else None
                )
                sqs.append(loss["c_sq"] if cens is not None else loss["sq"])
                ys.append(label[idx])
            sim, sq, y = map(np.concatenate, (sims, sqs, ys))
            res["novelty"][f"{row}/{split}"] = novelty_table(sim, sq).astype(str).to_dict("records")
            res["novelty"][f"{row}/{split}/corr_sim_vs_loss"] = float(np.corrcoef(sim, sq)[0, 1])
        pred = pd.read_parquet(RUNS / "predictions" / dataset / f"{row}__random_pair.parquet")
        t = pred[pred.part == "test"].sort_values("row_idx")
        idx = t.row_idx.to_numpy()
        loss = pair_losses(label[idx], t.pred.to_numpy(), cens[idx] if cens is not None else None)
        res["bands"][f"{row}/random_pair"] = (
            band_table(label[idx], loss["c_sq"] if cens is not None else loss["sq"])
            .astype(str)
            .to_dict("records")
        )
    # TreeSHAP on the XGBoost model of fold 0, over its test rows.
    task = build_task(dataset, DATA, cfg)
    names = feature_names()
    for split in ("random_pair", "cold_drug", "cold_protein"):
        model = XGBModel.load(RUNS / "models" / dataset / "xgb" / f"{split}_fold0")
        fe = load_split(dataset, split, DATA / "processed")["fold_indices"][0]
        rows = np.asarray(fe["test"])[:3000]
        res["shap"][split] = shap_blocks(model.booster_, task.features.rows(rows), names)
    out[dataset] = res
Path("reports/final/explain.json").write_text(
    json.dumps(out, indent=2, default=float), encoding="utf-8"
)
print("ok")
