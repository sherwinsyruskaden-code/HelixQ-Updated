"""Export real AffinityLens results as JSON for the static frontend design prototypes.

Reads the newest saved discovery run per demonstration target (runs/discovery/), the per-target
model metrics (runs/targets/) and the experimental structure of the target (RCSB), and writes
frontend/concepts/shared/data.json and data.js. Nothing is invented: every number comes from those
files. Run once after `scripts/train_target_models.py` and a discovery run.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from affinitylens.discovery import protein, structures, targets
from affinitylens.discovery.sources import ROOT
from affinitylens.ui import chem, viewer

OUT = ROOT / "frontend" / "concepts" / "shared"


def newest_run(key: str) -> Path | None:
    runs = sorted((ROOT / "runs" / "discovery").glob(f"{key}-*"))
    runs = [r for r in runs if (r / "shortlist.csv").exists()]
    return runs[-1] if runs else None


def candidate(row: pd.Series) -> dict:
    mol = viewer.build_molecule(row.smiles, n_confs=3)
    return {
        "id": row.candidate_id, "rank": int(row["rank"]), "smiles": row.smiles,
        "pred": round(float(row.pred), 2), "low": round(float(row.low), 2),
        "high": round(float(row.high), 2), "spread": round(float(row.spread), 3),
        "novelty": row.novelty, "feasibility": row.feasibility,
        "sa": round(float(row.sa_score), 2), "qed": round(float(row.qed), 2),
        "mw": round(float(row.mol_weight)), "logp": round(float(row.logp), 1),
        "tpsa": round(float(row.tpsa)), "method": row.method, "why": row.why,
        "nearest_training_similarity": round(float(row.nearest_training_similarity), 2),
        "nearest_shortlisted_similarity": round(float(row.nearest_shortlisted_similarity), 2),
        "svg": chem.depiction_svg(row.smiles, (360, 260)),
        "conformer": mol,
    }  # fmt: skip


def main() -> None:
    demos = {t.key: t for t in targets.load_demos()}
    out: dict = {
        "note": "Real AffinityLens outputs. Predictions are model estimates, conformers are computed "
        "shapes (not binding poses), 'potentially novel' means not found in the databases searched.",
        "targets": [],
    }
    for key, t in demos.items():
        run = newest_run(key)
        if run is None:
            continue
        meta = json.loads((run / "run.json").read_text())
        metrics = json.loads((ROOT / "runs" / "targets" / key / "metrics.json").read_text())
        sl = pd.read_csv(run / "shortlist.csv")
        for col in ("warnings", "novelty_checked"):
            if col in sl:
                sl[col] = sl[col].astype(str)
        entry = {
            "key": key, "disease": t.disease.split(" (")[0], "name": t.name, "organism": t.organism,
            "accession": t.accession, "chembl": t.chembl_target, "rationale": t.rationale,
            "profile": protein.profile(t.sequence),
            "stages": meta["stages"], "evidence": meta["evidence"],
            "model": {
                k: metrics[k]
                for k in ("n_compounds", "spearman", "spearman_ci", "rmse", "rmse_ci",
                          "rmse_train_mean_baseline", "rmse_nearest_neighbour_baseline",
                          "beats_nearest_neighbour", "status")
            },
            "unit": "p" + meta["evidence"]["measurement"], "run": run.name,
            "candidates": [candidate(r) for _, r in sl.iterrows()],
        }  # fmt: skip
        if key == "covid19_mpro":
            try:
                s = structures.load(t)
                s["ca"] = s["ca"][::2]  # half the backbone points is plenty for a preview
                entry["structure"] = s
            except structures.StructureError as exc:
                entry["structure_error"] = str(exc)
        out["targets"].append(entry)
    OUT.mkdir(parents=True, exist_ok=True)
    text = json.dumps(out, separators=(",", ":"))
    (OUT / "data.json").write_text(text, encoding="utf8")
    (OUT / "data.js").write_text("window.AL_DATA=" + text + ";\n", encoding="utf8")
    print(
        "targets:",
        [(t["key"], len(t["candidates"])) for t in out["targets"]],
        len(text) // 1024,
        "KB",
    )


if __name__ == "__main__":
    main()
