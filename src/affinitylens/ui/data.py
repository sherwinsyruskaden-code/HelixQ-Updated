"""Loaders for the committed reports and local artefacts that the interface displays.

Everything shown in the app comes from these files; nothing is typed in by hand. A missing file
raises :class:`MissingArtefactError` with the command that creates it, never a placeholder.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
RUNS, DATA = ROOT / "runs", ROOT / "data"
FINAL, V2 = ROOT / "reports" / "final", ROOT / "reports" / "v2"
SPLITS = ("random_pair", "cold_drug", "scaffold", "cold_protein", "cold_both")


class MissingArtefactError(FileNotFoundError):
    """A required local file is absent; the message says how to create it."""


def _shown(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def require(path: Path, how: str) -> Path:
    if not path.exists():
        raise MissingArtefactError(f"Missing {_shown(path)}. {how}")
    return path


def artefacts_ready() -> tuple[bool, str]:
    needed = [
        (FINAL / "registry.json", "python scripts/build_registry.py"),
        (RUNS / "models", "affinitylens train baselines ... (see README, Reproduce)"),
    ]
    for path, how in needed:
        if not path.exists():
            return False, f"Missing {_shown(path)}. {how}"
    return True, ""


def registry() -> dict:
    return json.loads(
        require(FINAL / "registry.json", "python scripts/build_registry.py").read_text()
    )


def test_results(dataset: str) -> dict:
    path = require(FINAL / f"{dataset}_test_results.json", "affinitylens train evaluate")
    return json.loads(path.read_text())


def primary_table(dataset: str) -> pd.DataFrame:
    """Long table: row, split, estimate, low, high (crossed-bootstrap 95 % CI)."""
    res = test_results(dataset)
    out = []
    for split, entry in res["splits"].items():
        for row, vals in entry["rows"].items():
            est, lo, hi = vals["primary_ci"]
            out.append({"model": row, "split": split, "estimate": est, "low": lo, "high": hi})
    return pd.DataFrame(out)


def contrast_table(dataset: str) -> pd.DataFrame:
    res = test_results(dataset)
    out = []
    for split, entry in res["splits"].items():
        for name, c in entry["contrasts"].items():
            est, lo, hi = c["rmse_a_minus_b"]
            out.append(
                {
                    "contrast": name,
                    "split": split,
                    "difference": est,
                    "low": lo,
                    "high": hi,
                    "excludes_zero": bool(c["interval_excludes_zero"]),
                }
            )
    return pd.DataFrame(out)


def coverage_table(dataset: str) -> pd.DataFrame:
    """Per-fold and mean empirical coverage of the 90 % split-conformal intervals."""
    res = test_results(dataset)
    out = []
    for split, entry in res["splits"].items():
        for row, vals in entry["rows"].items():
            cov = vals["conformal_alpha0.1"]
            for fold, c in enumerate(cov["empirical_coverage_by_fold"]):
                out.append({"model": row, "split": split, "fold": fold, "coverage": c})
    return pd.DataFrame(out)


def oof_predictions(dataset: str, model: str, split: str) -> pd.DataFrame:
    """Sealed out-of-fold test predictions joined to the measured value."""
    from affinitylens.data.prepare import load_prepared

    path = require(
        RUNS / "predictions" / dataset / f"{model}__{split}.parquet", "affinitylens train evaluate"
    )
    pred = pd.read_parquet(path)
    pred = pred[pred.part == "test"].set_index("row_idx")["pred"]
    label = "pkd" if dataset == "davis" else "kiba_score"
    inter = load_prepared(dataset, DATA / "processed").interactions
    frame = inter.join(pred.rename("predicted"), how="inner")
    frame["measured"] = frame[label]
    return frame


def v2_table(name: str) -> pd.DataFrame:
    return pd.read_csv(require(V2 / f"qubo_{name}.csv", "python scripts/benchmark_qubo.py"))


def device_benchmark() -> dict | None:
    """The recorded CPU-vs-CUDA benchmark, or ``None`` when it has not been run."""
    path = V2 / "device_benchmark.json"
    return json.loads(path.read_text()) if path.is_file() else None


_RECORDS = {
    "qubo_meta.json": "QUBO selector benchmark (retrospective pools, tradeoff, scaling)",
    "seed_study_davis.json": "Two-tower five-seed study, Davis",
    "seed_study_kiba.json": "Two-tower five-seed study, KIBA",
    "device_benchmark.json": "CPU vs CUDA benchmark (ESM-2, two-tower inference and training)",
    "mc_dropout_study.json": "Monte-Carlo dropout vs five-seed disagreement (uncertainty)",
    "uncertainty_study.json": "Does ensemble disagreement track error? (five-seed ensemble)",
}


def experiment_records() -> pd.DataFrame:
    """Result files that exist on disk, with their modification date (nothing is invented)."""
    rows = []
    for name, what in _RECORDS.items():
        path = V2 / name
        if path.is_file():
            stamp = pd.Timestamp(path.stat().st_mtime, unit="s").strftime("%Y-%m-%d")
            rows.append({"record": what, "file": f"reports/v2/{name}", "written": stamp})
    return pd.DataFrame(rows, columns=["record", "file", "written"])


def dataset_summary() -> pd.DataFrame:
    """Entity and pair counts from the prepared tables (empty frame if data are not local)."""
    rows = []
    for ds in ("davis", "kiba"):
        base = DATA / "processed" / ds
        if not (base / "interactions.parquet").is_file():
            continue
        inter = pd.read_parquet(base / "interactions.parquet", columns=["drug_id", "protein_id"])
        rows.append(
            {
                "dataset": "Davis" if ds == "davis" else "KIBA",
                "drugs": inter.drug_id.nunique(),
                "proteins": inter.protein_id.nunique(),
                "measured pairs": len(inter),
                "label": "pKd (censored below 5.0)" if ds == "davis" else "KIBA score (index)",
                "coverage": len(inter) / (inter.drug_id.nunique() * inter.protein_id.nunique()),
            }
        )
    return pd.DataFrame(rows)


def model_inventory() -> pd.DataFrame:
    """Registry-selected model per dataset and evaluation design, with its sealed test error."""
    reg = registry()
    rows = []
    for ds in ("davis", "kiba"):
        for design, e in reg.get(ds, {}).items():
            est, lo, hi = e["test_primary_ci"]
            rows.append(
                {
                    "dataset": "Davis" if ds == "davis" else "KIBA",
                    "regime": design,
                    "model": e["row"],
                    "checkpoints": len(e["checkpoints"]),
                    "test error": est,
                    "95 % interval": f"{lo:.3f} to {hi:.3f}",
                    "metric": "c_rmse" if ds == "davis" else "RMSE",
                }
            )
    return pd.DataFrame(rows)
