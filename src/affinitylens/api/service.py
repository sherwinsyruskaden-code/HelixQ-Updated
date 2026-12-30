"""Application logic behind the web API: saved runs, background discovery jobs, QUBO re-ranking, prediction."""

from __future__ import annotations

import ast
import copy
import json
import threading
import time
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from affinitylens.discovery import (
    chemcheck,
    evidence,
    pipeline,
    protein,
    rank,
    resolve,
    structures,
    support,
    targetmodel,
    targets,
)  # fmt: skip
from affinitylens.discovery.sources import ROOT
from affinitylens.ui import chem, viewer

RUNS = pipeline.OUT
METRIC_KEYS = (
    "n_compounds", "spearman", "spearman_ci", "rmse", "rmse_ci", "rmse_train_mean_baseline",
    "rmse_nearest_neighbour_baseline", "beats_nearest_neighbour", "status",
)  # fmt: skip
ENTRY_VERSION = 3  # bump when the shape of entry() changes so stale caches are ignored
_lock = threading.Lock()
_conf_cache: dict[str, dict | None] = {}
_ident: dict[str, targets.Target] = {}


# ---------------------------------------------------------------- saved runs
def run_dirs() -> list[Path]:
    return sorted(
        d for d in RUNS.glob("*-*") if (d / "shortlist.csv").exists() and (d / "run.json").exists()
    )


def _meta(run: Path) -> dict[str, Any]:
    return json.loads((run / "run.json").read_text())


def target_for(run: Path) -> targets.Target | None:
    saved = run / "target.json"
    if saved.exists():
        return targets.Target(**json.loads(saved.read_text()))
    key = _meta(run).get("target")
    return next((d for d in targets.load_demos() if d.key == key), None)


def run_summary(run: Path) -> dict[str, Any]:
    m = _meta(run)
    t = target_for(run)
    return {
        "run": run.name, "target": m.get("target"), "name": t.name if t else m.get("target"),
        "created": m.get("created", ""), "candidates": len(pd.read_csv(run / "shortlist.csv")),
        "stopped_at": m.get("stopped_at"),
    }  # fmt: skip


def newest_run(key: str) -> Path | None:
    runs = [r for r in run_dirs() if r.name.rsplit("-", 2)[0] == key]
    return runs[-1] if runs else None


def _conformer(smiles: str) -> dict | None:
    if smiles not in _conf_cache:
        _conf_cache[smiles] = viewer.build_molecule(smiles, n_confs=3)
    return _conf_cache[smiles]


def _num(row: pd.Series, k: str, nd: int = 2) -> float | None:
    v = row.get(k)
    return None if v is None or pd.isna(v) else round(float(v), nd)


def _listy(v: Any) -> list:
    if isinstance(v, list):
        return v
    if isinstance(v, str) and v.startswith("["):
        try:
            return ast.literal_eval(v)
        except (ValueError, SyntaxError):
            return []
    return []


def candidate(row: pd.Series) -> dict[str, Any]:
    return {
        "novelty_evidence": _listy(row.get("novelty_evidence")),
        "novelty_checked": _listy(row.get("novelty_checked")),
        "novelty_not_checked": _listy(row.get("novelty_not_checked")),
        "in_domain": bool(row.get("in_domain", True)),
        "n_warnings": int(row.get("n_warnings") or 0), "warnings": _listy(row.get("warnings")),
        "id": row.candidate_id, "rank": int(row["rank"]), "smiles": row.smiles,
        "pred": _num(row, "pred"), "low": _num(row, "low"), "high": _num(row, "high"),
        "spread": _num(row, "spread", 3), "novelty": row.novelty, "feasibility": row.feasibility,
        "sa": _num(row, "sa_score"), "qed": _num(row, "qed"), "mw": round(float(row.mol_weight)),
        "logp": _num(row, "logp", 1), "tpsa": round(float(row.tpsa)), "method": row.method,
        "why": row.get("why", ""), "score": _num(row, "score", 3),
        "nearest_training_similarity": _num(row, "nearest_training_similarity"),
        "nearest_shortlisted_similarity": _num(row, "nearest_shortlisted_similarity"),
        "svg": chem.depiction_svg(row.smiles, (360, 260)), "conformer": _conformer(row.smiles),
    }  # fmt: skip


def _structure(t: targets.Target) -> dict[str, Any] | None:
    pdb = next((n.split(":")[1] for n in t.notes if n.startswith("pdb:")), None)
    try:
        s = structures.load(t, pdb)
    except Exception:
        return None
    s["ca"] = s["ca"][::2]
    return s


def entry(run: Path) -> dict[str, Any]:
    """One run in the shape the front end reads."""
    cache = run / f"ui_entry.v{ENTRY_VERSION}.json"
    if cache.exists():
        return json.loads(cache.read_text())
    meta, t = _meta(run), target_for(run)
    if t is None:
        raise KeyError(run.name)
    sl = pd.read_csv(run / "shortlist.csv")
    metrics_file = ROOT / "runs" / "targets" / t.key / "metrics.json"
    m = meta.get("model_metrics") or (
        json.loads(metrics_file.read_text()) if metrics_file.exists() else {}
    )
    ev = meta.get("evidence") or {}
    out = {
        "key": t.key, "run": run.name, "disease": t.disease.split(" (")[0], "name": t.name,
        "organism": t.organism, "accession": t.accession, "chembl": t.chembl_target,
        "rationale": t.rationale, "profile": protein.profile(t.sequence),
        "stages": meta["stages"], "evidence": ev, "created": meta.get("created", ""),
        "selection": meta.get("selection", {}), "message": meta.get("message", ""),
        "model": {k: m.get(k) for k in METRIC_KEYS},
        "support": meta.get("target_support") or support.assess(t),
        "unit": "p" + ev.get("measurement", "Activity"),
        "candidates": [candidate(r) for _, r in sl.iterrows()],
    }  # fmt: skip
    s = _structure(t)
    if s:
        out["structure"] = s
    cache.write_text(json.dumps(out, separators=(",", ":"), default=str))
    return out


def all_entries() -> list[dict[str, Any]]:
    """Newest finished run for every target, demo targets first."""
    keys = {r.name.rsplit("-", 2)[0] for r in run_dirs()}
    order = [d.key for d in targets.load_demos()]
    out = []
    for k in order + sorted(keys - set(order)):
        r = newest_run(k)
        if r is not None and not _meta(r).get("stopped_at"):
            try:
                out.append(entry(r))
            except KeyError:
                continue
    return out


# ---------------------------------------------------------------- QUBO / selection
def rerank(run: Path, params: dict[str, Any]) -> dict[str, Any]:
    """Re-run the shortlist optimiser on the stored candidate pool with new weights."""
    meta = _meta(run)
    df = pd.read_csv(run / "all_candidates.csv")
    df["warnings"] = df["warnings"].apply(
        lambda s: ast.literal_eval(s) if isinstance(s, str) else []
    )
    df["n_warnings"] = df["n_warnings"].fillna(0)
    pool = df[df.novelty == "potentially_novel"]
    base = rank.RankConfig(**(meta.get("config", {}).get("rank") or {}))
    cfg = rank.RankConfig(
        **{**base.as_dict(), **{k: v for k, v in params.items() if v is not None}}
    )
    cfg.k = max(1, min(int(cfg.k), 20))
    cfg.milp_seconds = min(float(cfg.milp_seconds), 10.0)
    if len(pool) < 1:
        return {"config": cfg.as_dict(), "pool": 0, "candidates": [], "comparison": []}
    sel, info = rank.select(pool, cfg)
    floor = meta.get("selection", {}).get("floor", float(df.pred.median()))
    unit = "p" + (meta.get("evidence") or {}).get("measurement", "Activity")
    sel["why"] = [rank.explain(r, floor, unit) for _, r in sel.iterrows()]
    return {
        "config": cfg.as_dict(), "pool": len(pool), "solver": info.get("solver"),
        "proved_optimal": info.get("proved_optimal"), "comparison": info.get("comparison", []),
        "candidates": [candidate(r) for _, r in sel.iterrows()],
    }  # fmt: skip


# ---------------------------------------------------------------- identify and predict
def identify(raw: str) -> dict[str, Any]:
    found = resolve.identify(raw)
    t = found.target
    out: dict[str, Any] = {"how": found.how, "problem": found.problem, "target": None}
    if t is not None:
        tid = uuid.uuid4().hex[:10]
        _ident[tid] = t
        demo = next((d for d in targets.load_demos() if d.key == t.key), None)
        out["target"] = {
            "id": tid, "key": t.key, "name": t.name, "organism": t.organism,
            "accession": t.accession, "disease": t.disease, "length": t.length,
            "chembl": t.chembl_target, "demo": demo is not None,
            "has_data": evidence.available(t), "profile": protein.profile(t.sequence),
            "saved_run": (newest_run(t.key).name if newest_run(t.key) else None),
            "support": support.assess(t),
        }  # fmt: skip
    else:
        out["support"] = support.assess(None, found.problem)
    return out


def predict(target_key: str, smiles: str) -> dict[str, Any]:
    from rdkit import Chem

    smiles = smiles.strip()
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return {"error": "That is not a valid SMILES string."}
    model = targetmodel.load(target_key)
    if model is None:
        return {"error": "There is no trained model for this target yet."}
    canon = Chem.MolToSmiles(mol)
    p = model.predict([canon]).iloc[0]
    chk = chemcheck.assess(canon)
    return {
        "smiles": canon, "pred": round(float(p.pred), 2), "low": round(float(p.low), 2),
        "high": round(float(p.high), 2), "spread": round(float(p.spread), 3),
        "nearest_training_similarity": round(float(p.nearest_training_similarity), 2),
        "in_domain": bool(p.in_domain), "feasibility": chk.get("feasibility"),
        "warnings": list(chk.get("warnings") or []), "qed": _num(pd.Series(chk), "qed"),
        "sa": _num(pd.Series(chk), "sa_score"), "mw": _num(pd.Series(chk), "mol_weight", 0),
        "svg": chem.depiction_svg(canon, (360, 260)), "conformer": viewer.build_molecule(canon, n_confs=3),
    }  # fmt: skip


# ---------------------------------------------------------------- background discovery jobs
@dataclass
class Job:
    id: str
    target: targets.Target
    state: str = "queued"  # queued | running | done | stopped | error
    events: list[dict[str, Any]] = field(default_factory=list)
    run: str | None = None
    message: str = ""
    started: float = field(default_factory=time.time)
    finished: float | None = None

    def public(self) -> dict[str, Any]:
        end = self.finished or time.time()
        return {
            "id": self.id, "state": self.state, "target": self.target.key, "name": self.target.name,
            "events": self.events, "run": self.run, "message": self.message,
            "elapsed": round(end - self.started, 1), "stages": pipeline.STAGES,
        }  # fmt: skip


JOBS: dict[str, Job] = {}


def start_job(target: targets.Target, cfg: pipeline.DiscoveryConfig) -> Job:
    if any(j.state in ("queued", "running") for j in JOBS.values()):
        raise RuntimeError("A search is already running. Wait for it to finish.")
    job = Job(uuid.uuid4().hex[:10], target)
    JOBS[job.id] = job

    def say(i: int, name: str, detail: str) -> None:
        job.events.append(
            {"i": i, "name": name, "detail": detail, "t": round(time.time() - job.started, 1)}
        )

    def work() -> None:
        with _lock:
            job.state = "running"
            try:
                if not evidence.available(target):
                    say(
                        1,
                        pipeline.STAGES[1],
                        "Downloading measured compounds for this protein (first time only)",
                    )
                    evidence.build(target, lambda m: say(1, pipeline.STAGES[1], str(m)))
                res = pipeline.run(target, cfg, say)
                d = res.save()
                (d / "target.json").write_text(json.dumps(targets.to_json(target)))
                job.run = d.name
                job.state = "stopped" if res.stopped_at else "done"
                job.message = (
                    res.message if res.stopped_at is None else f"{res.stopped_at}: {res.message}"
                )
            except Exception as exc:  # reported to the user, not hidden
                job.state, job.message = "error", f"{type(exc).__name__}: {exc}"
            finally:
                job.finished = time.time()

    threading.Thread(target=work, daemon=True).start()
    return job


def target_by_key(key: str) -> targets.Target | None:
    t = next((d for d in targets.load_demos() if d.key == key), None)
    return copy.copy(t) if t else None


def resolved(tid: str) -> targets.Target | None:
    return _ident.get(tid)


def csv_path(run: Path) -> Path:
    return run / "shortlist.csv"


def to_frame(cands: list[dict[str, Any]]) -> pd.DataFrame:
    cols = [
        "rank",
        "id",
        "smiles",
        "pred",
        "low",
        "high",
        "spread",
        "novelty",
        "feasibility",
        "sa",
        "qed",
        "mw",
        "logp",
        "method",
    ]
    df = pd.DataFrame([{c: x.get(c) for c in cols} for x in cands], columns=cols)
    return df.replace({np.nan: None})


def _md_tables(path) -> list[dict]:
    """Parse the ### heading + pipe tables of a generated report into plain data."""
    out: list[dict] = []
    cur = None
    if not path.exists():
        return out
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("### "):
            cur = {"title": line[4:].replace("`", "").strip(), "header": [], "rows": []}
            out.append(cur)
        elif cur is not None and line.startswith("|"):
            cells = [c.strip().replace("`", "") for c in line.strip().strip("|").split("|")]
            if set("".join(cells)) <= set("-: "):
                continue
            if not cur["header"]:
                cur["header"] = cells
            else:
                cur["rows"].append(cells)
    return out


def benchmarks() -> dict:
    """Recorded benchmark tables: test results by split and the QUBO selector study."""
    final = ROOT / "reports" / "final"
    v2 = ROOT / "reports" / "v2"
    meta = {}
    if (v2 / "qubo_meta.json").exists():
        meta = json.loads((v2 / "qubo_meta.json").read_text(encoding="utf-8"))
    return {
        "discovery": discovery_validation(),
        "research": {
            "note": "Research models on the Davis and KIBA kinase benchmarks. These are not the "
            "models that produce the discovery shortlists.",
            "test_results": _md_tables(final / "tables.md"),
            "qubo": _md_tables(v2 / "qubo_summary.md"),
            "qubo_meta": meta,
        },
    }


ARCHITECTURE = (
    "Ensemble of 5 XGBoost regressors on a 2048-bit Morgan count fingerprint (radius 2) plus 9 "
    "RDKit descriptors. Input is the chemical structure only; the protein sequence is not an input."
)
VALIDATION = (
    "Scaffold-grouped 5-fold cross-validation (a compound's scaffold never appears in both "
    "training and test folds); intervals are bootstrap 95 % over scaffold groups."
)


def discovery_validation() -> list[dict[str, Any]]:
    """Recorded validation of every per-target model that discovery can use."""
    rows = []
    for d in sorted((ROOT / "runs" / "targets").glob("*/metrics.json")):
        key = d.parent.name
        m = json.loads(d.read_text())
        run = newest_run(key)
        t = target_for(run) if run else None
        rep_file = ROOT / "data" / "processed" / "targets" / f"{key}.report.json"
        rep = json.loads(rep_file.read_text()) if rep_file.exists() else {}
        cov = m.get("conformal_coverage_by_fold") or []
        sup = support.assess(t) if t else None
        rows.append(
            {
                "key": key,
                "name": t.name if t else key,
                "tier": sup["tier"] if sup else None,
                "n_compounds": m.get("n_compounds"),
                "n_scaffold_groups": m.get("n_scaffold_groups"),
                "assay": rep.get("measurement"),
                "unit": "p" + str(rep.get("measurement", "Activity")),
                "architecture": ARCHITECTURE,
                "validation": VALIDATION,
                "spearman": m.get("spearman"),
                "spearman_ci": m.get("spearman_ci"),
                "rmse": m.get("rmse"),
                "rmse_ci": m.get("rmse_ci"),
                "rmse_mean_baseline": m.get("rmse_train_mean_baseline"),
                "rmse_knn_baseline": m.get("rmse_nearest_neighbour_baseline"),
                "vs_mean_ci": m.get("model_minus_mean_rmse_ci"),
                "vs_knn_ci": m.get("model_minus_knn_rmse_ci"),
                "beats_knn": m.get("beats_nearest_neighbour"),
                "interval_half_width_90": m.get("conformal_half_width_90"),
                "interval_coverage_mean": (sum(cov) / len(cov)) if cov else None,
                "status": m.get("status"),
                "limits": "Predicts from structure alone; estimates are weaker for compounds "
                "unlike the training set (nearest-training similarity below 0.35).",
            }
        )
    return rows
