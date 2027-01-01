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

from affinitylens.api import jobstore
from affinitylens.discovery import (
    blastjobs,
    calibration,
    chembl,
    chemcheck,
    evidence,
    external,
    feedback,
    pipeline,
    protein,
    rank,
    resolve,
    retrain,
    review,
    sources,
    structures,
    support,
    targetmodel,
    targets,
)  # fmt: skip
from affinitylens.discovery.sources import ROOT
from affinitylens.ui import chem, viewer

RUNS = pipeline.OUT
METRIC_KEYS = (
    "conformal_half_width_90_in_domain", "conformal_half_width_90_out_of_domain", "n_compounds", "spearman", "spearman_ci", "rmse", "rmse_ci", "rmse_train_mean_baseline",
    "rmse_nearest_neighbour_baseline", "beats_nearest_neighbour", "status", "mae", "r2", "pearson",
    "mae_nearest_neighbour_baseline", "mae_train_mean_baseline", "performance_by_similarity",
)  # fmt: skip
ENTRY_VERSION = 6  # bump when the shape of entry() changes so stale caches are ignored
_lock = threading.Lock()
_save_lock = threading.Lock()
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
    try:
        n = len(pd.read_csv(run / "shortlist.csv"))
    except pd.errors.EmptyDataError:  # a search that stopped early leaves an empty file
        n = 0
    return {
        "run": run.name, "target": m.get("target"), "name": t.name if t else m.get("target"),
        "created": m.get("created", ""), "candidates": n,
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


def with_neighbours(df: pd.DataFrame, key: str) -> pd.DataFrame:
    """Older runs did not store each candidate's closest measured compound; look it up."""
    if "nearest_measured_smiles" in df.columns or df.empty:
        return df
    model = targetmodel.load(key)
    if model is None:
        return df
    p = model.predict(df.smiles.tolist())
    return df.assign(
        nearest_measured_smiles=p.nearest_measured_smiles.to_numpy(),
        nearest_measured_pact=p.nearest_measured_pact.to_numpy(),
    )


def _measured(row: pd.Series) -> dict[str, Any] | None:
    smi = row.get("nearest_measured_smiles")
    if not isinstance(smi, str) or not smi:
        return None
    return {
        "smiles": smi, "pact": _num(row, "nearest_measured_pact"),
        "similarity": _num(row, "nearest_training_similarity"),
        "svg": chem.depiction_svg(smi, (240, 180)),
    }  # fmt: skip


def candidate(row: pd.Series) -> dict[str, Any]:
    return {
        "half_width": _num(row, "half_width"), "nearest_measured": _measured(row),
        "novelty_evidence": _listy(row.get("novelty_evidence")),
        "novelty_checked": _listy(row.get("novelty_checked")),
        "novelty_not_checked": _listy(row.get("novelty_not_checked")),
        "in_domain": bool(row.get("in_domain", True)),
        "novelty_matches": _listy(row.get("novelty_matches")),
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
    sl = with_neighbours(pd.read_csv(run / "shortlist.csv"), t.key)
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
def rerank(run: Path, params: dict[str, Any], pool_filter=None) -> dict[str, Any]:
    """Re-run the shortlist optimiser on the stored candidate pool with new weights."""
    meta = _meta(run)
    df = pd.read_csv(run / "all_candidates.csv")
    df["warnings"] = df["warnings"].apply(
        lambda s: ast.literal_eval(s) if isinstance(s, str) else []
    )
    df["n_warnings"] = df["n_warnings"].fillna(0)
    pool = df[df.novelty == "potentially_novel"]
    removed: dict[str, int] = {}
    if pool_filter is not None:
        pool, removed = pool_filter(pool)
    base = rank.RankConfig(**(meta.get("config", {}).get("rank") or {}))
    cfg = rank.RankConfig(
        **{**base.as_dict(), **{k: v for k, v in params.items() if v is not None}}
    )
    cfg.k = max(1, min(int(cfg.k), 20))
    cfg.milp_seconds = min(float(cfg.milp_seconds), 10.0)
    if len(pool) < 1:
        return {
            "config": cfg.as_dict(), "pool": 0, "candidates": [], "comparison": [],
            "removed": removed,
        }  # fmt: skip
    sel, info = rank.select(pool, cfg)
    floor = meta.get("selection", {}).get("floor", float(df.pred.median()))
    unit = "p" + (meta.get("evidence") or {}).get("measurement", "Activity")
    sel = with_neighbours(sel, meta.get("target") or run.name.rsplit("-", 2)[0])
    sel["why"] = [rank.explain(r, floor, unit) for _, r in sel.iterrows()]
    return {
        "config": cfg.as_dict(), "pool": len(pool), "solver": info.get("solver"),
        "proved_optimal": info.get("proved_optimal"), "comparison": info.get("comparison", []),
        "candidates": [candidate(r) for _, r in sel.iterrows()], "removed": removed,
    }  # fmt: skip


def review_get(run: Path) -> dict[str, Any]:
    doc = review.ensure(run, entry(run)["candidates"])
    return doc | {"summary": review.summary(doc), "unit": entry(run)["unit"]}


def review_update(run: Path, n: int, cid: str, patch: dict[str, Any]) -> dict[str, Any]:
    review_get(run)
    doc = review.update_item(run, n, cid, patch)
    return doc | {"summary": review.summary(doc), "unit": entry(run)["unit"]}


def review_close(run: Path, n: int) -> dict[str, Any]:
    review_get(run)

    def build(doc: dict[str, Any]) -> tuple[list[dict[str, Any]], str]:
        res = rerank(run, {}, review.pool_filter(doc | {"rounds": doc["rounds"]}))
        if not res["candidates"]:
            raise review.ReviewError(
                "No new candidates are left in the searched pool. Use 'Search 60 more candidates' "
                "under novelty coverage to widen the pool, then close the round again."
            )
        cands = res["candidates"]
        review.annotate(cands, doc)
        rm = res["removed"]
        note = (
            f"Chosen from {res['pool']} compounds not yet offered. Left out: "
            f"{rm.get('already_offered', 0)} already offered in earlier rounds"
            + (
                f", {rm['near_inactive']} close analogues of compounds marked inactive."
                if rm.get("near_inactive")
                else "."
            )
        )
        if len(cands) < res["config"]["k"]:
            note += f" Only {len(cands)} were left."
        return cands, note

    doc = review.close_round(run, n, build)
    return doc | {"summary": review.summary(doc), "unit": entry(run)["unit"]}


def _save_csv(df: pd.DataFrame, path: Path) -> None:
    tmp = path.with_suffix(".tmp")
    df.to_csv(tmp, index=False)
    tmp.replace(path)


def recheck_novelty(
    run: Path,
    mode: str = "retry",
    limit: int = 60,
    seconds: float = 150.0,
    progress=None,
    chunk: int = 12,
) -> dict[str, Any]:
    """Look up candidates whose novelty is still open, then re-select the shortlist.

    ``retry`` re-asks only candidates whose lookup failed (``insufficient_evidence``);
    ``more`` also checks best-scoring candidates that were never sent (``not_checked``).
    A lookup that fails again stays ``insufficient_evidence``; nothing is ever promoted to novel
    without a successful search. Results are saved after every ``chunk`` structures, so an
    interrupted check keeps everything it finished, and asking again skips those.
    """
    from affinitylens.discovery import novelty, pipeline

    meta = _meta(run)
    key = meta.get("target")
    data_path = pipeline.DATA / f"{key}.parquet"
    if not data_path.exists():
        raise ValueError("The measured data for this target is not available.")
    df = pd.read_csv(run / "all_candidates.csv")
    states = ["insufficient_evidence"] + (["not_checked"] if mode == "more" else [])
    todo = (
        df[df.novelty.isin(states)]
        .sort_values("score", ascending=False)
        .head(max(1, min(limit, 240)))
    )
    refs = [
        novelty.benchmark_reference(),
        novelty.Reference(
            "measured compounds for this target (ChEMBL)", set(pd.read_parquet(data_path).inchikey)
        ),
    ]
    health = novelty.Health()
    deadline = time.monotonic() + seconds
    changed = answered = 0
    items = list(todo.itertuples())
    for c0 in range(0, len(items), chunk):
        part = items[c0 : c0 + chunk]
        rows = [(r.inchikey, r.smiles) for r in part]
        res = novelty.classify_many(rows, refs, online=True, health=health, deadline=deadline)
        for r_item, r in zip(part, res, strict=False):
            i = r_item.Index
            before = df.at[i, "novelty"]
            for col, val in r.items():
                if col not in df.columns:
                    df[col] = None
                df[col] = df[col].astype(object)
                df.at[i, col] = str(val) if isinstance(val, (list, dict)) else val
            changed += before != r["novelty"]
        answered += len(res)
        _save_csv(df, run / "all_candidates.csv")  # checkpoint
        if progress:
            progress({"asked": len(items), "answered": answered, "changed": int(changed),
                      "source": health.current})  # fmt: skip
        if len(res) < len(rows) or (health.down("ChEMBL") and health.down("PubChem")):
            break
    pool = df[df.novelty == "potentially_novel"].copy()
    pool["warnings"] = pool["warnings"].apply(
        lambda v: ast.literal_eval(v) if isinstance(v, str) else []
    )
    pool["n_warnings"] = pool["n_warnings"].fillna(0)
    cfg = rank.RankConfig(**(meta.get("config", {}).get("rank") or {}))
    sel, info = rank.select(pool, cfg)
    unit = "p" + (meta.get("evidence") or {}).get("measurement", "Activity")
    floor = meta.get("selection", {}).get("floor", float(df.pred.median()))
    sel["why"] = [rank.explain(r, floor, unit) for _, r in sel.iterrows()]
    counts = df.novelty.value_counts().to_dict()
    n_checked = int((df.novelty != "not_checked").sum())
    for st in meta["stages"]:
        if st["stage"] == pipeline.STAGES[6]:
            st.update(
                counts=counts, checked=n_checked, not_checked=int(counts.get("not_checked", 0)),
                detail=f"{n_checked} of {len(df)} candidates checked: "
                + ", ".join(f"{v} {k}" for k, v in counts.items()),
            )  # fmt: skip
        if st["stage"] == pipeline.STAGES[7]:
            st["detail"] = f"{len(sel)} candidates selected from {len(pool)} potentially novel ones"
    meta["selection"] = info | {"floor": floor}
    _save_csv(df, run / "all_candidates.csv")
    sel.to_csv(run / "shortlist.csv", index=False)
    (run / "run.json").write_text(json.dumps(meta, indent=1, default=str))
    for f in run.glob("ui_entry*.json"):
        f.unlink()
    return {
        "asked": len(items), "answered": answered, "changed": int(changed),
        "counts": counts, "pool": len(pool), "shortlist": len(sel),
    }  # fmt: skip


_xstate: dict[str, dict[str, Any]] = {}
_xlock = threading.Lock()


def external_get(key: str) -> dict[str, Any]:
    """The stored independent-validation report for a target, and whether a check is running."""
    st = _xstate.get(key) or {"state": "idle", "message": ""}
    rep = external.load(key)
    stale = False
    if rep:  # a report about an earlier model says nothing about the active one
        try:
            m = json.loads((targetmodel.RUNS / key / "metrics.json").read_text())
            now = ((m.get("meta") or {}).get("provenance") or {}).get("data_sha256")
            stale = bool(now) and now != (rep.get("model") or {}).get("dataset_sha256")
        except (OSError, ValueError):
            stale = False
    return {
        "state": st["state"], "message": st["message"], "report": rep, "stale": stale,
        "calibration": calibration.load(key) if rep else None,
    }  # fmt: skip


def external_start(key: str) -> dict[str, Any]:
    """Run the independent validation in the background (one at a time; never duplicated)."""
    with _xlock:
        if any(s["state"] == "running" for s in _xstate.values()):
            return external_get(key)
        if not (external.DATA / f"{key}.report.json").exists():
            raise ValueError("This target has no measured dataset yet.")
        st = _xstate[key] = {"state": "running", "message": "Starting"}

        def work() -> None:
            try:
                rep = external.validate(key, say=lambda m: st.update(message=m))
                if rep.get("records"):
                    st.update(message="Analysing sources and interval calibration")
                    calibration.run(key)  # an experiment on the stored records; changes no model
                st.update(state="done", message="")
            except Exception as exc:  # shown to the user
                st.update(state="error", message=f"{type(exc).__name__}: {exc}")

        threading.Thread(target=work, daemon=True).start()
    return external_get(key)


def feedback_get(key: str) -> dict[str, Any]:
    return feedback.summary(key) | {"retrain": retrain.status(key), "models": retrain.models(key)}


def feedback_submit_review(run: Path, n: int) -> dict[str, Any]:
    """Send the numeric values recorded in a review round to the measurement store (explicit)."""
    doc = review_get(run)
    rnd = next((r for r in doc["rounds"] if r["n"] == n), None)
    if rnd is None:
        raise ValueError(f"There is no round {n}.")
    key = _meta(run)["target"]
    return feedback.submit_review(key, run.name, n, rnd["items"]) | {"target": key}


_nworkers: dict[str, threading.Thread] = {}
_nlock = threading.Lock()


def _nstate_path(run: Path) -> Path:
    return run / "novelty_state.json"


def novelty_state(run: Path) -> dict[str, Any]:
    """Coverage of the database search for a run, and the state of any check in progress."""
    from affinitylens.discovery import novelty

    df = pd.read_csv(run / "all_candidates.csv")
    if "novelty_checked" not in df.columns:
        df["novelty_checked"] = None
    groups = {"found": 0, "not_found": 0, "failed": 0, "insufficient_evidence": 0, "not_checked": 0}
    for r in df.itertuples():
        checked = ast.literal_eval(r.novelty_checked) if isinstance(r.novelty_checked, str) else []
        groups[novelty.lookup_state({"novelty": r.novelty, "novelty_checked": checked})] += 1
    total = len(df)
    attempted = total - groups["not_checked"]
    st: dict[str, Any] = {"status": "idle"}
    p = _nstate_path(run)
    if p.exists():
        st = json.loads(p.read_text())
        alive = _nworkers.get(run.name)
        if st.get("status") == "running" and not (alive and alive.is_alive()):
            st |= {"status": "interrupted", "message": "The server stopped during this check. Finished lookups are kept; start it again to continue."}  # fmt: skip
    pending = max(0, st.get("asked", 0) - st.get("answered", 0)) if st["status"] == "running" else 0
    out = {
        "run": run.name, "total": total, "coverage": round(attempted / total, 4) if total else 0.0,
        "counts": groups | {"pending": pending}, "attempted": attempted, "worker": st,
        "policy": "Candidates are searched best score first, with a share reserved for BRICS recombinants. Lookups are spaced to respect the public services' limits.",
    }  # fmt: skip
    if st.get("status") == "running" and st.get("answered", 0) >= 10:
        el = time.time() - st.get("started", time.time())
        if el >= 30:
            out["eta_seconds"] = round((st["asked"] - st["answered"]) * el / st["answered"])
    return out


def novelty_start(run: Path, mode: str = "retry", limit: int = 60) -> dict[str, Any]:
    """Run a novelty check in the background. A check already running is returned, not duplicated."""
    with _nlock:
        alive = _nworkers.get(run.name)
        if alive and alive.is_alive():
            return novelty_state(run)
        if any(t.is_alive() for t in _nworkers.values()):
            raise ValueError("Another novelty check is running. Wait for it to finish.")
        state = {"status": "running", "mode": mode, "started": time.time(), "updated": time.time(),
                 "asked": 0, "answered": 0, "changed": 0, "source": "", "message": ""}  # fmt: skip
        _nstate_path(run).write_text(json.dumps(state))

        def save() -> None:
            state["updated"] = time.time()
            tmp = _nstate_path(run).with_suffix(".tmp")
            tmp.write_text(json.dumps(state))
            tmp.replace(_nstate_path(run))

        def work() -> None:
            try:
                recheck_novelty(
                    run, mode, limit, seconds=900.0,
                    progress=lambda p: (state.update(p), save()),
                )  # fmt: skip
                state.update(status="finished", message="")
            except Exception as exc:  # shown to the user
                state.update(status="failed", message=f"{type(exc).__name__}: {exc}")
            save()

        # the total is known before the first lookup: the number of candidates this mode asks about
        df = pd.read_csv(run / "all_candidates.csv", usecols=["novelty"])
        want = ["insufficient_evidence"] + (["not_checked"] if mode == "more" else [])
        state["asked"] = int(min(max(1, min(limit, 240)), df.novelty.isin(want).sum()))
        save()
        th = threading.Thread(target=work, daemon=True)
        _nworkers[run.name] = th
        th.start()
    return novelty_state(run)


# ---------------------------------------------------------------- identify and predict
_idjobs: dict[str, dict[str, Any]] = {}  # similarity searches (BLAST takes minutes)


def _identity_card(found: resolve.Resolved) -> dict[str, Any]:
    t = found.target
    out: dict[str, Any] = {
        "how": found.how, "problem": found.problem, "target": None, "sequence": found.sequence,
        "match": found.match, "candidates": found.candidates, "warnings": found.warnings,
        "needs_selection": found.needs_selection, "needs_similarity": found.needs_similarity,
    }  # fmt: skip
    if t is not None:
        tid = uuid.uuid4().hex[:10]
        remember(tid, t)
        demo = next((d for d in targets.load_demos() if d.key == t.key), None)
        out["target"] = {
            "id": tid, "key": t.key, "name": t.name, "organism": t.organism,
            "accession": t.accession, "disease": t.disease, "length": t.length,
            "chembl": t.chembl_target, "demo": demo is not None,
            "has_data": evidence.available(t), "profile": protein.profile(t.sequence),
            "saved_run": (newest_run(t.key).name if newest_run(t.key) else None),
            "support": support.assess(t), "preview": _preview(t),
        }  # fmt: skip
    else:
        out["support"] = support.assess(None, found.problem or found.how)
    return out


def _preview(t: targets.Target) -> dict[str, Any] | None:
    """How much exact binding data ChEMBL holds, before anything is downloaded."""
    if not t.chembl_target or evidence.available(t):
        return None
    try:
        std, counts = chembl.best_type(t.chembl_target)
    except sources.SourceError as exc:
        return {"error": f"ChEMBL did not answer ({exc}). Try again."}
    return {
        "endpoint": std, "counts": counts, "n_records": counts[std],
        "note": "Exact binding records before cleaning; duplicates and low-confidence assays are removed later.",
    }  # fmt: skip


def identify(
    raw: str, chembl_target: str | None = None, organism: str | None = None
) -> dict[str, Any]:
    """Validate and identify a pasted protein. Slow similarity searches run in the background."""
    found = resolve.identify(raw, similarity=False, chembl_target=chembl_target, organism=organism)
    if not found.needs_similarity:
        return _identity_card(found)
    jid = uuid.uuid4().hex[:10]
    _idjobs[jid] = {"state": "running", "message": "Starting the similarity search", "result": None}
    while len(_idjobs) > 50:
        _idjobs.pop(next(iter(_idjobs)))

    def work() -> None:
        def say(m: str) -> None:
            _idjobs[jid]["message"] = m

        try:
            res = resolve.identify(
                raw, similarity=True, chembl_target=chembl_target, organism=organism, say=say
            )
            _idjobs[jid] |= {"state": "done", "result": _identity_card(res)}
        except Exception as exc:  # shown to the user
            _idjobs[jid] |= {"state": "error", "message": f"{type(exc).__name__}: {exc}"}

    threading.Thread(target=work, daemon=True).start()
    card = _identity_card(found)
    card["pending"] = jid
    return card


def identify_status(jid: str) -> dict[str, Any] | None:
    return _idjobs.get(jid)


def remember(tid: str, t: targets.Target, limit: int = 200) -> None:
    """Keep identified targets for a while, but bounded: the oldest goes first."""
    _ident[tid] = t
    while len(_ident) > limit:
        _ident.pop(next(iter(_ident)))


def _support_for(key: str) -> dict[str, Any] | None:
    r = newest_run(key)
    t = target_for(r) if r else next((d for d in targets.load_demos() if d.key == key), None)
    return support.assess(t) if t else None


def predict(target_key: str, smiles: str) -> dict[str, Any]:
    """Predict one molecule, or refuse with the reason. Exploratory models are labelled as such."""
    from rdkit import Chem

    smiles = smiles.strip()
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return {"error": "That is not a valid SMILES string."}
    try:
        model = targetmodel.load(target_key)
    except targetmodel.ModelUnavailable as exc:
        return {"error": f"{exc} Rebuild the model before using it.", "refused": True}
    if model is None:
        return {"error": "There is no trained model for this target yet.", "refused": True}
    sup = _support_for(target_key)
    if sup is not None and sup["tier"] in ("insufficient_data", "no_model", "unresolved"):
        return {
            "error": f"No prediction is given: {sup['summary']}",
            "refused": True,
            "support": sup,
        }
    canon = Chem.MolToSmiles(mol)
    p = model.predict([canon]).iloc[0]
    chk = chemcheck.assess(canon)
    exploratory = sup is None or sup["tier"] != "validated"
    return {
        "smiles": canon, "pred": round(float(p.pred), 2), "low": round(float(p.low), 2),
        "high": round(float(p.high), 2), "spread": round(float(p.spread), 3),
        "nearest_training_similarity": round(float(p.nearest_training_similarity), 2),
        "half_width": round(float(p.half_width), 2), "support": sup,
        "exploratory": exploratory, "basis": (sup or {}).get("basis"),
        "basis_label": (sup or {}).get("basis_label"), "interval_clipped": bool(p.interval_clipped),
        "nearest_measured": _measured(p), "in_domain": bool(p.in_domain), "feasibility": chk.get("feasibility"),
        "warnings": list(chk.get("warnings") or []), "qed": _num(pd.Series(chk), "qed"),
        "sa": _num(pd.Series(chk), "sa_score"), "mw": _num(pd.Series(chk), "mol_weight", 0),
        "provenance": {
            k: (model.meta.get("provenance") or {}).get(k)
            for k in ("data_sha256", "trained_at", "recorded_at", "n_compounds", "target_info")
        },
        "svg": chem.depiction_svg(canon, (360, 260)), "conformer": viewer.build_molecule(canon, n_confs=3),
    }  # fmt: skip


# ---------------------------------------------------------------- background discovery jobs
class Cancelled(Exception):  # noqa: N818
    """Raised inside a job's thread at its next progress report after a cancel request."""


@dataclass
class Job:
    id: str
    target: targets.Target
    state: str = "queued"  # queued | running | done | stopped | error | cancelled | interrupted
    events: list[dict[str, Any]] = field(default_factory=list)
    run: str | None = None
    message: str = ""
    started: float = field(default_factory=time.time)
    finished: float | None = None
    cancel_requested: bool = False

    def public(self) -> dict[str, Any]:
        end = self.finished or time.time()
        return {
            "id": self.id, "state": self.state, "target": self.target.key, "name": self.target.name,
            "events": self.events, "run": self.run, "message": self.message,
            "elapsed": round(end - self.started, 1), "stages": pipeline.STAGES,
            "started": self.started, "finished": self.finished,
            "cancel_requested": self.cancel_requested,
        }  # fmt: skip

    def save(self) -> None:
        with (
            _save_lock
        ):  # snapshot and write together, so an older snapshot never overwrites a newer
            jobstore.save(self.public())


JOBS: dict[str, Job] = {}


def job_public(job_id: str) -> dict[str, Any] | None:
    """A job's state: live if this process runs it, otherwise the stored record."""
    j = JOBS.get(job_id)
    if j is not None:
        return j.public()
    doc = jobstore.load(job_id)
    if doc is not None:
        doc["elapsed"] = round((doc.get("finished") or time.time()) - doc["started"], 1)
        doc["stages"] = pipeline.STAGES
    return doc


def recent_jobs(n: int = 5) -> list[dict[str, Any]]:
    out = []
    for d in jobstore.recent(n):
        live = JOBS.get(d["id"])
        out.append(live.public() if live else d)
    return out


def blast_status() -> list[dict[str, Any]]:
    return blastjobs.recent(10)


def blast_retry(jid: str) -> dict[str, Any]:
    return blastjobs.public(blastjobs.retry(jid))


def recover() -> int:
    """Call once at server start: jobs left running by a previous process are not running."""
    return jobstore.interrupt_unfinished()


def cancel_job(job_id: str) -> dict[str, Any] | None:
    j = JOBS.get(job_id)
    if j is None or j.state not in ("queued", "running"):
        return None
    j.cancel_requested = True
    j.save()
    return j.public()


MIN_FREE_MB = 2500  # training needs a few GB; refuse rather than push the laptop into swap


def free_memory_mb() -> float | None:
    try:
        for ln in Path("/proc/meminfo").read_text().splitlines():
            if ln.startswith("MemAvailable:"):
                return int(ln.split()[1]) / 1024
    except OSError:
        pass
    return None


def start_job(target: targets.Target, cfg: pipeline.DiscoveryConfig) -> Job:
    active = [j for j in JOBS.values() if j.state in ("queued", "running")]
    same = next((j for j in active if j.target.key == target.key), None)
    if same is not None:
        return same  # a duplicate request joins the running job instead of starting another
    if active:
        raise RuntimeError("A search is already running. Wait for it to finish.")
    free = free_memory_mb()
    if free is not None and free < MIN_FREE_MB:
        raise RuntimeError(
            f"Only {free:.0f} MB of memory is free (at least {MIN_FREE_MB} MB are needed to train "
            "a model). Close other programs and try again."
        )
    job = Job(uuid.uuid4().hex[:10], target)
    JOBS[job.id] = job
    job.save()

    def say(i: int, name: str, detail: str) -> None:
        job.events.append(
            {"i": i, "name": name, "detail": detail, "t": round(time.time() - job.started, 1)}
        )
        job.save()
        if job.cancel_requested:
            raise Cancelled

    def work() -> None:
        with _lock:
            job.state = "running"
            job.save()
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
            except Cancelled:
                job.state, job.message = "cancelled", "Cancelled. Nothing was saved."
            except Exception as exc:  # reported to the user, not hidden
                job.state, job.message = "error", f"{type(exc).__name__}: {exc}"
            finally:
                job.finished = time.time()
                job.save()

    threading.Thread(target=work, daemon=True).start()
    return job


def target_by_key(key: str) -> targets.Target | None:
    t = next((d for d in targets.load_demos() if d.key == key), None)
    return copy.copy(t) if t else None


def resolved(tid: str) -> targets.Target | None:
    return _ident.get(tid)


def csv_path(run: Path) -> Path:
    return run / "shortlist.csv"


EXPORT_COLUMNS = [
    "rank", "id", "smiles", "pred", "low", "high", "spread", "in_domain",
    "nearest_training_similarity", "score", "novelty", "novelty_matches", "novelty_checked",
    "novelty_not_searched", "feasibility", "warnings", "sa", "qed", "mw", "logp", "tpsa", "method",
    "nearest_shortlisted_similarity", "why",
]  # fmt: skip
EXPORT_NOTE = (
    "Predicted values are model estimates from chemical structure only, with a 90 % interval whose "
    "width depends only on whether the compound resembles the training set. Novelty means not found in the databases "
    "listed, not new to science. Feasibility and the synthetic accessibility score are not a "
    "synthesis route. Conformers are computed shapes, not binding poses."
)


def to_frame(cands: list[dict[str, Any]], unit: str = "", key: str = "") -> pd.DataFrame:
    """One row per candidate with predictions, uncertainty, novelty, feasibility and selection."""
    rows = []
    for x in cands:
        r = {c: x.get(c) for c in EXPORT_COLUMNS}
        r["novelty_matches"] = "; ".join(x.get("novelty_matches") or [])
        r["novelty_checked"] = "; ".join(x.get("novelty_checked") or [])
        r["novelty_not_searched"] = "; ".join(x.get("novelty_not_checked") or [])
        r["warnings"] = "; ".join(x.get("warnings") or [])
        r["in_domain"] = x.get("in_domain")
        rows.append({"target": key, "unit": unit} | r)
    df = pd.DataFrame(rows, columns=["target", "unit", *EXPORT_COLUMNS])
    return df.replace({np.nan: None})


def export_document(e: dict[str, Any]) -> dict[str, Any]:
    """Everything needed to interpret a shortlist, without images or 3D coordinates."""
    sel = e.get("selection") or {}
    nov = next((s for s in e["stages"] if s["stage"].startswith("Check novelty")), {})
    return {
        "source": "HelixQ run", "run": e["run"], "created": e.get("created"),
        "target": {k: e.get(k) for k in ("key", "name", "accession", "chembl", "organism")},
        "unit": e["unit"], "note": EXPORT_NOTE, "support": e.get("support"), "model": e["model"],
        "novelty_summary": {k: nov.get(k) for k in ("counts", "checked", "not_checked", "eligible", "lookup_failures")},
        "selection": {k: sel.get(k) for k in ("config", "solver", "proved_optimal", "pool", "k", "floor", "comparison")},
        "candidates": [
            {k: v for k, v in c.items() if k not in ("svg", "conformer")} for c in e["candidates"]
        ],
    }  # fmt: skip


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
        "uncertainty": _md_tables(ROOT / "reports" / "v3" / "uncertainty_discovery.md"),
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
                "interval_half_width_in_domain": m.get("conformal_half_width_90_in_domain"),
                "interval_half_width_out_of_domain": m.get("conformal_half_width_90_out_of_domain"),
                "share_out_of_domain": m.get("share_out_of_domain"),
                "interval_coverage_mean": (sum(cov) / len(cov)) if cov else None,
                "interval_coverage_domain_aware": (
                    sum(m["conformal_coverage_by_fold_domain_aware"])
                    / len(m["conformal_coverage_by_fold_domain_aware"])
                    if m.get("conformal_coverage_by_fold_domain_aware")
                    else None
                ),
                "status": m.get("status"),
                "limits": "Predicts from structure alone; estimates are weaker for compounds "
                "unlike the training set (nearest-training similarity below 0.35), which get a "
                "wider interval.",
            }
        )
    return rows
