"""Controlled retraining, model versions, promotion and rollback.

A candidate model is trained on the active dataset plus new, validated measurements of compounds
the model has not seen. It is cross-validated like any model, compared with the active one against
fixed criteria, and only becomes active when a person promotes it. Promotion archives the previous
model and dataset first; rollback restores a verified older model together with the dataset it was
trained on, so the two always match.
"""

from __future__ import annotations

import datetime as dt
import json
import os
import shutil
import threading
import uuid
from pathlib import Path
from typing import Any

import joblib
import numpy as np
import pandas as pd

from affinitylens.discovery import chemcheck, evidence, feedback, targetmodel

DATA = feedback.DATA
MIN_NEW = 20  # fewest new compounds worth a retraining
CRITERIA = {
    "min_new_compounds": MIN_NEW,
    "max_rmse_ratio": 1.05,  # candidate RMSE may be at most 5 % above the active model's
    "max_spearman_drop": 0.03,
    "max_external_rmse_increase": 0.02,
    "must_be_validated": True,
}
_state: dict[str, dict[str, Any]] = {}
_lock = threading.Lock()


class RetrainError(ValueError):
    """A request that cannot be applied; the message is shown to the user."""


def _now() -> str:
    return dt.datetime.now(dt.UTC).isoformat(timespec="seconds")


def _mdir(key: str) -> Path:
    return targetmodel.RUNS / key


def _cdir(key: str) -> Path:
    return _mdir(key) / "candidates"


def _hist_path(key: str) -> Path:
    return feedback._dir(key) / "history.json"


def history(key: str) -> list[dict[str, Any]]:
    p = _hist_path(key)
    return json.loads(p.read_text()) if p.exists() else []


def _log(key: str, event: dict[str, Any]) -> None:
    feedback._atomic(_hist_path(key), [*history(key), {"at": _now(), **event}])


def _summ(m: dict[str, Any]) -> dict[str, Any]:
    keep = (
        "status",
        "spearman",
        "spearman_ci",
        "rmse",
        "mae",
        "r2",
        "interval_coverage_pooled",
        "n_scaffold_groups",
    )
    return {k: m.get(k) for k in keep}


def verify(model_file: Path, key: str) -> targetmodel.TargetModel:
    """Load a model file and check it is a complete, compatible model for ``key``."""
    try:
        m = joblib.load(model_file)
    except Exception as exc:
        raise RetrainError(f"The model file cannot be read ({type(exc).__name__}).") from exc
    if not isinstance(m, targetmodel.TargetModel) or not m.members or not m.metrics:
        raise RetrainError("The file is not a complete model.")
    if m.meta.get("key") not in (key, None) and not str(m.meta.get("key", "")).startswith(key):
        raise RetrainError("The model belongs to a different target.")
    want = len(targetmodel.featurise(["C"])[0])
    if any(getattr(x, "n_features_in_", want) != want for x in m.members):
        raise RetrainError("The model was built with a different feature set and is incompatible.")
    if not (m.meta.get("provenance") or {}).get("data_sha256"):
        raise RetrainError(
            "The model has no recorded training data, so it cannot be matched to a dataset."
        )
    return m


def plan(key: str) -> dict[str, Any]:
    info = feedback.target_info(key)
    ok = feedback.eligible(key)
    ik = {r["inchikey"] for r in ok}
    allrecs = feedback.load(key)
    n_new = len(ik)
    reasons = []
    if n_new < MIN_NEW:
        reasons.append(f"{n_new} new compounds; at least {MIN_NEW} are needed.")
    return {
        "endpoint": info["endpoint"],
        "new_compounds": n_new,
        "new_measurements": len(ok),
        "excluded": {
            "conflict": sum(1 for r in allrecs if r["validation_status"] == "conflict"),
            "known_compound": sum(1 for r in allrecs if r["validation_status"] == "known_compound"),
        },
        "ready": not reasons,
        "reasons": reasons,
        "criteria": CRITERIA,
    }


def _merge(key: str, ok: list[dict[str, Any]]) -> pd.DataFrame:
    base = pd.read_parquet(DATA / f"{key}.parquet")
    new = (
        pd.DataFrame(ok)
        .groupby("inchikey")
        .agg(
            smiles=("smiles", "first"),
            chembl_id=("compound_id", "first"),
            pact=("pact", "median"),
            n_measurements=("pact", "size"),
            spread=("pact", lambda s: float(s.max() - s.min())),
            n_assays=("assay_id", "nunique"),
        )
        .reset_index()
    )
    new = new[~new.inchikey.isin(set(base.inchikey))]
    return pd.concat([base, new[base.columns.intersection(new.columns)]], ignore_index=True)


def _external_compare(key: str, active, cand, new_ik: set[str]) -> dict[str, Any] | None:
    """Both models on the stored independent set, minus anything now in the candidate's training."""
    from affinitylens.discovery import external

    rep = external.load(key)
    if not rep or not rep.get("records"):
        return None
    recs = []
    for r in rep["records"]:
        s = chemcheck.standardise(r["smiles"])
        if s is not None and s.inchikey not in new_ik:
            recs.append(r)
    if len(recs) < 10:
        return {
            "n": len(recs),
            "note": "Fewer than 10 independent compounds remain after excluding the new training compounds.",
        }
    y = np.array([r["measured"] for r in recs])
    sm = [r["smiles"] for r in recs]
    rm = lambda m: float(np.sqrt(np.mean((m.predict(sm).pred.to_numpy(float) - y) ** 2)))  # noqa: E731
    return {
        "n": len(recs),
        "active_rmse": round(rm(active), 3),
        "candidate_rmse": round(rm(cand), 3),
    }


def _decide(
    act: dict[str, Any], cand: dict[str, Any], n_new: int, ext: dict[str, Any] | None
) -> tuple[bool, list[dict[str, Any]]]:
    c = CRITERIA
    checks = [
        (
            "Enough new compounds",
            n_new >= c["min_new_compounds"],
            f"{n_new} (needs {c['min_new_compounds']})",
        ),
        (
            "Candidate passes the validated standard",
            cand.get("status") == "validated" or not c["must_be_validated"],
            f"status {cand.get('status')}",
        ),
        (
            "RMSE not worse than 5 %",
            cand["rmse"] <= act["rmse"] * c["max_rmse_ratio"],
            f"{cand['rmse']:.3f} vs {act['rmse']:.3f}",
        ),
        (
            "Spearman not lower by more than 0.03",
            cand["spearman"] >= act["spearman"] - c["max_spearman_drop"],
            f"{cand['spearman']:.3f} vs {act['spearman']:.3f}",
        ),
    ]
    if ext and "candidate_rmse" in ext:
        checks.append(
            (
                "Independent-set RMSE not worse",
                ext["candidate_rmse"] <= ext["active_rmse"] + c["max_external_rmse_increase"],
                f"{ext['candidate_rmse']:.3f} vs {ext['active_rmse']:.3f} (n={ext['n']})",
            )
        )
    rows = [{"check": a, "passed": bool(b), "detail": d} for a, b, d in checks]
    return all(r["passed"] for r in rows), rows


def candidates(key: str) -> list[dict[str, Any]]:
    d = _cdir(key)
    out = []
    for p in sorted(d.glob("*/report.json")) if d.is_dir() else []:
        try:
            out.append(json.loads(p.read_text()))
        except (OSError, ValueError):
            continue
    return out


def train_candidate(key: str, say=None) -> dict[str, Any]:
    """Train and compare a candidate (minutes for a large target). Never changes the active model."""
    say = say or (lambda m: None)
    p = plan(key)
    if not p["ready"]:
        raise RetrainError(" ".join(p["reasons"]))
    ok = feedback.eligible(key)
    merged = _merge(key, ok)
    base_n = len(pd.read_parquet(DATA / f"{key}.parquet", columns=["inchikey"]))
    active = targetmodel.load(key)
    if active is None:
        raise RetrainError("There is no active model to compare with.")
    cid = f"{dt.datetime.now(dt.UTC).strftime('%Y%m%dT%H%M%S')}-{uuid.uuid4().hex[:6]}"
    d = _cdir(key) / cid
    d.mkdir(parents=True)
    say(
        f"Training a candidate on {len(merged)} compounds ({len(merged) - base_n} new), 5-fold by scaffold"
    )
    old_info = (active.meta.get("provenance") or {}).get("target_info") or {}
    cand = targetmodel.train(
        merged,
        key=key,
        seed=active.meta.get("seed", 0),
        info=old_info | {"candidate": cid, "feedback_measurements": len(ok)},
    )
    cand.meta["n_compounds"] = len(merged)
    say("Comparing with the active model")
    new_ik = {r["inchikey"] for r in ok}
    ext = _external_compare(key, active, cand, new_ik)
    promotable, rows = _decide(active.metrics, cand.metrics, len(new_ik), ext)
    joblib.dump(cand, d / "model.joblib")
    (d / "metrics.json").write_text(json.dumps(cand.metrics | {"meta": cand.meta}, indent=1))
    merged.to_parquet(d / "dataset.parquet")
    rep = {
        "id": cid,
        "created": _now(),
        "state": "ready",
        "promotable": promotable,
        "n_new_compounds": len(new_ik),
        "n_new_measurements": len(ok),
        "n_total": len(merged),
        "dataset_sha256": targetmodel.data_hash(merged),
        "active": _summ(active.metrics)
        | {"n": base_n, "dataset_sha256": (active.meta.get("provenance") or {}).get("data_sha256")},
        "candidate": _summ(cand.metrics) | {"n": len(merged)},
        "external": ext,
        "criteria": rows,
        "rules": CRITERIA,
        "sources": sorted({r["source"] for r in ok}),
        "note": "Cross-validation runs on different data for each model, so the comparison is indicative; the independent set, where available, uses compounds neither model was trained on.",
    }
    feedback._atomic(d / "report.json", rep)
    _log(
        key,
        {"action": "candidate", "candidate": cid, "promotable": promotable, "n_new": len(new_ik)},
    )
    return rep


def start(key: str) -> dict[str, Any]:
    """Run ``train_candidate`` in the background; one retraining at a time."""
    with _lock:
        if any(s["state"] == "running" for s in _state.values()):
            if _state.get(key, {}).get("state") == "running":
                return status(key)
            raise RetrainError("Another retraining is running.")
        p = plan(key)
        if not p["ready"]:
            raise RetrainError(" ".join(p["reasons"]))
        st = _state[key] = {
            "state": "running",
            "message": "Starting",
            "error": None,
            "started": _now(),
        }

    def work() -> None:
        try:
            train_candidate(key, say=lambda m: st.update(message=m))
            st.update(state="finished", message="Candidate ready for review")
        except Exception as exc:
            st.update(state="failed", error=str(exc) or type(exc).__name__, message="Failed")

    threading.Thread(target=work, daemon=True, name=f"retrain-{key}").start()
    return status(key)


def status(key: str) -> dict[str, Any]:
    return {
        "worker": _state.get(key) or {"state": "idle"},
        "plan": plan(key),
        "candidates": candidates(key),
    }


def _active_id(key: str) -> str:
    return targetmodel._stamp(_mdir(key))


def _find_dataset(key: str, sha: str) -> tuple[Path, Path | None] | None:
    """(parquet, report) of the dataset whose training hash is ``sha``: the current one or an archived one."""
    cur = DATA / f"{key}.parquet"
    spots = [(cur, DATA / f"{key}.report.json")]
    h = DATA / f"{key}.history"
    spots += (
        [(x / f"{key}.parquet", x / f"{key}.report.json") for x in sorted(h.iterdir())]
        if h.is_dir()
        else []
    )
    for pq, rp in spots:
        if pq.exists():
            try:
                if targetmodel.data_hash(pd.read_parquet(pq)) == sha:
                    return pq, (rp if rp.exists() else None)
            except Exception:
                continue
    return None


def _swap_dataset(
    key: str, pq: Path, rp: Path | None, report_patch: dict[str, Any] | None = None
) -> None:
    """Archive the current dataset, then put ``pq`` (and report) in its place atomically."""
    evidence._archive(key)
    tmp = DATA / f"{key}.parquet.new"
    shutil.copy2(pq, tmp)
    rep_new = None
    if rp is not None and rp.exists():
        doc = json.loads(rp.read_text())
        doc |= report_patch or {}
        rep_new = DATA / f"{key}.report.json.new"
        rep_new.write_text(json.dumps(doc, indent=1))
    os.replace(tmp, DATA / f"{key}.parquet")
    if rep_new is not None:
        os.replace(rep_new, DATA / f"{key}.report.json")


def promote(key: str, cid: str, *, confirm: bool) -> dict[str, Any]:
    """Make a reviewed candidate the active model. Explicit, and only if it meets the criteria."""
    if not confirm:
        raise RetrainError("Promotion needs explicit confirmation.")
    if not cid.replace("-", "").replace("T", "").isalnum():
        raise RetrainError("Unknown candidate.")
    d = _cdir(key) / cid
    if not (d / "report.json").exists():
        raise RetrainError("Unknown candidate.")
    rep = json.loads((d / "report.json").read_text())
    if rep.get("state") != "ready":
        raise RetrainError("This candidate has already been promoted or discarded.")
    if not rep.get("promotable"):
        raise RetrainError("This candidate does not meet the promotion criteria.")
    cand = verify(d / "model.joblib", key)
    merged = pd.read_parquet(d / "dataset.parquet")
    if targetmodel.data_hash(merged) != cand.meta["provenance"]["data_sha256"]:
        raise RetrainError("The candidate's dataset does not match its model.")
    before = _active_id(key)
    old_metrics = rep["active"]
    base_rep = DATA / f"{key}.report.json"
    patch = {
        "compounds": len(merged),
        "dataset_sha256": targetmodel.data_hash(merged),
        "median_pact": float(np.median(merged.pact)),
        "feedback_candidate": cid,
        "feedback_new_compounds": rep["n_new_compounds"],
        "feedback_updated_at": _now(),
    }
    _swap_dataset(key, d / "dataset.parquet", base_rep, patch)
    try:
        targetmodel.save(cand, key)  # archives the previous model under versions/
    except Exception:
        # restore the dataset the (unchanged) active model was trained on
        found = _find_dataset(key, old_metrics["dataset_sha256"] or "")
        if found:
            _swap_dataset(key, found[0], found[1])
        raise
    feedback.mark_used(key, set(merged.inchikey), cid)
    rep |= {"state": "promoted", "promoted_at": _now()}
    feedback._atomic(d / "report.json", rep)
    ev = {
        "action": "promote",
        "candidate": cid,
        "from": before,
        "to": _active_id(key),
        "n_new": rep["n_new_compounds"],
        "before": old_metrics,
        "after": rep["candidate"],
        "sources": rep["sources"],
    }
    _log(key, ev)
    return ev


def discard(key: str, cid: str) -> dict[str, Any]:
    d = _cdir(key) / cid
    if not (d / "report.json").exists() or ".." in cid:
        raise RetrainError("Unknown candidate.")
    rep = json.loads((d / "report.json").read_text())
    if rep.get("state") == "promoted":
        raise RetrainError("A promoted candidate cannot be discarded.")
    rep["state"] = "discarded"
    feedback._atomic(d / "report.json", rep)
    for f in ("model.joblib", "dataset.parquet"):
        (d / f).unlink(missing_ok=True)
    _log(key, {"action": "discard", "candidate": cid})
    return rep


def models(key: str) -> dict[str, Any]:
    d = _mdir(key)
    if not (d / "metrics.json").exists():
        return {
            "active": None,
            "versions": [],
            "history": history(key),
            "candidates": candidates(key),
        }

    def card(path: Path, vid: str) -> dict[str, Any]:
        try:
            m = json.loads((path / "metrics.json").read_text())
        except (OSError, ValueError):
            return {"id": vid, "readable": False}
        meta = m.get("meta") or {}
        prov = meta.get("provenance") or {}
        return {
            "id": vid,
            "readable": True,
            "has_model": (path / "model.joblib").exists(),
            "trained_at": prov.get("trained_at") or prov.get("recorded_at"),
            "dataset_sha256": prov.get("data_sha256"),
            "n_compounds": meta.get("n_compounds"),
            "feedback_measurements": (prov.get("target_info") or {}).get("feedback_measurements"),
            "metrics": _summ(m),
        }

    vs = [card(d / "versions" / v, v) for v in targetmodel.versions(key)]
    return {
        "active": card(d, _active_id(key)),
        "versions": vs[::-1],
        "history": history(key)[::-1],
        "candidates": [c for c in candidates(key) if c.get("state") != "discarded"][::-1],
    }


def rollback(key: str, version: str, *, confirm: bool) -> dict[str, Any]:
    """Restore an older model *and* the dataset it was trained on; refuses anything unverifiable."""
    if not confirm:
        raise RetrainError("Rollback needs explicit confirmation.")
    if ".." in version or "/" in version or "\\" in version:
        raise RetrainError("Unknown version.")
    src = _mdir(key) / "versions" / version
    if not (src / "model.joblib").exists():
        raise RetrainError("That version has no model file.")
    old = verify(src / "model.joblib", key)
    sha = old.meta["provenance"]["data_sha256"]
    found = _find_dataset(key, sha)
    if found is None:
        raise RetrainError(
            "The dataset this model was trained on is not available, so it cannot be restored as a matching pair."
        )
    before = _active_id(key)
    cur = DATA / f"{key}.parquet"
    if targetmodel.data_hash(pd.read_parquet(cur)) != sha:
        _swap_dataset(key, found[0], found[1])
    targetmodel.rollback(key, version)  # loads the candidate again, archives the current model
    ds = pd.read_parquet(cur)
    feedback.mark_used(key, set(ds.inchikey), None)
    ev = {
        "action": "rollback",
        "from": before,
        "to": version,
        "dataset_sha256": sha,
        "metrics": _summ(old.metrics),
    }
    _log(key, ev)
    return ev
