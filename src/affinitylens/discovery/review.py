"""Human review rounds for a run's shortlist.

A scientist tests some of the shortlisted compounds, records what happened for each one (tested
and active, tested and inactive, or skipped), adds a comment, and closes the round. Closing a
round builds the next shortlist from the same searched pool:

* compounds already shortlisted in any round are never offered again;
* compounds that closely resemble one marked inactive are left out (Tanimoto >= ``NEAR``);
* every new compound is annotated with the nearest tested compound and its outcome.

This is a rule applied to the pool, not retraining. The measured values are stored and shown next
to the model's prediction, so the error on real tests is visible, but the model itself is only
changed by running a new search.
"""

from __future__ import annotations

import datetime as dt
import json
import os
import threading
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

NEAR = 0.70  # a compound this similar to a known inactive is not proposed
CONTEXT = 0.45  # nearest tested compound is shown above this similarity
STATUSES = ("pending", "tested", "skipped")
OUTCOMES = ("active", "inactive")
LOCK = threading.Lock()
_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


class ReviewError(ValueError):
    """A review request that cannot be applied; the message is shown to the user."""


def _now() -> str:
    return dt.datetime.now(dt.UTC).isoformat(timespec="seconds")


def path(run: Path) -> Path:
    return run / "review.json"


def load(run: Path) -> dict[str, Any] | None:
    p = path(run)
    return json.loads(p.read_text()) if p.exists() else None


def save(run: Path, doc: dict[str, Any]) -> None:
    tmp = path(run).with_suffix(".tmp")
    tmp.write_text(json.dumps(doc, indent=1, default=str))
    os.replace(tmp, path(run))


def _item(c: dict[str, Any]) -> dict[str, Any]:
    keep = ("id", "smiles", "rank", "pred", "low", "high", "why", "svg", "context")
    return {k: c.get(k) for k in keep if k in c} | {
        "status": "pending", "outcome": None, "measured": None, "comment": "", "reviewer": "",
        "at": None,
    }  # fmt: skip


def new_round(n: int, candidates: list[dict[str, Any]], note: str = "") -> dict[str, Any]:
    return {
        "n": n, "created": _now(), "done": False, "closed_at": None, "note": note,
        "items": [_item(c) for c in candidates],
    }  # fmt: skip


def ensure(run: Path, shortlist: list[dict[str, Any]]) -> dict[str, Any]:
    """The review file for a run; round 1 is the shortlist the search produced."""
    with LOCK:
        doc = load(run)
        if doc is None:
            doc = {"rounds": [new_round(1, shortlist)]}
            save(run, doc)
        return doc


def _round(doc: dict[str, Any], n: int) -> dict[str, Any]:
    for r in doc["rounds"]:
        if r["n"] == n:
            return r
    raise ReviewError(f"There is no round {n}.")


def _clean(patch: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    if "status" in patch:
        if patch["status"] not in STATUSES:
            raise ReviewError("Status must be pending, tested or skipped.")
        out["status"] = patch["status"]
    if "outcome" in patch:
        if patch["outcome"] not in (*OUTCOMES, None):
            raise ReviewError("Outcome must be active or inactive.")
        out["outcome"] = patch["outcome"]
    if "measured" in patch:
        v = patch["measured"]
        if v is not None:
            try:
                v = float(v)
            except (TypeError, ValueError):
                raise ReviewError("The measured value must be a number.") from None
            if not np.isfinite(v) or not 0.0 <= v <= 13.0:
                raise ReviewError("The measured value is a p-value between 0 and 13.")
        out["measured"] = v
    if "comment" in patch:
        out["comment"] = str(patch["comment"] or "").strip()[:1000]
    if "reviewer" in patch:
        out["reviewer"] = str(patch["reviewer"] or "").strip()[:80]
    return out


def update_item(run: Path, n: int, cid: str, patch: dict[str, Any]) -> dict[str, Any]:
    with LOCK:
        doc = load(run)
        if doc is None:
            raise ReviewError("This run has no review yet.")
        rnd = _round(doc, n)
        if rnd["done"]:
            raise ReviewError("This round is closed. Its record can no longer be changed.")
        item = next((i for i in rnd["items"] if i["id"] == cid), None)
        if item is None:
            raise ReviewError("That compound is not in this round.")
        item.update(_clean(patch))
        if item["status"] != "tested":  # only a tested compound has an outcome or a value
            item["outcome"], item["measured"] = None, None
        item["at"] = _now()
        save(run, doc)
        return doc


def readiness(rnd: dict[str, Any]) -> str:
    """Empty when the round can be closed, otherwise why not."""
    items = rnd["items"]
    if any(i["status"] == "pending" for i in items):
        left = sum(i["status"] == "pending" for i in items)
        return f"{left} compound(s) still have no decision. Mark each as tested or skipped."
    tested = [i for i in items if i["status"] == "tested"]
    if not tested:
        return "Mark at least one compound as tested before closing the round."
    if any(i["outcome"] is None for i in tested):
        return "Every tested compound needs an outcome: active or inactive."
    return ""


def _fp(smiles: str):
    m = Chem.MolFromSmiles(smiles)
    return _gen.GetFingerprint(m) if m is not None else None


def tested(doc: dict[str, Any]) -> list[dict[str, Any]]:
    return [i for r in doc["rounds"] if r["done"] for i in r["items"] if i["status"] == "tested"]


def shortlisted_ids(doc: dict[str, Any]) -> set[str]:
    return {i["id"] for r in doc["rounds"] for i in r["items"]}


def pool_filter(doc: dict[str, Any]):
    """A function that removes already-offered compounds and close analogues of inactive ones."""
    offered = shortlisted_ids(doc)
    bad = [fp for i in tested(doc) if i["outcome"] == "inactive" if (fp := _fp(i["smiles"]))]

    def apply(pool: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
        keep = ~pool.candidate_id.isin(offered)
        stats = {"already_offered": int((~keep).sum()), "near_inactive": 0}
        if bad:
            fps = [_fp(s) for s in pool.smiles]
            near = np.array(
                [
                    f is not None and max(DataStructs.BulkTanimotoSimilarity(f, bad)) >= NEAR
                    for f in fps
                ]
            )
            stats["near_inactive"] = int((keep.to_numpy() & near).sum())
            keep = keep & ~near
        return pool[keep], stats

    return apply


def annotate(candidates: list[dict[str, Any]], doc: dict[str, Any]) -> None:
    """Add the nearest tested compound (and its outcome) to each proposed candidate."""
    ref = [(i, fp) for i in tested(doc) if (fp := _fp(i["smiles"])) is not None]
    for c in candidates:
        c["context"] = None
        f = _fp(c["smiles"])
        if f is None or not ref:
            continue
        sims = DataStructs.BulkTanimotoSimilarity(f, [r[1] for r in ref])
        j = int(np.argmax(sims))
        if sims[j] >= CONTEXT:
            c["context"] = {
                "id": ref[j][0]["id"], "similarity": round(float(sims[j]), 2),
                "outcome": ref[j][0]["outcome"], "measured": ref[j][0]["measured"],
            }  # fmt: skip


def close_round(run: Path, n: int, build) -> dict[str, Any]:
    """Close round ``n`` and append the next one. ``build(doc)`` returns (candidates, note)."""
    with LOCK:
        doc = load(run)
        if doc is None:
            raise ReviewError("This run has no review yet.")
        rnd = _round(doc, n)
        if rnd["done"]:
            raise ReviewError("This round is already closed.")
        if n != doc["rounds"][-1]["n"]:
            raise ReviewError("Only the latest round can be closed.")
        why = readiness(rnd)
        if why:
            raise ReviewError(why)
        rnd["done"], rnd["closed_at"] = True, _now()
        try:
            cands, note = build(doc)
        except Exception:
            rnd["done"], rnd["closed_at"] = False, None  # nothing is lost if the next round fails
            raise
        doc["rounds"].append(new_round(n + 1, cands, note))
        save(run, doc)
        return doc


def summary(doc: dict[str, Any]) -> dict[str, Any]:
    """Counts and the model's error on the compounds that were actually measured."""
    t = [i for i in tested(doc) if i["measured"] is not None and i.get("pred") is not None]
    out: dict[str, Any] = {
        "rounds": len(doc["rounds"]),
        "tested": len(tested(doc)),
        "active": sum(i["outcome"] == "active" for i in tested(doc)),
        "inactive": sum(i["outcome"] == "inactive" for i in tested(doc)),
        "measured": len(t),
    }
    if t:
        err = np.array([i["measured"] - i["pred"] for i in t])
        out["mean_error"] = round(float(err.mean()), 2)
        out["mae"] = round(float(np.abs(err).mean()), 2)
        out["inside_interval"] = sum(
            1 for i in t if i.get("low") is not None and i["low"] <= i["measured"] <= i["high"]
        )
    return out
