"""Measured values brought back from experiments: import, validation and provenance.

Every accepted measurement is stored with where it came from, the original row, the original and
the standardised value, and whether it has been used for training. Nothing here changes a model:
training on stored measurements is a separate, explicit step (``retrain``). A review-round
"active/inactive" tick is a selection signal, not a measurement, so only a numeric value
submitted from a round is stored.
"""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
import io
import json
import math
import os
import threading
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from affinitylens.discovery import chemcheck

ROOT = Path(__file__).resolve().parents[3]
STORE = ROOT / "data" / "feedback"
DATA = ROOT / "data" / "processed" / "targets"
LOCK = threading.Lock()
MAX_ROWS = 5000
MAX_BYTES = 2_000_000
CONFLICT_LOG = 1.0  # a new value this far (log units) from an existing one is a conflict
TO_NM = {"pm": 1e-3, "nm": 1.0, "um": 1e3, "µm": 1e3, "μm": 1e3, "mm": 1e6, "m": 1e9}
P_UNITS = {"p", "pact", "pactivity", "pic50", "pki", "pkd"}
ENDPOINTS = {"ic50": "IC50", "ki": "Ki", "kd": "Kd"}
REQUIRED = ("smiles", "endpoint", "value", "unit", "source")
ALIASES = {
    "compound_id": ("compound_id", "compound", "id", "molecule_id", "name"),
    "smiles": ("smiles", "canonical_smiles", "structure"),
    "target": ("target", "target_accession", "accession", "uniprot", "chembl_target", "target_id"),
    "endpoint": ("endpoint", "type", "standard_type", "measurement"),
    "value": ("value", "standard_value", "result"),
    "unit": ("unit", "units", "standard_units"),
    "assay_id": ("assay_id", "assay"),
    "source": ("source", "lab", "origin"),
    "publication": ("publication", "doi", "pubmed_id", "pmid", "reference"),
    "date": ("date", "assay_date", "measured_on"),
    "comments": ("comments", "comment", "notes"),
}


class FeedbackError(ValueError):
    """A request that cannot be applied; the message is shown to the user."""


def _now() -> str:
    return dt.datetime.now(dt.UTC).isoformat(timespec="seconds")


def _dir(key: str) -> Path:
    return STORE / key


def _atomic(p: Path, doc: Any) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp")
    tmp.write_text(json.dumps(doc, indent=1, default=str))
    os.replace(tmp, p)


def target_info(key: str) -> dict[str, Any]:
    """The endpoint and identifiers the stored dataset for ``key`` uses."""
    p = DATA / f"{key}.report.json"
    if not p.exists() or not (DATA / f"{key}.parquet").exists():
        raise FeedbackError(
            "This target has no curated measured dataset, so new values cannot be matched to it."
        )
    rep = json.loads(p.read_text())
    return {
        "endpoint": rep.get("measurement"),
        "accession": rep.get("accession"),
        "chembl_target": rep.get("chembl_target"),
    }


def load(key: str) -> list[dict[str, Any]]:
    p = _dir(key) / "measurements.json"
    return json.loads(p.read_text()) if p.exists() else []


def _save(key: str, recs: list[dict[str, Any]]) -> None:
    _atomic(_dir(key) / "measurements.json", recs)


def to_pact(value: float, unit: str) -> float | None:
    """Standardise to pActivity = 9 - log10(nM); ``None`` when the unit is not understood."""
    u = unit.strip().lower()
    if u in P_UNITS:
        return float(value)
    f = TO_NM.get(u)
    if f is None or value <= 0:
        return None
    return 9.0 - math.log10(value * f)


def _col(header: list[str]) -> dict[str, str | None]:
    low = {h.strip().lower(): h for h in header}
    return {f: next((low[a] for a in al if a in low), None) for f, al in ALIASES.items()}


def _row_error(
    row: dict[str, Any], cols: dict[str, str | None], info: dict[str, Any]
) -> tuple[str | None, dict[str, Any]]:
    g = lambda f: (row.get(cols[f]) or "").strip() if cols.get(f) else ""  # noqa: E731
    miss = [f for f in REQUIRED if not g(f)]
    if miss:
        return f"missing {', '.join(miss)}", {}
    ep = ENDPOINTS.get(g("endpoint").lower())
    if ep is None:
        return f"endpoint {g('endpoint')!r} is not IC50, Ki or Kd", {}
    if ep != info["endpoint"]:
        return f"endpoint {ep} does not match this target's {info['endpoint']} data", {}
    t = g("target")
    if t and t.upper() not in {str(info["accession"]).upper(), str(info["chembl_target"]).upper()}:
        return f"target {t} is not this target ({info['accession']}, {info['chembl_target']})", {}
    raw = g("value")
    if raw[:1] in "<>~" or raw.startswith(("≥", "≤")):
        return f"value {raw!r} is not an exact measurement", {}
    try:
        v = float(raw)
    except ValueError:
        return f"value {raw!r} is not a number", {}
    if not np.isfinite(v):
        return "value is not finite", {}
    unit = g("unit")
    p = to_pact(v, unit)
    if p is None:
        return f"unit {unit!r} or value {v} cannot be converted", {}
    if not 0.0 <= p <= 13.0:
        return f"value gives pActivity {p:.1f}, outside the physical range 0 to 13", {}
    std = chemcheck.standardise(g("smiles"))
    if std is None:
        return "structure cannot be parsed", {}
    return None, {
        "compound_id": g("compound_id") or std.inchikey[:14],
        "smiles": std.smiles,
        "inchikey": std.inchikey,
        "endpoint": ep,
        "original_value": v,
        "original_unit": unit,
        "pact": round(p, 4),
        "assay_id": g("assay_id"),
        "source": g("source"),
        "publication": g("publication"),
        "date": g("date"),
        "comments": g("comments"),
    }


def _sig(r: dict[str, Any]) -> tuple:
    return (r["inchikey"], r["assay_id"] or r["source"], round(r["pact"], 3))


def _ingest(
    key: str,
    parsed: list[tuple[int, dict[str, Any], dict[str, Any]]],
    origin: str,
    upload: str | None,
    dry: bool,
) -> dict[str, Any]:
    """Classify validated rows against the store and the training data, then save them."""
    train = pd.read_parquet(DATA / f"{key}.parquet", columns=["inchikey", "pact"])
    tmap = train.groupby("inchikey").pact.median().to_dict()
    with LOCK:
        have = load(key)
        seen = {_sig(r) for r in have}
        by_ik: dict[str, list[float]] = {}
        for r in have:
            if r["validation_status"] == "valid":
                by_ik.setdefault(r["inchikey"], []).append(r["pact"])
        out, dup, new = [], [], []
        for line, orig, rec in parsed:
            if _sig(rec) in seen:
                dup.append(
                    {"row": line, "reason": "same compound, assay/source and value already stored"}
                )
                continue
            seen.add(_sig(rec))
            status, note = "valid", ""
            if rec["inchikey"] in tmap:
                status, note = (
                    "known_compound",
                    "compound is already in the training data; kept, not merged",
                )
                if abs(tmap[rec["inchikey"]] - rec["pact"]) > CONFLICT_LOG:
                    status, note = (
                        "conflict",
                        f"differs from the training value ({tmap[rec['inchikey']]:.2f}) by more than {CONFLICT_LOG:g} log",
                    )
            else:
                prior = by_ik.get(rec["inchikey"], [])
                if prior and abs(float(np.median(prior)) - rec["pact"]) > CONFLICT_LOG:
                    status, note = (
                        "conflict",
                        f"differs from an earlier value ({np.median(prior):.2f}) by more than {CONFLICT_LOG:g} log",
                    )
                by_ik.setdefault(rec["inchikey"], []).append(rec["pact"])
            sig = hashlib.sha256(json.dumps(_sig(rec), default=str).encode()).hexdigest()[:10]
            new.append(
                rec
                | {
                    "id": f"m-{sig}-{len(have) + len(new)}",
                    "target": key,
                    "origin": origin,
                    "independent": False,
                    "imported_at": _now(),
                    "upload": upload,
                    "original_row": orig,
                    "validation_status": status,
                    "note": note,
                    "used_for_training": False,
                    "used_in": None,
                }
            )
        if new and not dry:
            _save(key, have + new)
        out = new
    return {
        "accepted": sum(1 for r in out if r["validation_status"] == "valid"),
        "known_compound": sum(1 for r in out if r["validation_status"] == "known_compound"),
        "conflicts": sum(1 for r in out if r["validation_status"] == "conflict"),
        "duplicates": dup,
        "dry_run": dry,
        "preview": [
            {k: r[k] for k in ("compound_id", "pact", "validation_status", "note")}
            for r in out[:20]
        ],
    }


def import_csv(key: str, text: str, *, dry_run: bool = False) -> dict[str, Any]:
    """Validate and store a CSV of measurements. Invalid rows are rejected and listed; the
    original file is kept unchanged under ``data/feedback/<key>/uploads``."""
    info = target_info(key)
    raw = text.encode()
    if len(raw) > MAX_BYTES:
        raise FeedbackError(f"The file is larger than {MAX_BYTES // 1_000_000} MB.")
    sha = hashlib.sha256(raw).hexdigest()
    rows = list(csv.DictReader(io.StringIO(text.lstrip("﻿"))))
    if not rows:
        raise FeedbackError("The file has no data rows.")
    if len(rows) > MAX_ROWS:
        raise FeedbackError(f"The file has {len(rows)} rows; the limit is {MAX_ROWS}.")
    cols = _col(list(rows[0].keys()))
    missing = [f for f in REQUIRED if not cols[f]]
    if missing:
        raise FeedbackError(
            f"Missing column(s): {', '.join(missing)}. Required: {', '.join(REQUIRED)}."
        )
    prior = next((u for u in uploads(key) if u["sha256"] == sha), None)
    if prior and not dry_run:
        raise FeedbackError(f"This exact file was already imported on {prior['at']}.")
    parsed, rejected = [], []
    for i, row in enumerate(rows, start=2):
        err, rec = _row_error(row, cols, info)
        if err:
            rejected.append({"row": i, "reason": err})
        else:
            parsed.append((i, {k: v for k, v in row.items() if k is not None}, rec))
    name = None
    if not dry_run:
        name = f"{dt.datetime.now(dt.UTC).strftime('%Y%m%dT%H%M%S')}-{sha[:8]}.csv"
        up = _dir(key) / "uploads"
        up.mkdir(parents=True, exist_ok=True)
        (up / name).write_bytes(raw)  # the original, untouched
    res = _ingest(key, parsed, "csv_import", name, dry_run)
    res |= {
        "rows": len(rows),
        "rejected": rejected[:200],
        "n_rejected": len(rejected),
        "sha256": sha,
        "endpoint": info["endpoint"],
    }
    if not dry_run:
        log = uploads(key)
        log.append(
            {
                "file": name,
                "sha256": sha,
                "at": _now(),
                "rows": len(rows),
                **{k: res[k] for k in ("accepted", "known_compound", "conflicts", "n_rejected")},
            }
        )
        _atomic(_dir(key) / "uploads.json", log)
    return res


def uploads(key: str) -> list[dict[str, Any]]:
    p = _dir(key) / "uploads.json"
    return json.loads(p.read_text()) if p.exists() else []


def submit_review(
    key: str, run_name: str, round_n: int, items: list[dict[str, Any]]
) -> dict[str, Any]:
    """Store the numeric values a reviewer recorded in a round as manual measurements.

    Only items with a measured value are submitted; an active/inactive tick alone is not."""
    info = target_info(key)
    parsed, skipped = [], 0
    for it in items:
        v = it.get("measured")
        if v is None:
            skipped += 1
            continue
        std = chemcheck.standardise(it.get("smiles") or "")
        if std is None or not 0.0 <= float(v) <= 13.0:
            skipped += 1
            continue
        rec = {
            "compound_id": str(it.get("id") or std.inchikey[:14]),
            "smiles": std.smiles,
            "inchikey": std.inchikey,
            "endpoint": info["endpoint"],
            "original_value": float(v),
            "original_unit": "pActivity",
            "pact": round(float(v), 4),
            "assay_id": f"review:{run_name}:{round_n}",
            "source": "manual entry via review round",
            "publication": "",
            "date": (it.get("at") or "")[:10],
            "comments": it.get("comment") or "",
        }
        parsed.append((0, {"review_item": it.get("id")}, rec))
    res = _ingest(key, parsed, "manual_review", None, False)
    res["skipped_without_value"] = skipped
    return res


def summary(key: str) -> dict[str, Any]:
    recs = load(key)
    by: dict[str, int] = {}
    for r in recs:
        by[r["validation_status"]] = by.get(r["validation_status"], 0) + 1
    return {
        "total": len(recs),
        "by_status": by,
        "used_for_training": sum(1 for r in recs if r["used_for_training"]),
        "uploads": uploads(key),
        "records": recs[-200:][::-1],
        "endpoint": target_info(key)["endpoint"],
    }


def mark_used(key: str, dataset_inchikeys: set[str], version: str | None) -> None:
    """Record which stored measurements are part of the dataset the active model was trained on."""
    with LOCK:
        recs = load(key)
        for r in recs:
            used = r["validation_status"] == "valid" and r["inchikey"] in dataset_inchikeys
            r["used_for_training"] = used
            r["used_in"] = version if used else None
        if recs:
            _save(key, recs)


def eligible(key: str) -> list[dict[str, Any]]:
    """Valid, quantitative, not-yet-used measurements of compounds new to the training data."""
    return [
        r for r in load(key) if r["validation_status"] == "valid" and not r["used_for_training"]
    ]
