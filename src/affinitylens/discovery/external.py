"""Independent external validation of a target model.

Scaffold-grouped cross-validation (see ``targetmodel``) tests chemical generalisation *inside* the
training data. This module asks a different question: how does the trained model do on
measurements it never saw, from sources the training data did not come from?

Source: BindingDB (literature measurements with PubMed ids / DOIs). A record is used only if

* it is for the same protein (UniProt accession) and the **same endpoint** (IC50, Ki or Kd, never mixed);
* its value is exact (no ``>`` or ``<``), positive, and its structure parses;
* it names a publication (PMID or DOI), so independence can be checked at all;
* that publication contributed **nothing** for this target to the training data (checked against
  the training run's documents and against ChEMBL), and
* the compound is **not** in the training set.

What is removed is counted and shown, never hidden. If too little remains, the result is
``limited_external_evidence`` or ``not_externally_validated``; no data are invented and training
records are never reused as a test set.

Statuses: ``independently_validated``, ``limited_external_evidence``, ``inconclusive``,
``failed_external`` (enough data, and the model did not hold up) and ``not_externally_validated``.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import math
import os
import re
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from affinitylens.discovery import chemcheck, sources, targetmodel

BINDINGDB = "https://www.bindingdb.org/rest/getLigandsByUniprots"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
DATA = sources.ROOT / "data" / "processed" / "targets"
MIN_LIMITED, MIN_FULL, MIN_SCAFFOLDS = 10, 50, 15
PASS_SPEARMAN_LOWER = 0.30  # same bar as the internal rule
MAX_PUBLICATIONS = 600
MAX_STORED_RECORDS = 50_000  # every independent compound is stored; the cap only guards file size
STATUS_LABEL = {
    "independently_validated": "Independently validated",
    "limited_external_evidence": "Limited external evidence",
    "inconclusive": "Inconclusive",
    "failed_external": "Did not hold up on independent data",
    "not_externally_validated": "Not externally validated",
}
LIMITATIONS = [
    "BindingDB and ChEMBL both curate the literature, so independence is judged by publication and compound, not by database. A measurement is only used if its publication gave this target no training data.",
    "Assay conditions differ between laboratories; part of any error is measurement disagreement, not model error.",
    "External compounds are mostly close to known chemistry (they are not in the training set, but similar series are), so the result describes that region only.",
    "Predicted activity is not efficacy, selectivity or safety.",
]


def path(key: str) -> Path:
    return DATA / f"{key}.external.json"


def load(key: str) -> dict[str, Any] | None:
    try:
        return json.loads(path(key).read_text(encoding="utf8"))
    except (OSError, json.JSONDecodeError):
        return None


def parse_affinity(text: Any) -> float | None:
    """nM value, or None if censored (``>``, ``<``, ``~``), missing or not positive."""
    s = str(text or "").strip()
    if not re.fullmatch(r"\d+(\.\d+)?([eE][+-]?\d+)?", s):
        return None
    v = float(s)
    return v if v > 0 and math.isfinite(v) else None


def fetch_bindingdb(accession: str) -> list[dict[str, Any]]:
    """Every BindingDB affinity record for a UniProt accession (any endpoint, any value)."""
    rec = sources.fetch(
        BINDINGDB,
        {"uniprot": accession, "cutoff": "10000000", "response": "application/json"},
        timeout=240,
        retries=2,
        allow_404=True,
    )
    if rec.get("status") == 404 or not rec.get("body"):
        return []
    try:
        js = json.loads(rec["body"])
    except json.JSONDecodeError as exc:
        raise sources.SourceError(f"BindingDB returned unreadable data: {exc}") from exc
    return list((js.get("getLindsByUniprotsResponse") or {}).get("affinities") or [])


def _publication(rec: dict[str, Any]) -> str | None:
    pmid, doi = str(rec.get("pmid") or "").strip(), str(rec.get("doi") or "").strip().lower()
    return f"pmid:{pmid}" if pmid.isdigit() else (f"doi:{doi}" if doi else None)


def _chembl_document(pub: str) -> str | None:
    kind, val = pub.split(":", 1)
    js = sources.get_json(
        f"{CHEMBL}/document.json",
        {("pubmed_id" if kind == "pmid" else "doi"): val, "limit": 1},
        pause=0.15,
    )
    docs = js.get("documents") or []
    return docs[0]["document_chembl_id"] if docs else None


def _chembl_has_target_data(doc: str, chembl_target: str) -> bool:
    js = sources.get_json(
        f"{CHEMBL}/activity.json",
        {"document_chembl_id": doc, "target_chembl_id": chembl_target, "limit": 1},
        pause=0.15,
    )
    return int((js.get("page_meta") or {}).get("total_count") or 0) > 0


def shared_publications(
    pubs: list[str], chembl_target: str | None, training_docs: set[str], say: Callable[[str], None]
) -> tuple[set[str], set[str]]:
    """(publications that gave this target training data, publications that could not be checked)."""
    shared: set[str] = set()
    unchecked: set[str] = set()
    for i, pub in enumerate(pubs):
        if i >= MAX_PUBLICATIONS or not chembl_target:
            unchecked.add(pub)
            continue
        if i % 25 == 0:
            say(f"Checking publications for overlap with the training data ({i} of {len(pubs)})")
        try:
            doc = _chembl_document(pub)
            if doc is None:
                continue  # ChEMBL does not hold this publication: it cannot be in the training data
            if doc in training_docs or _chembl_has_target_data(doc, chembl_target):
                shared.add(pub)
        except sources.SourceError:
            unchecked.add(pub)  # unknown, so excluded: never assumed independent
    return shared, unchecked


TARGET_DOCS_MAX_AGE_DAYS = 30
PAGE = 1000


def target_documents(
    chembl_target: str, *, say: Callable[[str], None] = lambda m: None
) -> set[str]:
    """Every ChEMBL document with at least one assay on the target, read page by page.

    The set is returned only if the number of rows read equals the count ChEMBL reports, so a
    publication missing from it really has no data for this target in ChEMBL. It is cached on disk
    for 30 days. Raises SourceError when it cannot be completed.
    """
    cache = DATA / f"{chembl_target}.chembl_assay_docs.json"
    try:
        c = json.loads(cache.read_text(encoding="utf8"))
        age = (dt.datetime.now(dt.UTC) - dt.datetime.fromisoformat(c["fetched"])).days
        if age <= TARGET_DOCS_MAX_AGE_DAYS and c.get("complete"):
            return set(c["documents"])
    except (OSError, ValueError, KeyError, json.JSONDecodeError):
        pass
    docs: set[str] = set()
    offset, total, seen = 0, None, 0
    while total is None or offset < total:
        js = sources.get_json(
            f"{CHEMBL}/assay.json",
            {
                "target_chembl_id": chembl_target,
                "only": "document_chembl_id",
                "limit": PAGE,
                "offset": offset,
            },
            pause=0.3,
            cache=False,
        )
        total = int((js.get("page_meta") or {}).get("total_count") or 0)
        rows = js.get("assays") or []
        if not rows and offset < total:
            raise sources.SourceError(
                "ChEMBL returned an empty page before the end of the assay list"
            )
        seen += len(rows)
        docs.update(r["document_chembl_id"] for r in rows if r.get("document_chembl_id"))
        offset += PAGE
        say(f"Reading the target's ChEMBL assay list ({min(offset, total)} of {total})")
    if seen != total:
        raise sources.SourceError(f"read {seen} of {total} ChEMBL assays for {chembl_target}")
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(
        json.dumps({"fetched": dt.datetime.now(dt.UTC).isoformat(), "complete": True,
                    "assays": total, "documents": sorted(docs)}),
        encoding="utf8",
    )  # fmt: skip
    return docs


def document_index(*, say: Callable[[str], None] = lambda m: None) -> dict[str, str]:
    """Publication key (``pmid:N`` or ``doi:x``) to ChEMBL document id, for every ChEMBL document.

    Read by plain pagination (about a hundred pages), complete or not at all, cached for 30 days and
    shared by every target. Raises SourceError when the list cannot be completed.
    """
    cache = DATA / "chembl_document_index.json"
    try:
        c = json.loads(cache.read_text(encoding="utf8"))
        age = (dt.datetime.now(dt.UTC) - dt.datetime.fromisoformat(c["fetched"])).days
        if age <= TARGET_DOCS_MAX_AGE_DAYS and c.get("complete"):
            return dict(c["index"])
    except (OSError, ValueError, KeyError, json.JSONDecodeError):
        pass
    index: dict[str, str] = {}
    offset, total, seen = 0, None, 0
    while total is None or offset < total:
        js = sources.get_json(
            f"{CHEMBL}/document.json",
            {"only": "document_chembl_id,pubmed_id,doi", "limit": PAGE, "offset": offset},
            pause=0.3,
            cache=False,
        )
        total = int((js.get("page_meta") or {}).get("total_count") or 0)
        rows = js.get("documents") or []
        if not rows and offset < total:
            raise sources.SourceError("ChEMBL returned an empty page before the end of the list")
        seen += len(rows)
        for d in rows:
            doc = d.get("document_chembl_id")
            if doc and d.get("pubmed_id") is not None:
                index[f"pmid:{d['pubmed_id']}"] = doc
            if doc and d.get("doi"):
                index[f"doi:{str(d['doi']).strip().lower()}"] = doc
        offset += PAGE
        say(f"Reading the ChEMBL document list ({min(offset, total)} of {total})")
    if seen != total:
        raise sources.SourceError(f"read {seen} of {total} ChEMBL documents")
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(
        json.dumps({"fetched": dt.datetime.now(dt.UTC).isoformat(), "complete": True,
                    "documents": total, "index": index}),
        encoding="utf8",
    )  # fmt: skip
    return index


def shared_publications_bulk(
    pubs: list[str], chembl_target: str | None, training_docs: set[str], say: Callable[[str], None]
) -> tuple[set[str], set[str]]:
    """Same answer as shared_publications from two complete, cached ChEMBL lists.

    A publication is shared when its ChEMBL document is in the training data or has any assay on
    the target. A publication ChEMBL does not hold cannot be in the training data. If either list
    cannot be completed, the slower per-publication check runs instead; it never assumes
    independence for a publication it could not check.
    """
    if not chembl_target:
        return set(), set(pubs)
    try:
        target_docs = target_documents(chembl_target, say=say)
        index = document_index(say=say)
    except sources.SourceError as exc:
        say(f"Bulk lookup failed ({exc}); checking publications one by one")
        return shared_publications(pubs, chembl_target, training_docs, say)
    shared = {
        p for p in pubs if (doc := index.get(p)) is not None and (doc in training_docs or doc in target_docs)
    }  # fmt: skip
    return shared, set()


def _boot(
    fn: Callable[[np.ndarray], float], idx_n: int, n: int = 1000, seed: int = 0
) -> list[float] | None:
    if idx_n < MIN_LIMITED:
        return None
    rng = np.random.default_rng(seed)
    vals = [fn(rng.integers(0, idx_n, idx_n)) for _ in range(n)]
    vals = [v for v in vals if np.isfinite(v)]
    return (
        [round(float(np.percentile(vals, 2.5)), 3), round(float(np.percentile(vals, 97.5)), 3)]
        if vals
        else None
    )


def _spearman(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) < 3 or np.ptp(a) == 0 or np.ptp(b) == 0:
        return float("nan")
    return float(pd.Series(a).corr(pd.Series(b), method="spearman"))


def metrics(y: np.ndarray, p: np.ndarray, low: np.ndarray, high: np.ndarray, sim: np.ndarray,
            base: np.ndarray, nn: np.ndarray, in_dom: np.ndarray) -> dict[str, Any]:  # fmt: skip
    """Accuracy, baselines, uncertainty and similarity breakdown of predictions against measurements."""
    n = len(y)
    err = p - y

    def rmse(i):
        return float(np.sqrt(np.mean(err[i] ** 2)))

    def mae(i):
        return float(np.mean(np.abs(err[i])))

    all_i = np.arange(n)
    ss_res, ss_tot = float(np.sum(err**2)), float(np.sum((y - y.mean()) ** 2))
    out: dict[str, Any] = {
        "n": n, "mae": round(mae(all_i), 3), "rmse": round(rmse(all_i), 3),
        "mae_ci": _boot(mae, n), "rmse_ci": _boot(rmse, n),
        "r2": round(1 - ss_res / ss_tot, 3) if ss_tot > 0 else None,
        "spearman": round(_spearman(p, y), 3) if n >= 3 else None,
        "spearman_ci": _boot(lambda i: _spearman(p[i], y[i]), n),
        "pearson": round(float(np.corrcoef(p, y)[0, 1]), 3) if n >= 3 and np.ptp(p) and np.ptp(y) else None,
        "baseline_train_mean": {"mae": round(float(np.mean(np.abs(base - y))), 3), "rmse": round(float(np.sqrt(np.mean((base - y) ** 2))), 3)},
        "baseline_nearest_neighbour": {"mae": round(float(np.mean(np.abs(nn - y))), 3), "rmse": round(float(np.sqrt(np.mean((nn - y) ** 2))), 3)},
        "interval_coverage": round(float(np.mean((y >= low) & (y <= high))), 3),
        "interval_mean_width": round(float(np.mean(high - low)), 3),
        "in_domain_share": round(float(np.mean(in_dom)), 3),
    }  # fmt: skip
    bins = [
        (0, 0.4, "below 0.40"),
        (0.4, 0.6, "0.40 to 0.60"),
        (0.6, 0.8, "0.60 to 0.80"),
        (0.8, 1.01, "0.80 and above"),
    ]
    out["by_similarity"] = [
        {"bin": lab, "n": int(m.sum()), "mae": round(float(np.mean(np.abs(err[m]))), 3),
         "coverage": round(float(np.mean((y[m] >= low[m]) & (y[m] <= high[m]))), 3)}
        for lo, hi, lab in bins if (m := (sim >= lo) & (sim < hi)).sum() > 0
    ]  # fmt: skip
    out["beats_train_mean"] = out["rmse"] < out["baseline_train_mean"]["rmse"]
    out["beats_nearest_neighbour"] = out["rmse"] < out["baseline_nearest_neighbour"]["rmse"]
    return out


def decide(n: int, scaffolds: int, m: dict[str, Any] | None) -> tuple[str, str]:
    """(status, plain verdict). Never calls a result validated without enough independent data."""
    if n < MIN_LIMITED or m is None:
        return "not_externally_validated", f"Only {n} independent measurements remained after the overlap checks; at least {MIN_LIMITED} are needed to report anything."  # fmt: skip
    ci = m.get("spearman_ci")
    if n < MIN_FULL or scaffolds < MIN_SCAFFOLDS:
        return "limited_external_evidence", (
            f"{n} independent measurements from {scaffolds} scaffold groups. Metrics are shown, but "
            f"{MIN_FULL} measurements and {MIN_SCAFFOLDS} scaffold groups are needed to judge the model."
        )
    lower = ci[0] if ci else float("nan")
    upper = ci[1] if ci else float("nan")
    if lower >= PASS_SPEARMAN_LOWER and m["beats_train_mean"]:
        return "independently_validated", f"On {n} independent measurements Spearman is {m['spearman']:.2f} (95% interval {lower:.2f} to {upper:.2f}) and the model beats the train-mean baseline."  # fmt: skip
    if upper < PASS_SPEARMAN_LOWER or not m["beats_train_mean"]:
        return "failed_external", f"On {n} independent measurements Spearman is {m['spearman']:.2f} (95% interval {lower:.2f} to {upper:.2f})" + ("" if m["beats_train_mean"] else " and the model does not beat the train-mean baseline") + ". The model did not generalise to this data."  # fmt: skip
    return "inconclusive", f"On {n} independent measurements Spearman is {m['spearman']:.2f} but its 95% interval ({lower:.2f} to {upper:.2f}) spans the pass bar of {PASS_SPEARMAN_LOWER}."  # fmt: skip


def _unavailable(key: str, reason: str, **extra: Any) -> dict[str, Any]:
    return {
        "target": key, "status": "not_externally_validated", "label": STATUS_LABEL["not_externally_validated"],
        "verdict": reason, "validated_at": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "source": "BindingDB", "n": 0, "limitations": LIMITATIONS, **extra,
    }  # fmt: skip


def _accession(key: str, report: dict[str, Any]) -> str | None:
    """The UniProt accession of a target: from its report, else the demo definition, else its key."""
    if report.get("accession"):
        return str(report["accession"])
    from affinitylens.discovery.targets import DEMO_SPECS

    for spec in DEMO_SPECS:
        if spec["key"] == key:
            return str(spec["accession"])
    return key.upper() if re.fullmatch(r"p[0-9][0-9a-z]{4}", key) else None


def _multi_chain(accession: str) -> str | None:
    """Why BindingDB cannot be used for this accession, or None.

    BindingDB lists ligands per UniProt entry, not per chain. An entry that is cut into several
    mature proteins (a viral polyprotein) pools their ligands, which are not measurements of the
    one protein the model was trained on.
    """
    from affinitylens.discovery.targets import SequenceError, fetch_uniprot

    try:
        js = fetch_uniprot(accession)
    except SequenceError as exc:
        return f"UniProt could not be read to check the entry ({exc}). Try again later."
    chains = [f for f in js.get("features", []) if f.get("type") == "Chain"]
    if len(chains) > 1:
        return (
            f"UniProt entry {accession} is cut into {len(chains)} mature proteins and BindingDB "
            "lists ligands per entry, not per chain, so its records mix measurements on different "
            "proteins. They cannot be separated, so no independent check is reported."
        )
    return None


def validate(
    key: str,
    *,
    say: Callable[[str], None] = lambda m: None,
    fetch: Callable[[str], list[dict[str, Any]]] = fetch_bindingdb,
    overlap: Callable[..., tuple[set[str], set[str]]] = shared_publications_bulk,
) -> dict[str, Any]:
    """Run the whole check for one target and store the report. The model is only read."""
    report = json.loads((DATA / f"{key}.report.json").read_text(encoding="utf8"))
    acc, std = _accession(key, report), report.get("measurement")
    if report.get("borrowed_from"):
        out = _unavailable(key, "This is a variant using a reference protein's data, so external data for the reference say nothing about the variant.")  # fmt: skip
        return _store(key, out)
    if acc and (why := _multi_chain(acc)):
        return _store(key, _unavailable(key, why))
    if not acc or not std:
        return _store(
            key, _unavailable(key, "The target has no UniProt accession or endpoint on record.")
        )
    model = targetmodel.load(key)
    if model is None:
        return _store(key, _unavailable(key, "There is no trained model to evaluate."))
    train = pd.read_parquet(DATA / f"{key}.parquet")
    say("Downloading BindingDB records")
    try:
        recs = fetch(acc)
    except sources.SourceError as exc:
        return _store(key, _unavailable(key, f"BindingDB could not be reached ({exc}). Try again later.", error=str(exc)))  # fmt: skip
    flow: dict[str, int] = {"records_downloaded": len(recs)}
    rows = []
    for r in recs:
        if str(r.get("affinity_type")) != std:
            flow["excluded_other_endpoint"] = flow.get("excluded_other_endpoint", 0) + 1
            continue
        v = parse_affinity(r.get("affinity"))
        if v is None:
            flow["excluded_censored_or_invalid_value"] = (
                flow.get("excluded_censored_or_invalid_value", 0) + 1
            )
            continue
        pub = _publication(r)
        if pub is None:
            flow["excluded_no_publication"] = flow.get("excluded_no_publication", 0) + 1
            continue
        s = chemcheck.standardise(str(r.get("smile") or "").split()[0] if r.get("smile") else "")
        if s is None:
            flow["excluded_invalid_structure"] = flow.get("excluded_invalid_structure", 0) + 1
            continue
        rows.append(
            {
                "inchikey": s.inchikey,
                "smiles": s.smiles,
                "pact": 9 - math.log10(v),
                "pub": pub,
                "value_nM": v,
            }
        )
    df = pd.DataFrame(rows, columns=["inchikey", "smiles", "pact", "pub", "value_nM"])
    flow["usable_records_with_provenance"] = len(df)
    before = len(df)
    df = df.drop_duplicates(["inchikey", "pub", "value_nM"])
    flow["duplicate_records_removed"] = before - len(df)
    pubs = sorted(df.pub.unique())
    raw = DATA / f"{key}.raw.parquet"
    docs = set(pd.read_parquet(raw, columns=["document_chembl_id"]).document_chembl_id.dropna()) if raw.exists() else set()  # fmt: skip
    shared, unchecked = (
        overlap(pubs, report.get("chembl_target"), docs, say) if len(df) else (set(), set())
    )
    flow["publications_checked"] = len(pubs) - len(unchecked)
    flow["publications_shared_with_training"] = len(shared)
    flow["publications_unchecked"] = len(unchecked)
    n0 = len(df)
    df = df[~df.pub.isin(shared)]
    flow["excluded_shared_publication"] = n0 - len(df)
    n0 = len(df)
    df = df[~df.pub.isin(unchecked)]
    flow["excluded_publication_unchecked"] = n0 - len(df)
    n0 = len(df)
    df = df[~df.inchikey.isin(set(train.inchikey))]
    flow["excluded_compound_in_training_set"] = n0 - len(df)
    n_meas = len(df)
    g = df.groupby("inchikey").agg(smiles=("smiles", "first"), pact=("pact", "median"), n_measurements=("pact", "size"),
                                   publications=("pub", lambda s: sorted(set(s)))).reset_index()  # fmt: skip
    flow["duplicate_compound_measurements_merged"] = n_meas - len(g)
    flow["independent_compounds"] = len(g)
    base = {
        "target": key,
        "source": "BindingDB",
        "accession": acc,
        "endpoint": std,
        "n": len(g),
        "flow": flow,
        "validated_at": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "model": {
            "dataset_sha256": (model.meta.get("provenance") or {}).get("data_sha256"),
            "trained_at": (model.meta.get("provenance") or {}).get("trained_at"),
        },
        "overlap_checks": [
            {
                "check": "Same endpoint only",
                "result": f"{flow.get('excluded_other_endpoint', 0)} records of other endpoints set aside",
            },
            {
                "check": "Exact values only",
                "result": f"{flow.get('excluded_censored_or_invalid_value', 0)} censored or invalid values set aside",
            },
            {
                "check": "Publication overlap with training data",
                "result": f"{len(shared)} of {len(pubs)} publications shared; {flow['excluded_shared_publication']} records removed; {len(unchecked)} unchecked and excluded",
            },
            {
                "check": "Compound overlap with training set",
                "result": f"{flow['excluded_compound_in_training_set']} records removed",
            },
            {
                "check": "Duplicate measurements",
                "result": f"{flow['duplicate_records_removed']} identical records removed, {flow['duplicate_compound_measurements_merged']} repeat measurements merged by median",
            },
        ],
        "limitations": LIMITATIONS,
    }
    if len(g) < MIN_LIMITED:
        status, verdict = decide(len(g), 0, None)
        return _store(key, base | {"status": status, "label": STATUS_LABEL[status], "verdict": verdict, "scaffold_groups": 0, "metrics": None, "records": []})  # fmt: skip
    say(f"Predicting {len(g)} independent compounds")
    pred = model.predict(g.smiles.tolist())
    y = g.pact.to_numpy(float)
    p = pred.pred.to_numpy(float)
    sim = pred.nearest_training_similarity.to_numpy(float)
    knn = _nn_baseline(train, g.smiles.tolist())
    m = metrics(y, p, pred.low.to_numpy(float), pred.high.to_numpy(float), sim,
                np.full(len(g), float(train.pact.mean())), knn, pred.in_domain.to_numpy(bool))  # fmt: skip
    scaf = len(set(targetmodel.scaffolds(g.smiles.tolist())))
    status, verdict = decide(len(g), scaf, m)
    recs = [
        {"smiles": r.smiles, "measured": round(float(r.pact), 2), "predicted": round(float(pp), 2), "publications": r.publications[:3]}
        for r, pp in zip(g.itertuples(), p, strict=True)
    ]  # fmt: skip
    return _store(key, base | {"status": status, "label": STATUS_LABEL[status], "verdict": verdict, "scaffold_groups": scaf, "metrics": m, "records": recs[:MAX_STORED_RECORDS], "external_sha256": hashlib.sha256("".join(sorted(g.inchikey)).encode()).hexdigest()})  # fmt: skip


def _nn_baseline(train: pd.DataFrame, smiles: list[str]) -> np.ndarray:
    """Activity of the most similar training compound (a strong, assumption-free baseline)."""
    from rdkit import DataStructs

    tf = targetmodel.bit_fps(train.smiles.tolist())
    y = train.pact.to_numpy(float)
    out = []
    for f in targetmodel.bit_fps(smiles):
        sims = DataStructs.BulkTanimotoSimilarity(f, tf)
        out.append(y[int(np.argmax(sims))])
    return np.asarray(out)


def _store(key: str, doc: dict[str, Any]) -> dict[str, Any]:
    p = path(key)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(doc, default=str), encoding="utf8")
    os.replace(tmp, p)
    return doc
