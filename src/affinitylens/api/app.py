"""HelixQ web API (FastAPI) and the front end it serves.

Run: uvicorn affinitylens.api.app:app --port 8800
"""

from __future__ import annotations

import contextlib
import io
import re
import threading
from contextlib import asynccontextmanager

from fastapi import FastAPI, HTTPException
from fastapi.responses import JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from affinitylens.api import service
from affinitylens.discovery import blastjobs, feedback, pipeline, rank, retrain, review, sources
from affinitylens.discovery.sources import ROOT


def _prewarm() -> None:
    """Build the cached view of every run in the background so the first page load is quick."""
    with contextlib.suppress(Exception):  # a failed warm-up must never stop the server
        service.all_entries()


@asynccontextmanager
async def _lifespan(_app: FastAPI):
    blastjobs.recover()  # resume similarity searches still waiting on NCBI
    service.recover()  # a search left running by a previous process is not running any more
    threading.Thread(target=_prewarm, daemon=True).start()
    yield


app = FastAPI(
    title="HelixQ", docs_url="/api/docs", openapi_url="/api/openapi.json", lifespan=_lifespan
)


class IdentifyIn(BaseModel):
    sequence: str = Field(min_length=1, max_length=20000)
    chembl_target: str | None = Field(default=None, pattern=r"^CHEMBL[0-9]{1,9}$")
    organism: str | None = Field(default=None, max_length=80)


KEY = r"^[A-Za-z0-9_]{1,64}$"  # target keys name folders, so they may not contain path characters


class RunIn(BaseModel):
    target_key: str | None = Field(default=None, pattern=KEY)
    ident_id: str | None = Field(default=None, pattern=r"^[a-f0-9]{1,32}$")
    k: int = Field(default=10, ge=1, le=20)
    kappa: float = Field(default=1.0, ge=0, le=10)
    lam: float = Field(default=1.0, ge=0, le=10)
    tau: float = Field(default=0.4, ge=0, le=1)


class RerankIn(BaseModel):
    k: int | None = Field(default=None, ge=1, le=20)
    kappa: float | None = Field(default=None, ge=0, le=10)
    lam: float | None = Field(default=None, ge=0, le=10)
    tau: float | None = Field(default=None, ge=0, le=1)
    warn_penalty: float | None = Field(default=None, ge=0, le=5)
    ad_penalty: float | None = Field(default=None, ge=0, le=5)
    solver: str | None = Field(default=None, pattern="^[a-z_]{1,40}$")


class RecheckIn(BaseModel):
    mode: str = Field(default="retry", pattern="^(retry|more)$")
    limit: int = Field(default=60, ge=1, le=120)


class CsvIn(BaseModel):
    text: str = Field(max_length=2_100_000)
    dry_run: bool = False


class ConfirmIn(BaseModel):
    confirm: bool = False


def _key(key: str) -> str:
    if not re.fullmatch(KEY, key):
        raise HTTPException(404, "No such target")
    return key


def _guard(fn, *args, **kw):
    try:
        return fn(*args, **kw)
    except (feedback.FeedbackError, retrain.RetrainError, ValueError) as exc:
        raise HTTPException(409, str(exc)) from exc


class ReviewIn(BaseModel):
    status: str | None = Field(default=None, pattern="^(pending|tested|skipped)$")
    outcome: str | None = Field(default=None, pattern="^(active|inactive)$")
    measured: float | None = Field(default=None, ge=0, le=13)
    comment: str | None = Field(default=None, max_length=1000)
    reviewer: str | None = Field(default=None, max_length=80)


class PredictIn(BaseModel):
    target_key: str = Field(pattern=KEY)
    smiles: str = Field(max_length=2000)


def _run(name: str):
    d = service.RUNS / name
    if not re.fullmatch(r"[A-Za-z0-9_.-]{1,100}", name) or ".." in name:
        raise HTTPException(404, "No such run")
    if not d.is_dir() or not (d / "run.json").exists():
        raise HTTPException(404, "No such run")
    return d


@app.get("/api/health")
def health() -> dict:
    return {"ok": True}


@app.get("/api/data")
def data() -> JSONResponse:
    return JSONResponse({"targets": service.all_entries()})


@app.get("/api/benchmarks")
def benchmarks() -> dict:
    return service.benchmarks()


@app.get("/api/runs")
def runs() -> list[dict]:
    return [service.run_summary(r) for r in reversed(service.run_dirs())]


@app.get("/api/runs/{name}")
def run_entry(name: str) -> JSONResponse:
    d = _run(name)
    if name in service.JOBS:  # a job id, not a saved run
        raise HTTPException(404)
    return JSONResponse(service.entry(d))


@app.post("/api/identify")
def identify(body: IdentifyIn) -> dict:
    return service.identify(body.sequence, body.chembl_target, body.organism)


@app.get("/api/blast")
def blast_list() -> list:
    return service.blast_status()


@app.post("/api/blast/{jid}/retry")
def blast_retry(jid: str) -> dict:
    if not re.fullmatch(r"[a-f0-9]{32}", jid):
        raise HTTPException(404, "No such search")
    try:
        return service.blast_retry(jid)
    except sources.SourceError as exc:
        raise HTTPException(409, str(exc)) from exc


@app.get("/api/identify/{jid}")
def identify_status(jid: str) -> dict:
    st = service.identify_status(jid)
    if st is None:
        raise HTTPException(404, "No such identification")
    return st


@app.post("/api/jobs")
def start(body: RunIn) -> dict:
    t = service.resolved(body.ident_id) if body.ident_id else None
    if t is None and body.target_key:
        t = service.target_by_key(body.target_key)
    if t is None:
        raise HTTPException(400, "Choose one of the verified targets or identify a protein first.")
    cfg = pipeline.DiscoveryConfig(
        rank=rank.RankConfig(
            k=max(1, min(body.k, 20)), kappa=body.kappa, lam=body.lam, tau=body.tau
        )
    )
    try:
        return service.start_job(t, cfg).public()
    except RuntimeError as exc:
        raise HTTPException(409, str(exc)) from exc


@app.get("/api/jobs")
def recent_jobs() -> list[dict]:
    return service.recent_jobs()


@app.get("/api/jobs/{job_id}")
def job(job_id: str) -> dict:
    j = service.job_public(job_id)
    if j is None:
        raise HTTPException(404, "No such job")
    return j


@app.post("/api/jobs/{job_id}/cancel")
def cancel(job_id: str) -> dict:
    j = service.cancel_job(job_id)
    if j is None:
        raise HTTPException(409, "That search is not running.")
    return j


@app.post("/api/runs/{name}/recheck-novelty")
def recheck(name: str, body: RecheckIn) -> dict:
    try:
        return service.recheck_novelty(_run(name), body.mode, body.limit)
    except ValueError as exc:
        raise HTTPException(409, str(exc)) from exc


@app.get("/api/runs/{name}/novelty")
def novelty_get(name: str) -> dict:
    return service.novelty_state(_run(name))


@app.post("/api/runs/{name}/novelty")
def novelty_post(name: str, body: RecheckIn) -> dict:
    try:
        return service.novelty_start(_run(name), body.mode, body.limit)
    except ValueError as exc:
        raise HTTPException(409, str(exc)) from exc


@app.get("/api/targets/{key}/external-validation")
def external_get(key: str) -> dict:
    if not re.fullmatch(KEY, key):
        raise HTTPException(404, "No such target")
    return service.external_get(key)


@app.post("/api/targets/{key}/external-validation")
def external_post(key: str) -> dict:
    if not re.fullmatch(KEY, key):
        raise HTTPException(404, "No such target")
    try:
        return service.external_start(key)
    except ValueError as exc:
        raise HTTPException(409, str(exc)) from exc


@app.get("/api/targets/{key}/feedback")
def feedback_get(key: str) -> dict:
    return _guard(service.feedback_get, _key(key))


@app.post("/api/targets/{key}/feedback/import")
def feedback_import(key: str, body: CsvIn) -> dict:
    return _guard(feedback.import_csv, _key(key), body.text, dry_run=body.dry_run)


@app.post("/api/runs/{name}/review/{n}/submit")
def feedback_review(name: str, n: int) -> dict:
    return _guard(service.feedback_submit_review, _run(name), n)


@app.post("/api/targets/{key}/retrain")
def retrain_start(key: str) -> dict:
    return _guard(retrain.start, _key(key))


@app.get("/api/targets/{key}/retrain")
def retrain_status(key: str) -> dict:
    return _guard(retrain.status, _key(key))


@app.get("/api/targets/{key}/models")
def models_get(key: str) -> dict:
    return _guard(retrain.models, _key(key))


@app.post("/api/targets/{key}/models/candidates/{cid}/promote")
def models_promote(key: str, cid: str, body: ConfirmIn) -> dict:
    return _guard(retrain.promote, _key(key), cid, confirm=body.confirm)


@app.post("/api/targets/{key}/models/candidates/{cid}/discard")
def models_discard(key: str, cid: str) -> dict:
    return _guard(retrain.discard, _key(key), cid)


@app.post("/api/targets/{key}/models/versions/{version}/rollback")
def models_rollback(key: str, version: str, body: ConfirmIn) -> dict:
    return _guard(retrain.rollback, _key(key), version, confirm=body.confirm)


@app.post("/api/runs/{name}/rerank")
def rerank(name: str, body: RerankIn) -> dict:
    return service.rerank(_run(name), body.model_dump())


@app.get("/api/runs/{name}/review")
def review_get(name: str) -> dict:
    return service.review_get(_run(name))


@app.put("/api/runs/{name}/review/{rnd}/{cid}")
def review_put(name: str, rnd: int, cid: str, body: ReviewIn) -> dict:
    try:
        return service.review_update(_run(name), rnd, cid, body.model_dump(exclude_unset=True))
    except review.ReviewError as exc:
        raise HTTPException(409, str(exc)) from exc


@app.post("/api/runs/{name}/review/{rnd}/close")
def review_close(name: str, rnd: int) -> dict:
    try:
        return service.review_close(_run(name), rnd)
    except review.ReviewError as exc:
        raise HTTPException(409, str(exc)) from exc


@app.post("/api/predict")
def predict(body: PredictIn) -> dict:
    return service.predict(body.target_key, body.smiles)


@app.get("/api/runs/{name}/export.csv")
def export_csv(name: str) -> Response:
    e = service.entry(_run(name))
    buf = io.StringIO()
    service.to_frame(e["candidates"], e["unit"], e["key"]).to_csv(buf, index=False)
    return Response(buf.getvalue(), media_type="text/csv",
                    headers={"Content-Disposition": f'attachment; filename="{name}-shortlist.csv"'})  # fmt: skip


@app.get("/api/runs/{name}/export.json")
def export_json(name: str) -> Response:
    import json

    doc = service.export_document(service.entry(_run(name)))
    return Response(json.dumps(doc, indent=1, default=str), media_type="application/json",
                    headers={"Content-Disposition": f'attachment; filename="{name}.json"'})  # fmt: skip


class _Fresh(StaticFiles):
    """Static files that the browser must revalidate, so an updated page is never served stale."""

    def file_response(self, *args, **kwargs):
        r = super().file_response(*args, **kwargs)
        r.headers["Cache-Control"] = "no-cache"
        return r


_front = ROOT / "frontend" / "app"
if _front.exists():
    app.mount("/", _Fresh(directory=_front, html=True), name="front")
