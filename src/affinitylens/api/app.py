"""AffinityLens web API (FastAPI) and the front end it serves.

Run: uvicorn affinitylens.api.app:app --port 8800
"""

from __future__ import annotations

import io
from contextlib import asynccontextmanager

from fastapi import FastAPI, HTTPException
from fastapi.responses import JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from affinitylens.api import service
from affinitylens.discovery import pipeline, rank
from affinitylens.discovery.sources import ROOT


@asynccontextmanager
async def _lifespan(_app: FastAPI):
    service.recover()  # a search left running by a previous process is not running any more
    yield


app = FastAPI(
    title="AffinityLens", docs_url="/api/docs", openapi_url="/api/openapi.json", lifespan=_lifespan
)


class IdentifyIn(BaseModel):
    sequence: str = Field(min_length=1, max_length=20000)


class RunIn(BaseModel):
    target_key: str | None = None
    ident_id: str | None = None
    k: int = 10
    kappa: float = 1.0
    lam: float = 1.0
    tau: float = 0.4


class RerankIn(BaseModel):
    k: int | None = None
    kappa: float | None = None
    lam: float | None = None
    tau: float | None = None
    warn_penalty: float | None = None
    ad_penalty: float | None = None
    solver: str | None = None


class RecheckIn(BaseModel):
    mode: str = Field(default="retry", pattern="^(retry|more)$")
    limit: int = Field(default=60, ge=1, le=120)


class PredictIn(BaseModel):
    target_key: str
    smiles: str = Field(max_length=2000)


def _run(name: str):
    d = service.RUNS / name
    if not d.is_dir() or ".." in name or not (d / "run.json").exists():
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
    return service.identify(body.sequence)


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


@app.post("/api/runs/{name}/rerank")
def rerank(name: str, body: RerankIn) -> dict:
    return service.rerank(_run(name), body.model_dump())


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


_front = ROOT / "frontend" / "app"
if _front.exists():
    app.mount("/", StaticFiles(directory=_front, html=True), name="front")
