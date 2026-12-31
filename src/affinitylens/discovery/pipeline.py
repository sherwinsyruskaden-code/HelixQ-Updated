"""The discovery run: target in, validated and ranked candidates out, with every stage reported."""

from __future__ import annotations

import json
import logging
import time
from collections.abc import Callable
from dataclasses import dataclass, field
from datetime import UTC, datetime
from typing import Any

import numpy as np
import pandas as pd

from affinitylens.discovery import (
    chemcheck,
    eligibility,
    generate,
    novelty,
    rank,
    support,
    targetmodel,
)
from affinitylens.discovery.sources import ROOT
from affinitylens.discovery.targets import Support, Target, assess_support

log = logging.getLogger(__name__)
DATA = ROOT / "data" / "processed" / "targets"
OUT = ROOT / "runs" / "discovery"
STAGES = [
    "Check the target",
    "Load measured evidence for this target",
    "Train and validate the affinity model",
    "Generate candidate compounds",
    "Validate structures and check feasibility",
    "Predict binding affinity",
    "Check novelty",
    "Rank and select the shortlist",
]


@dataclass
class DiscoveryConfig:
    seed: int = 0
    n_brics: int = 1500
    analogue_parents: int = 120
    novelty_pool: int = 60  # first batch size and step
    novelty_target: int = 80  # stop once this many potentially novel candidates are confirmed
    novelty_max: int = 240  # never send more than this many compounds to the databases
    brics_share: float = 0.2  # share of the novelty-search order reserved for BRICS recombinants
    novelty_seconds: float = 1200.0  # time budget for the whole staged check
    online_novelty: bool = True
    potency_floor: float | None = None  # default: median pActivity of the known actives
    rank: rank.RankConfig = field(default_factory=rank.RankConfig)


@dataclass
class DiscoveryResult:
    target: Target
    support: Support | None
    target_support: dict[str, Any] | None
    unit: str
    model_metrics: dict[str, Any] | None
    evidence: dict[str, Any] | None
    stages: list[dict[str, Any]]
    candidates: pd.DataFrame
    shortlist: pd.DataFrame
    known_group: pd.DataFrame
    rejected: pd.DataFrame
    selection: dict[str, Any]
    config: dict[str, Any]
    stopped_at: str | None = None
    message: str = ""
    created: str = ""

    def save(self) -> Any:
        d = OUT / f"{self.target.key}-{datetime.now(UTC):%Y%m%d-%H%M%S}"
        d.mkdir(parents=True, exist_ok=True)
        self.shortlist.to_csv(d / "shortlist.csv", index=False)
        self.candidates.to_csv(d / "all_candidates.csv", index=False)
        meta = {
            "target": self.target.key, "accession": self.target.accession,
            "target_support": self.target_support, "stages": self.stages, "config": self.config, "selection": self.selection,
            "model_metrics": self.model_metrics, "evidence": self.evidence,
            "stopped_at": self.stopped_at, "message": self.message, "created": self.created,
        }  # fmt: skip
        (d / "run.json").write_text(json.dumps(meta, indent=1, default=str))
        return d


Progress = Callable[[int, str, str], None]


def _unit(measurement: str) -> str:
    return f"p{measurement}" if measurement in {"IC50", "Ki", "Kd"} else "pActivity"


def _diverse_head(cand: pd.DataFrame, n: int, max_sim: float = 0.6) -> pd.DataFrame:
    """Best-scoring candidates, skipping near-copies of ones already taken (so one series cannot fill the pool)."""
    from rdkit import DataStructs

    fps = targetmodel.bit_fps(cand.smiles.tolist())
    picked: list[int] = []
    for i in range(len(cand)):
        if len(picked) >= n:
            break
        if all(DataStructs.TanimotoSimilarity(fps[i], fps[j]) <= max_sim for j in picked):
            picked.append(i)
    return cand.iloc[picked]


def _mixed_head(cand: pd.DataFrame, n: int, brics_share: float) -> pd.DataFrame:
    """Order for the novelty search: best candidates of each family, BRICS reserved a share.

    BRICS recombinants are structurally further from the measured compounds, so the ranking
    penalises them and a pure score order never sends them to the databases (the review in
    ``scripts/review_generation.py`` found 0 to 11 BRICS candidates searched per run). They are
    still ranked on the same score afterwards; this only gives them a chance to be checked.
    """
    is_b = cand.method.astype(str).str.upper().str.startswith("BRICS")
    nb = round(n * brics_share) if is_b.any() else 0
    a = _diverse_head(cand[~is_b], n - nb)
    b = _diverse_head(cand[is_b], nb) if nb else cand.iloc[0:0]
    out, ia, ib = [], 0, 0
    every = max(1, round(1 / brics_share)) if len(b) else 0
    while ia < len(a) or ib < len(b):
        pick_b = ib < len(b) and ((every and (len(out) + 1) % every == 0) or ia >= len(a))
        if pick_b:
            out.append(b.iloc[ib])
            ib += 1
        else:
            out.append(a.iloc[ia])
            ia += 1
    return pd.DataFrame(out) if out else cand.iloc[0:0]


def run(
    target: Target, cfg: DiscoveryConfig | None = None, progress: Progress | None = None
) -> DiscoveryResult:
    cfg = cfg or DiscoveryConfig()
    say = progress or (lambda i, name, detail: None)
    stages: list[dict[str, Any]] = []
    empty = pd.DataFrame()
    res = DiscoveryResult(
        target, None, None, "pActivity", None, None, stages, empty, empty, empty, empty, {},
        {"discovery": {k: v for k, v in cfg.__dict__.items() if k != "rank"}, "rank": cfg.rank.as_dict()},
        created=datetime.now(UTC).isoformat(timespec="seconds"),
    )  # fmt: skip

    def stage(i: int, detail: str, t0: float, **info: Any) -> None:
        stages.append(
            {
                "stage": STAGES[i],
                "detail": detail,
                "seconds": round(time.perf_counter() - t0, 2),
                **info,
            }
        )
        say(i, STAGES[i], detail)

    def stop(i: int, why: str) -> DiscoveryResult:
        res.stopped_at, res.message = STAGES[i], why
        say(i, STAGES[i], "stopped: " + why)
        return res

    # 0. target identity and what the data supports. The Davis/KIBA kinase-panel similarity is kept
    # only as background; it does not decide anything because discovery does not use that model.
    t0 = time.perf_counter()
    say(0, STAGES[0], "running")
    res.target_support = support.assess(target)
    try:
        res.support = assess_support(target.sequence)
    except Exception as exc:
        res.support = None
        log.warning("kinase-panel comparison failed: %s", exc)
    ts = res.target_support
    stage(0, f"{ts['label']}: {ts['summary']}", t0, tier=ts["tier"])

    # 1. measured evidence
    t0 = time.perf_counter()
    path = DATA / f"{target.key}.parquet"
    if not path.exists():
        return stop(
            1, "No curated measured data for this target. Run scripts/build_target_data.py."
        )
    data = pd.read_parquet(path)
    rep = json.loads((DATA / f"{target.key}.report.json").read_text())
    res.evidence, res.unit = rep, _unit(rep["measurement"])
    stage(
        1,
        f"{len(data)} compounds with exact {rep['measurement']} values (ChEMBL biochemical assays)",
        t0,
        **{k: v for k, v in rep.items() if not isinstance(v, (dict, list))},
    )
    elig = rep.get("eligibility") or eligibility.assess(
        eligibility.quality(data, rep), rep.get("measurement")
    )
    if not elig["eligible"]:
        return stop(
            2, "The measured data cannot support a validated model. " + " ".join(elig["reasons"])
        )

    # 2. model
    t0 = time.perf_counter()
    say(2, STAGES[2], "running")
    try:
        model = targetmodel.load(target.key)
    except targetmodel.ModelUnavailable as exc:
        log.warning("%s; it will be rebuilt", exc)
        model = None
    recorded = (model.meta.get("provenance") or {}).get("data_sha256") if model else None
    stale = model is not None and (
        model.meta.get("n_compounds") != len(data)
        or (recorded is not None and recorded != targetmodel.data_hash(data))
    )
    if model is None or stale:
        say(
            2,
            STAGES[2],
            f"Training and validating a new model on {len(data)} compounds (5-fold, by scaffold)",
        )
        model = targetmodel.train(
            data, key=target.key, seed=cfg.seed,
            info={
                "accession": target.accession, "chembl_target": target.chembl_target,
                "organism": target.organism, "endpoint": rep.get("measurement"),
                "endpoint_definition": rep.get("endpoint_definition"),
                "dataset_sha256": rep.get("dataset_sha256"),
                "chembl_release": rep.get("chembl_release"),
                "identification": target.identification,
            },
        )  # fmt: skip
        model.meta["n_compounds"] = len(data)
        targetmodel.save(model, target.key)
    res.model_metrics = model.metrics
    res.target_support = support.assess(target)  # now that validation has been recorded
    m = model.metrics
    stage(
        2,
        f"{m['status']}: scaffold-grouped Spearman {m['spearman']:.2f} "
        f"[{m['spearman_ci'][0]:.2f}, {m['spearman_ci'][1]:.2f}], RMSE {m['rmse']:.2f}",
        t0,
    )
    floor = cfg.potency_floor if cfg.potency_floor is not None else float(np.median(data.pact))

    # 3. generate
    t0 = time.perf_counter()
    say(3, STAGES[3], "running")
    raw = generate.generate(
        data, seed=cfg.seed, n_brics=cfg.n_brics, analogue_parents=cfg.analogue_parents
    )
    known_keys = set(data.inchikey)
    uniq, gcounts = generate.dedupe_against(raw, known_keys)
    stage(
        3,
        f"{gcounts['generated']} made, {gcounts['unique_valid']} unique valid structures",
        t0,
        **gcounts,
    )

    # 4. validate and feasibility
    t0 = time.perf_counter()
    say(4, STAGES[4], "running")
    recs = [chemcheck.assess(s) for s in uniq.smiles]
    ass = pd.DataFrame(recs).drop(columns=["input_smiles", "smiles", "inchikey"], errors="ignore")
    allc = pd.concat([uniq.reset_index(drop=True), ass], axis=1)
    allc["warnings"] = allc["warnings"].apply(list)
    allc["reason"] = allc.fail_reasons.apply(lambda r: "; ".join(r))
    failed = allc[allc.feasibility == "failed"]
    tally = failed.fail_reasons.explode().str.split(":").str[0].value_counts().to_dict()
    stage(
        4,
        f"{int((allc.feasibility != 'failed').sum())} pass, {len(failed)} rejected",
        t0,
        rejected_by=tally,
    )
    ok = allc[allc.feasibility != "failed"].reset_index(drop=True)

    # 5. predict
    t0 = time.perf_counter()
    say(5, STAGES[5], "running")
    pred = model.predict(ok.smiles.tolist())
    ok = pd.concat([ok, pred.drop(columns=["smiles"])], axis=1)
    ok["n_warnings"] = ok["n_warnings"].fillna(0)
    ok["score"] = rank.score(ok, cfg.rank)
    stage(
        5,
        f"{len(ok)} compounds scored; {int((ok.pred >= floor).sum())} at or above the median known active",
        t0,
    )

    # 6. novelty: staged. Best-scoring diverse candidates go to the databases in batches until
    # enough are confirmed potentially novel, the cap is reached or the time budget is used. The
    # rest stay "not_checked": they are never treated as novel.
    t0 = time.perf_counter()
    say(6, STAGES[6], "running")
    refs = [
        novelty.benchmark_reference(),
        novelty.Reference("measured compounds for this target (ChEMBL)", known_keys),
    ]
    cand = ok[ok.pred >= floor].sort_values("score", ascending=False)
    order = _mixed_head(cand, cfg.novelty_max, cfg.brics_share)
    health = novelty.Health()
    deadline = time.monotonic() + cfg.novelty_seconds
    parts: list[pd.DataFrame] = []
    n_novel = 0
    for i in range(0, len(order), cfg.novelty_pool):
        batch = order.iloc[i : i + cfg.novelty_pool]
        rows = [(r.inchikey, r.smiles) for r in batch.itertuples()]
        base_n = sum(len(p) for p in parts)

        def tick(done: int, total: int, r: dict, base_n: int = base_n) -> None:
            if done % 5 == 0:
                say(
                    6,
                    STAGES[6],
                    f"{base_n + done} of up to {len(order)} searched ({health.current})",
                )

        res_b = novelty.classify_many(
            rows, refs, online=cfg.online_novelty, health=health, deadline=deadline, progress=tick
        )
        if res_b:
            parts.append(pd.DataFrame(res_b, index=batch.index[: len(res_b)]))
        n_novel += sum(r["novelty"] == "potentially_novel" for r in res_b)
        say(6, STAGES[6], f"{sum(len(p) for p in parts)} compounds checked, {n_novel} not found")
        if n_novel >= cfg.novelty_target or time.monotonic() > deadline or len(res_b) < len(rows):
            break
    ncol = pd.concat(parts) if parts else pd.DataFrame(index=[], columns=["novelty"])
    ok = ok.join(ncol)
    ok["novelty"] = ok["novelty"].fillna("not_checked")
    counts = ncol.novelty.value_counts().to_dict() if len(ncol) else {}
    n_checked = len(ncol)
    stage(
        6,
        f"{n_checked} of {len(ok)} candidates checked: "
        + (", ".join(f"{v} {k}" for k, v in counts.items()) or "none")
        + f"; {len(ok) - n_checked} not checked",
        t0,
        counts=counts,
        checked=n_checked,
        not_checked=len(ok) - n_checked,
        eligible=len(cand),
        lookup_failures=health.failures,
    )

    # 7. rank and select among potentially novel candidates
    t0 = time.perf_counter()
    say(7, STAGES[7], "running")
    novel = ok[ok.novelty == "potentially_novel"]
    sel, info = rank.select(novel, cfg.rank)
    if len(sel):
        sel["why"] = [rank.explain(r, floor, res.unit) for _, r in sel.iterrows()]
    res.selection = info | {"floor": floor}
    known = ok[ok.novelty.isin(["known_drug", "exact_known", "equivalent_known"])]
    res.candidates, res.shortlist, res.known_group = (
        ok,
        sel,
        known.sort_values("score", ascending=False),
    )
    res.rejected = failed[["candidate_id", "smiles", "method", "reason"]]
    stage(
        7,
        f"{len(sel)} candidates selected from {len(novel)} potentially novel ones",
        t0,
        **{k: v for k, v in info.items() if k != "comparison"},
    )
    if len(sel) < cfg.rank.k:
        res.message = (
            f"Only {len(sel)} candidate(s) passed every filter, so only {len(sel)} are shown. "
            "The list is not padded."
        )
    return res
