"""End to end: ``pipeline.run`` on a small fixture target, with every network call replaced.

The fixture is a deterministic synthetic compound library, so these tests check that the stages are
wired together correctly (target support, generation, validation, feasibility, prediction,
uncertainty, novelty, ranking, QUBO selection, persistence). They say nothing about the accuracy of
any real model; real-data models are validated separately and reported on the Methods page.
Novelty responses are recorded stand-ins; the optional live check is in ``test_novelty_live.py``.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from rdkit.Chem import Crippen

from affinitylens.discovery import chemcheck, novelty, pipeline, rank, sources, support, targetmodel
from affinitylens.discovery.targets import Target

ACYL = ["c1ccccc1", "c1ccc(F)cc1", "c1ccc(Cl)cc1", "c1ccc(OC)cc1", "c1ccncc1", "c1ccc2ccccc2c1",
        "c1ccsc1", "c1ccc(C)cc1", "c1cc(F)cc(F)c1", "c1ccc(C#N)cc1"]  # fmt: skip
AMINE = ["c1ccccc1", "c1ccc(F)cc1", "c1ccc(Cl)cc1", "c1ccc(OC)cc1", "c1ccncc1", "CCCC", "C1CCCCC1",
         "CC(C)C", "c1ccc(C)cc1", "CCO", "c1ccc(N)cc1", "C1CCNCC1", "CCCCC", "c1ccc(O)cc1",
         "c1cccnc1", "CC1CC1", "c1ccc(cc1)C", "C1CCOC1", "CCOC", "c1ccc(C(F)(F)F)cc1", "CC(C)(C)C",
         "c1ccc2ccccc2c1"]  # fmt: skip
KEY = "fixture_target"
CFG = pipeline.DiscoveryConfig(
    seed=1, n_brics=40, analogue_parents=12, novelty_pool=15, novelty_target=12, novelty_max=45,
    rank=rank.RankConfig(k=5, milp_seconds=5.0),
)  # fmt: skip


def _library() -> pd.DataFrame:
    rows, seen = [], set()
    for a in ACYL:
        for b in AMINE:
            std = chemcheck.standardise(f"O=C({a})N{b}")
            if std is None or std.inchikey in seen:
                continue
            seen.add(std.inchikey)
            m = std.mol
            i = len(rows)
            pact = (
                5.0
                + 0.35 * Crippen.MolLogP(m)
                + 0.6 * sum(at.GetSymbol() == "F" for at in m.GetAtoms())
                + 0.25 * np.sin(i)
            )  # deterministic, learnable, not real biology
            rows.append({"smiles": std.smiles, "inchikey": std.inchikey, "pact": float(pact),
                         "chembl_id": f"FIX{i:04d}", "n_measurements": 1, "spread": 0.0})  # fmt: skip
    return pd.DataFrame(rows)


def _target(key: str = KEY) -> Target:
    return Target(key=key, disease="fixture", name="Fixture protein", organism="none",
                  accession="X00000", sequence="M" * 80, chembl_target="CHEMBLFIX")  # fmt: skip


def _hash(key: str) -> int:
    return int(key[:4], 36)


def _chembl_batch(keys, **kw):
    return {k: ({"chembl_id": f"CHEMBL{_hash(k)}", "name": None, "max_phase": "0"} if _hash(k) % 9 == 0 else None) for k in keys}  # fmt: skip


def _pubchem(key, smiles):
    return ("exact", "CID 1") if _hash(key) % 13 == 0 else ("none", None)


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("world")
    data, models, out = tmp / "data", tmp / "models", tmp / "out"
    data.mkdir()
    mp = pytest.MonkeyPatch()
    mp.setattr(pipeline, "DATA", data)
    mp.setattr(support, "DATA", data)
    mp.setattr(support, "MODELS", models)
    mp.setattr(targetmodel, "RUNS", models)
    mp.setattr(pipeline, "OUT", out)
    mp.setattr(
        pipeline, "assess_support", lambda seq: (_ for _ in ()).throw(RuntimeError("no mmseqs"))
    )
    mp.setattr(
        novelty, "benchmark_reference", lambda: novelty.Reference("fixture benchmark", set())
    )
    mp.setattr(novelty.chembl, "molecules_by_inchikeys", _chembl_batch)
    mp.setattr(novelty.chembl, "molecule_by_inchikey", lambda k, **kw: _chembl_batch([k])[k])
    mp.setattr(novelty.chembl, "molecule_by_connectivity", lambda b, **kw: [])
    mp.setattr(novelty, "_pubchem", _pubchem)
    lib = _library()
    assert len(lib) >= 150
    lib.to_parquet(data / f"{KEY}.parquet")
    (data / f"{KEY}.report.json").write_text(json.dumps({
        "records": len(lib), "compounds": len(lib), "measurement": "IC50", "target": KEY,
        "chembl_target": "CHEMBLFIX", "compounds_with_replicates": 0,
        "compounds_replicates_disagree_over_1_log": 0, "median_pact": float(lib.pact.median()),
        "type_counts": {"IC50": len(lib)}, "source": "synthetic test fixture",
    }))  # fmt: skip
    yield {"data": data, "models": models, "out": out, "lib": lib}
    mp.undo()


@pytest.fixture(scope="module")
def result(world):
    events: list[tuple[int, str, str]] = []
    res = pipeline.run(_target(), CFG, lambda i, n, d: events.append((i, n, d)))
    res.events = events  # type: ignore[attr-defined]
    return res


def test_all_eight_stages_report_in_order(result) -> None:
    assert result.stopped_at is None, result.message
    assert [s["stage"] for s in result.stages] == pipeline.STAGES
    started = [i for i, _, d in result.events if d == "running"]
    assert started == sorted(started)


def test_target_support_is_recorded_and_not_validated_by_default_claims(result) -> None:
    ts = result.target_support
    assert ts["tier"] in {"validated", "unvalidated"} and ts["checks"]
    assert ts["predictions_ok"] == (result.model_metrics["status"] == "validated")


def test_generation_validation_and_feasibility(result) -> None:
    gen = next(s for s in result.stages if s["stage"].startswith("Generate"))
    assert gen["generated"] > 20 and gen["unique_valid"] > 20
    cand = result.candidates
    assert cand.inchikey.is_unique
    assert (cand.feasibility != "failed").all()
    assert {"method", "parents", "seed", "settings", "generator"} <= set(cand.columns)  # provenance
    assert set(result.rejected.columns) >= {"candidate_id", "smiles", "reason"}
    assert result.rejected.reason.str.len().gt(0).all()  # every rejection has a reason


def test_predictions_and_uncertainty_fields(result) -> None:
    c = result.candidates
    assert {"pred", "spread", "low", "high", "in_domain", "nearest_training_similarity"} <= set(
        c.columns
    )
    assert (c.spread >= 0).all() and (c.low < c.pred).all() and (c.pred < c.high).all()
    m = result.model_metrics
    assert np.allclose((c.high - c.low) / 2, c.half_width)
    assert np.allclose(c[c.in_domain].half_width, m["conformal_half_width_90_in_domain"])
    out = c[~c.in_domain]
    assert len(out) == 0 or np.allclose(out.half_width, m["conformal_half_width_90_out_of_domain"])
    assert c.nearest_training_similarity.between(0, 1).all()
    assert (c.score <= c.pred + 1e-9).all()  # penalties only ever lower the score


def test_novelty_statuses_and_evidence(result) -> None:
    c = result.candidates
    assert set(c.novelty) <= set(novelty.CLASSES)
    nov = next(s for s in result.stages if s["stage"].startswith("Check novelty"))
    assert nov["checked"] + nov["not_checked"] == len(c)
    assert nov["checked"] == int((c.novelty != "not_checked").sum())
    assert nov["checked"] <= CFG.novelty_max and nov["lookup_failures"] == {}
    checked = c[c.novelty != "not_checked"]
    assert len(checked) > 0 and checked.novelty_evidence.map(len).gt(0).all()
    known = checked[checked.is_known_active]  # a compound already measured for this target
    assert known.novelty.isin(["exact_known", "known_drug"]).all()
    ex = checked[checked.novelty == "exact_known"]
    assert len(ex) == 0 or ex.novelty_matches.map(len).gt(0).all()
    assert (c[c.novelty == "not_checked"].novelty_evidence.isna()).all()  # never silently "novel"


def test_shortlist_is_a_qubo_selection_from_the_real_pool(result) -> None:
    sel, c = result.shortlist, result.candidates
    pool = c[c.novelty == "potentially_novel"]
    assert len(sel) == min(CFG.rank.k, len(pool)) > 0
    assert set(sel.candidate_id) <= set(pool.candidate_id) and sel.candidate_id.is_unique
    assert (sel.feasibility == "passed").all()
    assert list(sel["rank"]) == list(range(1, len(sel) + 1))
    info = result.selection
    assert info["solver"] == "milp_exact" and info["pool"] == len(pool)
    rows = {r["selector"]: r for r in info["comparison"]}
    assert {"milp_exact", "top_k", "mmr_greedy", "swap_local_search"} <= set(rows)
    assert rows["milp_exact"]["objective"] <= rows["top_k"]["objective"] + 1e-9
    assert rows["milp_exact"]["proved_optimal"]
    assert sel.why.str.len().gt(0).all()


def test_selection_config_is_preserved(result) -> None:
    assert result.config["rank"]["k"] == 5 and result.config["rank"]["solver"] == "milp_exact"
    assert result.selection["config"]["lam"] == CFG.rank.lam


def test_results_persist_and_reload(world, result) -> None:
    d = result.save()
    meta = json.loads((d / "run.json").read_text())
    assert meta["target_support"]["tier"] == result.target_support["tier"]
    assert meta["model_metrics"]["n_compounds"] == len(world["lib"])
    assert [s["stage"] for s in meta["stages"]] == pipeline.STAGES
    back = pd.read_csv(d / "shortlist.csv")
    assert list(back.candidate_id) == list(result.shortlist.candidate_id)
    assert len(pd.read_csv(d / "all_candidates.csv")) == len(result.candidates)


def test_failed_novelty_services_are_never_treated_as_novel(world, monkeypatch) -> None:
    def down(*a, **kw):
        raise sources.SourceError("service down")

    monkeypatch.setattr(novelty.chembl, "molecules_by_inchikeys", down)
    monkeypatch.setattr(novelty.chembl, "molecule_by_inchikey", down)
    monkeypatch.setattr(novelty, "_pubchem", down)
    res = pipeline.run(_target(), CFG)
    c = res.candidates
    assert not (c.novelty == "potentially_novel").any()
    assert (c.novelty == "insufficient_evidence").any()
    assert len(res.shortlist) == 0 and "Only 0" in res.message
    nov = next(s for s in res.stages if s["stage"].startswith("Check novelty"))
    assert nov["lookup_failures"]  # the failures are counted, not hidden
    assert any(
        e["result"] == "error"
        for e in c[c.novelty == "insufficient_evidence"].novelty_evidence.iloc[0]
    )


def test_missing_data_stops_early_with_a_reason(world) -> None:
    res = pipeline.run(_target("no_such_target"), CFG)
    assert res.stopped_at == pipeline.STAGES[1] and "No curated measured data" in res.message
    assert res.target_support["tier"] in {"unvalidated", "no_model"}


def test_too_little_data_stops_before_training(world) -> None:
    lib = world["lib"].head(100)
    lib.to_parquet(world["data"] / "tiny.parquet")
    (world["data"] / "tiny.report.json").write_text(json.dumps({
        "compounds": 100, "measurement": "Ki", "type_counts": {"Ki": 100}, "median_pact": 6.0,
        "compounds_with_replicates": 0, "compounds_replicates_disagree_over_1_log": 0,
    }))  # fmt: skip
    res = pipeline.run(_target("tiny"), CFG)
    assert res.stopped_at == pipeline.STAGES[2] and "At least 150" in res.message
    assert res.target_support["tier"] == "insufficient_data"
    assert not Path(world["models"], "tiny").exists()  # no model was trained


def test_recheck_retries_failed_lookups_and_never_invents_novelty(
    result, world, monkeypatch
) -> None:
    from affinitylens.api import service

    run = result.save()
    df = pd.read_csv(run / "all_candidates.csv")
    checked = df[df.novelty == "potentially_novel"].head(3).index
    df.loc[checked, "novelty"] = "insufficient_evidence"  # as if PubChem had failed for these
    df.to_csv(run / "all_candidates.csv", index=False)
    pool_before = int((df.novelty == "potentially_novel").sum())

    def down(*a, **kw):
        raise sources.SourceError("down")

    monkeypatch.setattr(novelty.chembl, "molecules_by_inchikeys", down)
    out = service.recheck_novelty(run, "retry")
    after = pd.read_csv(run / "all_candidates.csv")
    assert out["changed"] == 0 and (after.loc[checked, "novelty"] == "insufficient_evidence").all()
    assert int((after.novelty == "potentially_novel").sum()) == pool_before  # not promoted

    monkeypatch.setattr(novelty.chembl, "molecules_by_inchikeys", _chembl_batch)
    out = service.recheck_novelty(run, "retry")
    after = pd.read_csv(run / "all_candidates.csv")
    assert (after.loc[checked, "novelty"] != "insufficient_evidence").all()
    assert out["answered"] == 3 and out["shortlist"] == len(pd.read_csv(run / "shortlist.csv"))
    meta = json.loads((run / "run.json").read_text())
    st6 = next(s for s in meta["stages"] if s["stage"] == pipeline.STAGES[6])
    assert st6["counts"].get("insufficient_evidence", 0) == 0
