"""Human review rounds: recording results, closing a round, choosing the next one."""

import pandas as pd
import pytest

from affinitylens.api import service
from affinitylens.discovery import review

ASPIRIN = "O=C(Nc1ccc(OC)cc1)c1ccc(CN2CCCC2)cc1Cl"
ASPIRIN_ISH = "O=C(Nc1ccc(OCC)cc1)c1ccc(CN2CCCC2)cc1Cl"  # similarity 0.80
OTHER = "CCN(CC)CCNC(=O)c1ccc(N)cc1"
THIRD = "c1ccc2[nH]ccc2c1"


def cand(i, smi, pred=7.0):
    return {"id": i, "smiles": smi, "rank": 1, "pred": pred, "low": pred - 1, "high": pred + 1}


@pytest.fixture
def run(tmp_path):
    (tmp_path / "run.json").write_text("{}")
    review.ensure(tmp_path, [cand("a", ASPIRIN), cand("b", OTHER), cand("c", THIRD)])
    return tmp_path


def decide(run, n, cid, **p):
    return review.update_item(run, n, cid, p)


def test_first_round_is_the_shortlist_and_starts_undecided(run) -> None:
    doc = review.load(run)
    assert [i["id"] for i in doc["rounds"][0]["items"]] == ["a", "b", "c"]
    assert {i["status"] for i in doc["rounds"][0]["items"]} == {"pending"}
    assert review.ensure(run, [cand("z", THIRD)]) == doc  # never overwritten


def test_round_cannot_close_until_every_compound_has_a_result(run) -> None:
    rnd = review.load(run)["rounds"][0]
    assert "still have no decision" in review.readiness(rnd)
    decide(run, 1, "a", status="skipped")
    decide(run, 1, "b", status="skipped")
    decide(run, 1, "c", status="skipped")
    assert "at least one" in review.readiness(review.load(run)["rounds"][0])
    decide(run, 1, "a", status="tested")
    assert "outcome" in review.readiness(review.load(run)["rounds"][0])
    decide(run, 1, "a", outcome="inactive", measured=4.2, comment="no inhibition", reviewer="R")
    assert review.readiness(review.load(run)["rounds"][0]) == ""


def test_bad_input_is_refused(run) -> None:
    for patch in ({"status": "done"}, {"outcome": "maybe"}, {"measured": 20}, {"measured": "x"}):
        with pytest.raises(review.ReviewError):
            decide(run, 1, "a", **patch)
    with pytest.raises(review.ReviewError, match="not in this round"):
        decide(run, 1, "nope", status="tested")
    with pytest.raises(review.ReviewError, match="no round 9"):
        decide(run, 9, "a", status="tested")


def test_leaving_tested_clears_outcome_and_value(run) -> None:
    decide(run, 1, "a", status="tested", outcome="active", measured=8.0)
    doc = decide(run, 1, "a", status="skipped")
    item = doc["rounds"][0]["items"][0]
    assert item["outcome"] is None and item["measured"] is None


def _close(run, rows):
    def build(doc):
        pool = pd.DataFrame(rows, columns=["candidate_id", "smiles"])
        kept, stats = review.pool_filter(doc)(pool)
        cands = [cand(r.candidate_id, r.smiles) for r in kept.itertuples()]
        review.annotate(cands, doc)
        return cands, str(stats)

    return review.close_round(run, 1, build)


def test_closing_offers_new_compounds_and_drops_analogues_of_inactive_ones(run) -> None:
    decide(run, 1, "a", status="tested", outcome="inactive", measured=3.0)
    decide(run, 1, "b", status="tested", outcome="active", measured=8.0)
    decide(run, 1, "c", status="skipped")
    rows = [("a", ASPIRIN), ("n1", ASPIRIN_ISH), ("n2", "CCCCCCCCO"), ("n3", OTHER + "C")]
    doc = _close(run, rows)
    r1, r2 = doc["rounds"]
    assert r1["done"] and not r2["done"] and r2["n"] == 2
    ids = [i["id"] for i in r2["items"]]
    assert "a" not in ids  # already offered
    assert "n1" not in ids  # near an inactive compound
    assert {"n2", "n3"} <= set(ids)
    n3 = next(i for i in r2["items"] if i["id"] == "n3")
    assert n3["context"]["id"] == "b" and n3["context"]["outcome"] == "active"
    with pytest.raises(review.ReviewError, match="closed"):
        decide(run, 1, "a", comment="late")
    with pytest.raises(review.ReviewError, match="already closed"):
        review.close_round(run, 1, lambda d: ([], ""))


def test_failed_build_leaves_the_round_open(run) -> None:
    for c in "abc":
        decide(run, 1, c, status="tested", outcome="active")

    def boom(doc):
        raise review.ReviewError("pool empty")

    with pytest.raises(review.ReviewError, match="pool empty"):
        review.close_round(run, 1, boom)
    assert not review.load(run)["rounds"][0]["done"]


def test_summary_compares_predictions_with_measurements(run) -> None:
    decide(run, 1, "a", status="tested", outcome="active", measured=7.5)  # pred 7.0 [6, 8]
    decide(run, 1, "b", status="tested", outcome="inactive", measured=4.0)  # outside
    decide(run, 1, "c", status="skipped")
    doc = _close(run, [("n", "CCCCCCCCO")])
    s = review.summary(doc)
    assert (s["tested"], s["active"], s["inactive"], s["measured"]) == (2, 1, 1, 2)
    assert s["inside_interval"] == 1 and s["mae"] == 1.75


def test_service_close_reports_when_the_pool_is_used_up(run, monkeypatch) -> None:
    monkeypatch.setattr(
        service, "entry", lambda r: {"candidates": [cand("a", ASPIRIN)], "unit": "pIC50"}
    )
    monkeypatch.setattr(
        service,
        "rerank",
        lambda r, p, f=None: {"candidates": [], "pool": 0, "removed": {}, "config": {"k": 10}},
    )
    service.review_update(run, 1, "a", {"status": "tested", "outcome": "active"})
    service.review_update(run, 1, "b", {"status": "skipped"})
    service.review_update(run, 1, "c", {"status": "skipped"})
    with pytest.raises(review.ReviewError, match="No new candidates"):
        service.review_close(run, 1)
