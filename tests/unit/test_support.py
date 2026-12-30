"""Target support tiers: a sequence being accepted never earns a validated label by itself."""

from __future__ import annotations

import json

import pytest

from affinitylens.discovery import support
from affinitylens.discovery.targets import Target


def _target(**kw) -> Target:
    base = dict(  # noqa: C408
        key="t1", name="Test protein", disease="x", accession="P00000", organism="x",
        sequence="M" * 60, rationale="", chembl_target="CHEMBL1",
    )  # fmt: skip
    return Target(**{**base, **kw})


@pytest.fixture
def dirs(tmp_path, monkeypatch):
    (tmp_path / "data").mkdir()
    (tmp_path / "models" / "t1").mkdir(parents=True)
    monkeypatch.setattr(support, "DATA", tmp_path / "data")
    monkeypatch.setattr(support, "MODELS", tmp_path / "models")
    return tmp_path


def _report(d, **kw):
    rep = {"compounds": 500, "measurement": "IC50", "compounds_with_replicates": 100,
           "compounds_replicates_disagree_over_1_log": 5} | kw  # fmt: skip
    (d / "data" / "t1.report.json").write_text(json.dumps(rep))


def _metrics(d, **kw):
    m = {"status": "validated", "n_scaffold_groups": 200, "spearman": 0.6,
         "spearman_ci": [0.5, 0.7], "meta": {"n_compounds": 500}} | kw  # fmt: skip
    (d / "models" / "t1" / "metrics.json").write_text(json.dumps(m))


def test_unresolved_target_has_no_predictions():
    r = support.assess(None, "not found")
    assert r["tier"] == "unresolved" and not r["can_run"] and not r["predictions_ok"]


def test_no_chembl_link_means_no_model(dirs):
    r = support.assess(_target(chembl_target=None))
    assert r["tier"] == "no_model" and not r["can_run"]


def test_data_not_downloaded_is_not_validated(dirs):
    r = support.assess(_target())
    assert r["tier"] == "unvalidated" and not r["predictions_ok"]


def test_too_little_data(dirs):
    _report(dirs, compounds=40)
    assert support.assess(_target())["tier"] == "insufficient_data"


def test_data_without_validation_is_exploratory(dirs):
    _report(dirs)
    r = support.assess(_target())
    assert r["tier"] == "unvalidated" and r["can_run"] and not r["predictions_ok"]


def test_validated_requires_every_check(dirs):
    _report(dirs)
    _metrics(dirs)
    assert support.assess(_target())["tier"] == "validated"
    _metrics(dirs, status="exploratory")
    assert support.assess(_target())["tier"] == "unvalidated"
    _metrics(dirs, n_scaffold_groups=10)
    assert support.assess(_target())["tier"] == "unvalidated"
    _metrics(dirs, meta={"n_compounds": 400})  # model trained on different data
    assert support.assess(_target())["tier"] == "unvalidated"


def test_inconsistent_replicates_raise_a_caution_not_a_downgrade(dirs):
    _report(dirs, compounds_replicates_disagree_over_1_log=60)
    _metrics(dirs)
    r = support.assess(_target())
    assert r["tier"] == "validated"
    assert any(c["warn"] for c in r["checks"])


def test_real_demo_targets_keep_their_validated_status():
    from affinitylens.discovery import targets

    for d in targets.load_demos():
        if (support.MODELS / d.key / "metrics.json").exists():
            assert support.assess(d)["tier"] == "validated", d.key
