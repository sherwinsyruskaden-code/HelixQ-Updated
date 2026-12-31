"""Model files: atomic writes, versions, rollback, corruption, physical bounds, extra metrics."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from affinitylens.discovery import chemcheck
from affinitylens.discovery import targetmodel as tm

ACYL = ["c1ccccc1", "c1ccc(F)cc1", "c1ccc(Cl)cc1", "c1ccncc1", "c1ccc(C)cc1", "c1ccsc1"]
AMINE = ["c1ccccc1", "c1ccc(F)cc1", "CCCC", "C1CCCCC1", "c1ccc(OC)cc1", "CCO", "c1ccncc1", "CC(C)C",
         "c1ccc(C)cc1", "C1CCOC1", "CCOC", "CCCCC", "c1cccnc1", "CC1CC1", "c1ccc(N)cc1", "C1CCNCC1",
         "c1ccc(Cl)cc1", "CC(C)(C)C", "c1ccc2ccccc2c1", "c1ccc(O)cc1"]  # fmt: skip


def _df() -> pd.DataFrame:
    rows = []
    for i, (a, b) in enumerate((a, b) for a in ACYL for b in AMINE):
        s = chemcheck.standardise(f"O=C({a})N{b}")
        rows.append({"smiles": s.smiles, "inchikey": s.inchikey, "pact": 5 + 0.1 * i % 3 + 0.01 * i,
                     "chembl_id": f"X{i}"})  # fmt: skip
    return pd.DataFrame(rows).drop_duplicates("inchikey").reset_index(drop=True)


@pytest.fixture
def runs(monkeypatch, tmp_path):
    monkeypatch.setattr(tm, "RUNS", tmp_path)
    return tmp_path


def _model(df, seed=1, **info):
    m = tm.train(df, key="k", seed=seed, validate=False, info=info or None)
    m.metrics.update(conformal_half_width_90=1.0, status="exploratory")
    return m


def test_provenance_names_the_protein_dataset_and_domain_rule(runs) -> None:
    m = _model(
        _df(), accession="P1", chembl_target="CHEMBL1", endpoint="IC50", dataset_sha256="abc"
    )
    p = m.meta["provenance"]
    assert p["target_info"]["accession"] == "P1" and p["target_info"]["chembl_target"] == "CHEMBL1"
    assert p["applicability_domain"]["min_similarity"] == tm.AD_MIN_SIMILARITY
    assert p["seed"] == 1 and p["trained_at"] and p["data_sha256"] == tm.data_hash(_df())


def test_saving_again_keeps_the_previous_version_and_rollback_restores_it(runs) -> None:
    df = _df()
    first = _model(df, seed=1)
    tm.save(first, "k")
    assert tm.versions("k") == []
    changed = df.copy()
    changed.loc[0, "pact"] += 1.0
    second = _model(changed, seed=2)
    tm.save(second, "k")
    vs = tm.versions("k")
    assert len(vs) == 1
    assert tm.load("k").meta["provenance"]["data_sha256"] == tm.data_hash(changed)
    tm.rollback("k", vs[0])
    assert tm.load("k").meta["provenance"]["data_sha256"] == tm.data_hash(df)
    assert len(tm.versions("k")) == 2  # the model replaced by the rollback is kept too
    assert not list((runs / "k").glob("*.tmp"))
    with pytest.raises(FileNotFoundError):
        tm.rollback("k", "../nope")


def test_a_failed_write_leaves_the_old_model_usable(runs, monkeypatch) -> None:
    tm.save(_model(_df()), "k")
    before = (runs / "k" / "model.joblib").read_bytes()

    def boom(*a, **k):
        raise OSError("disk full")

    monkeypatch.setattr(tm.joblib, "dump", boom)
    with pytest.raises(OSError, match="disk full"):
        tm.save(_model(_df(), seed=5), "k")
    assert (runs / "k" / "model.joblib").read_bytes() == before
    assert tm.load("k") is not None


def test_corrupt_or_foreign_files_are_never_loaded(runs) -> None:
    assert tm.load("none") is None
    (runs / "bad").mkdir()
    (runs / "bad" / "model.joblib").write_bytes(b"not a model")
    with pytest.raises(tm.ModelUnavailable):
        tm.load("bad")
    import joblib

    joblib.dump({"a": 1}, runs / "bad" / "model.joblib")
    with pytest.raises(tm.ModelUnavailable, match="not a valid"):
        tm.load("bad")


def test_intervals_stay_inside_the_physical_range(runs) -> None:
    m = _model(_df())
    m.metrics.update(conformal_half_width_90=20.0, conformal_half_width_90_in_domain=20.0,
                     conformal_half_width_90_out_of_domain=20.0)  # fmt: skip
    p = m.predict(_df().smiles.tolist()[:4])
    lo, hi = tm.PACT_BOUNDS
    assert (p.low >= lo).all() and (p.high <= hi).all() and p.interval_clipped.all()
    assert (p.low <= p.pred).all() and (p.pred <= p.high).all()


def test_validation_reports_mae_r2_pearson_baselines_and_similarity_ranges() -> None:
    m = tm.cross_validate(_df(), folds=3, members=2, boot=30, seed=3)
    for k in ("mae", "r2", "pearson", "mae_nearest_neighbour_baseline", "mae_train_mean_baseline",
              "r2_nearest_neighbour_baseline", "spread_vs_error_spearman", "similarity_vs_error_spearman",
              "interval_coverage_pooled", "interval_mean_width"):  # fmt: skip
        assert np.isfinite(m[k]), k
    bins = m["performance_by_similarity"]
    assert bins and all({"similarity", "n", "mae", "rmse", "coverage"} <= set(b) for b in bins)
    assert sum(b["n"] for b in bins) <= len(_df())
    assert 0.0 <= m["interval_coverage_pooled"] <= 1.0
    assert isinstance(pd.Series(m["conformal_coverage_by_fold"]).mean(), float)
