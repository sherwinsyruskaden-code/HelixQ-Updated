import numpy as np
import pandas as pd
import pytest

from affinitylens.features.store import PairFeatures
from affinitylens.models import AdditiveBiasModel, MeanModel, RidgeModel, TaskData, XGBModel
from affinitylens.models.base import training_rows
from affinitylens.train.experiment import RowSpec, select_and_fit


def _task(n_drugs=12, n_prot=10, censor_above=None, seed=0) -> TaskData:
    rng = np.random.default_rng(seed)
    d_feat = rng.normal(size=(n_drugs, 4)).astype("f4")
    p_feat = rng.normal(size=(n_prot, 3)).astype("f4")
    rows = [(d, p) for d in range(n_drugs) for p in range(n_prot)]
    df = pd.DataFrame(rows, columns=["di", "pi"])
    df["drug_id"] = "d" + df.di.astype(str)
    df["protein_id"] = "p" + df.pi.astype(str)
    df["drug_group"] = df["drug_id"]
    df["protein_group"] = df["protein_id"]
    pkd = 6.0 + d_feat[df.di, 0] + 0.5 * p_feat[df.pi, 1] + 0.1 * rng.normal(size=len(df))
    df["pkd"] = np.maximum(pkd, 5.0) if censor_above else pkd
    df["censored"] = (pkd <= 5.0) if censor_above else False
    df["kd_nm"] = 10.0 ** (9.0 - df["pkd"])
    feats = PairFeatures(
        df, [f"d{i}" for i in range(n_drugs)], [f"p{i}" for i in range(n_prot)], [d_feat], [p_feat]
    )
    return TaskData(df, feats, "pkd", "censored", "kd_nm")


def _split(task, frac=0.7, seed=1):
    idx = np.random.default_rng(seed).permutation(len(task.interactions))
    cut = int(frac * len(idx))
    return np.sort(idx[:cut]), np.sort(idx[cut:])


def test_mean_model_predicts_training_mean():
    task = _task()
    train, val = _split(task)
    model = MeanModel().fit(task, train, val)
    assert model.predict(task, val) == pytest.approx(task.labels(train).mean())


def test_bias_model_recovers_additive_structure_and_cold_entity_gets_zero_bias():
    task = _task()
    df = task.interactions
    df["pkd"] = 6.0 + 0.1 * df.di + 0.2 * df.pi  # exactly additive
    train = np.where(df.drug_id != "d0")[0]
    model = AdditiveBiasModel(lam=0.0).fit(task, train, train)
    warm = np.where(df.drug_id == "d3")[0]
    assert np.abs(model.predict(task, warm) - task.labels(warm)).max() < 0.05
    cold = np.where(df.drug_id == "d0")[0]
    assert model.drug_bias_.get("d0") is None
    # A cold drug is predicted with no drug term: mu + protein bias only.
    expected = model.mu_ + np.array([model.protein_bias_[k] for k in df.protein_group.iloc[cold]])
    assert model.predict(task, cold) == pytest.approx(expected)


def test_bias_shrinkage_pulls_toward_zero():
    task = _task()
    train, val = _split(task)
    free = AdditiveBiasModel(lam=0.0).fit(task, train, val)
    shrunk = AdditiveBiasModel(lam=1e6).fit(task, train, val)
    assert max(abs(v) for v in shrunk.drug_bias_.values()) < 1e-3
    assert max(abs(v) for v in free.drug_bias_.values()) > 0.1


def test_training_rows_label_modes():
    task = _task(censor_above=True)
    rows = np.arange(len(task.interactions))
    assert len(training_rows(task, rows, "plain")) == len(rows)
    exact = training_rows(task, rows, "exact_only")
    assert not task.censored(exact).any()
    assert len(exact) < len(rows)
    with pytest.raises(ValueError, match=r"label mode|aft|censored"):
        training_rows(task, rows, "bogus")


def test_ridge_beats_mean_and_rejects_aft():
    task = _task()
    train, val = _split(task)
    ridge = RidgeModel(alpha=1.0).fit(task, train, val)
    mean = MeanModel().fit(task, train, val)
    y = task.labels(val)
    assert np.sqrt(np.mean((ridge.predict(task, val) - y) ** 2)) < np.sqrt(
        np.mean((mean.predict(task, val) - y) ** 2)
    )
    with pytest.raises(ValueError, match=r"label mode|aft|censored"):
        RidgeModel("aft", alpha=1.0).fit(task, train, val)


@pytest.mark.parametrize("mode", ["plain", "exact_only", "aft"])
def test_xgboost_label_modes_learn_signal(mode):
    task = _task(censor_above=True)
    train, val = _split(task)
    model = XGBModel(mode, max_depth=3, n_estimators=150, nthread=2).fit(task, train, val)
    pred = model.predict(task, val)
    assert np.isfinite(pred).all()
    assert np.corrcoef(pred, task.labels(val))[0, 1] > 0.8


@pytest.mark.parametrize("family", [MeanModel, AdditiveBiasModel, RidgeModel, XGBModel])
def test_save_load_roundtrip_preserves_predictions(tmp_path, family):
    task = _task()
    train, val = _split(task)
    kwargs = {"max_depth": 3, "n_estimators": 20, "nthread": 2} if family is XGBModel else {}
    model = family(**kwargs).fit(task, train, val)
    model.save(tmp_path / "m")
    loaded = family.load(tmp_path / "m")
    assert loaded.predict(task, val) == pytest.approx(model.predict(task, val), abs=1e-6)


def test_select_and_fit_uses_validation_and_reports_every_trial():
    task = _task()
    train, val = _split(task)
    spec = RowSpec("ridge", "ridge", "plain", ({"alpha": 0.1}, {"alpha": 1e7}))
    model, info = select_and_fit(spec, task, "kiba", "rmse", train, val, seed=0)
    assert info["selected"] == {"alpha": 0.1}  # the over-regularised point is much worse
    assert len(info["trials"]) == 2
    assert info["val_selected"]["rmse"] == min(t["val"]["rmse"] for t in info["trials"])
    assert isinstance(model, RidgeModel)


def test_davis_selection_uses_censoring_aware_metric():
    task = _task(censor_above=True)
    train, val = _split(task)
    spec = RowSpec("bias", "bias", "plain", ({"lam": 0.0}, {"lam": 5.0}))
    _, info = select_and_fit(spec, task, "davis", "c_rmse", train, val, seed=0)
    assert "c_rmse" in info["val_selected"]
    assert "rmse" not in info["val_selected"]
