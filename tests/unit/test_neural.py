import numpy as np
import pytest

from helpers.synthetic import make_task as _task
from helpers.synthetic import split as _split

torch = pytest.importorskip("torch")

from affinitylens.models import MLPModel, TwoTowerModel  # noqa: E402
from affinitylens.models.neural import _loss  # noqa: E402


def _small(cls, mode="plain", **kw):
    return cls(mode, width=64, max_epochs=40, patience=6, batch_size=128, **kw)


@pytest.mark.parametrize("cls", [MLPModel, TwoTowerModel])
def test_neural_models_learn_signal_and_are_seed_deterministic(cls):
    task = _task()
    train, val = _split(task)
    a = _small(cls).fit(task, train, val)
    b = _small(cls).fit(task, train, val)
    pred = a.predict(task, val)
    assert np.corrcoef(pred, task.labels(val))[0, 1] > 0.8
    assert pred == pytest.approx(b.predict(task, val), abs=1e-4)


@pytest.mark.parametrize("cls", [MLPModel, TwoTowerModel])
def test_neural_save_load_roundtrip(tmp_path, cls):
    task = _task()
    train, val = _split(task)
    model = _small(cls).fit(task, train, val)
    model.save(tmp_path / "m")
    loaded = cls.load(tmp_path / "m")
    assert loaded.predict(task, val) == pytest.approx(model.predict(task, val), abs=1e-4)


def test_tobit_trains_on_censored_rows_and_rejects_aft():
    task = _task(censor_above=True)
    train, val = _split(task)
    model = _small(MLPModel, "tobit", sigma=1.0).fit(task, train, val)
    assert np.isfinite(model.predict(task, val)).all()
    with pytest.raises(ValueError, match="tobit"):
        MLPModel("aft")


def test_tobit_loss_matches_hand_computation():
    pred = torch.tensor([6.0, 4.0])
    y = torch.tensor([7.0, 5.0])
    censored = torch.tensor([False, True])
    # exact: 0.5 * ((7-6)/1)^2 = 0.5.  censored: -log Phi((5-4)/1) = -log(0.8413447) = 0.1727538
    expected = (0.5 + 0.1727538) / 2
    assert float(_loss("tobit", pred, y, censored, 1.0)) == pytest.approx(expected, abs=1e-5)


def test_tobit_does_not_penalise_censored_prediction_far_below_bound():
    pred = torch.tensor([0.0])
    loss = _loss("tobit", pred, torch.tensor([5.0]), torch.tensor([True]), 1.0)
    assert float(loss) < 1e-5


def test_gnn_graphs_and_model_learn_a_structure_dependent_target(tmp_path):
    from affinitylens.features.graph import ATOM_DIM, build_graphs
    from affinitylens.models.gnn import GNNModel

    g = build_graphs(["CCO", "c1ccccc1"])
    assert g.x.shape == (9, ATOM_DIM)
    assert g.n_mols == 2
    assert len(g.edge_src) == 2 * (2 + 6)  # both directions of 2 + 6 bonds
    assert set(g.node_mol.tolist()) == {0, 1}

    task = _task()
    # Give each synthetic drug a real molecule; the target depends on the drug's ring count.
    smiles = ["C" * (i + 1) if i % 2 == 0 else "c1ccccc1" + "C" * i for i in range(12)]
    object.__setattr__(task, "drug_smiles", tuple(smiles))
    df = task.interactions
    df["pkd"] = 5.0 + 2.0 * (df.di % 2) + 0.05 * np.random.default_rng(0).normal(size=len(df))
    train, val = _split(task)
    model = GNNModel(width=64, hidden=32, max_epochs=60, patience=10, batch_size=128)
    model.fit(task, train, val)
    pred = model.predict(task, val)
    assert np.corrcoef(pred, task.labels(val))[0, 1] > 0.9
    model.save(tmp_path / "g")
    loaded = GNNModel.load(tmp_path / "g")
    loaded._graphs = None
    # bf16 + atomic index_add_ on GPU is not bit-deterministic; weights round-trip within noise.
    assert loaded.predict(task, val) == pytest.approx(pred, abs=0.05)


@pytest.mark.parametrize("cls", [MLPModel, TwoTowerModel])
def test_mc_dropout_samples_vary_are_seeded_and_restore_eval(cls):
    task = _task()
    train, val = _split(task)
    model = _small(cls, dropout=0.3).fit(task, train, val)
    base = model.predict(task, val)
    a = model.predict_mc(task, val, n_samples=12, seed=1)
    b = model.predict_mc(task, val, n_samples=12, seed=1)
    c = model.predict_mc(task, val, n_samples=12, seed=2)
    assert a.shape == (12, len(val))
    assert a.std(0).mean() > 0  # dropout is active
    assert a == pytest.approx(b, abs=1e-5)  # seeded
    assert not np.allclose(a, c)
    assert not model.net_.training  # eval mode restored
    assert model.predict(task, val) == pytest.approx(base, abs=1e-6)
    assert np.corrcoef(a.mean(0), base)[0, 1] > 0.9


def test_mc_dropout_requires_a_fitted_model():
    with pytest.raises(RuntimeError, match="not fitted"):
        MLPModel("plain").predict_mc(_task(), np.arange(3))
