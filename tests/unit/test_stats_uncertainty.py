import numpy as np
import pytest

from affinitylens.stats import crossed_bootstrap, pair_losses, paired_difference
from affinitylens.uncertainty import conformal_quantile, coverage_report


def _codes(n_d=20, n_p=15):
    d, p = np.meshgrid(np.arange(n_d), np.arange(n_p), indexing="ij")
    return d.ravel(), p.ravel()


def test_conformal_quantile_hand_values():
    assert conformal_quantile(np.arange(1.0, 10.0), alpha=0.1) == 9.0  # k = ceil(10*.9) = 9 = n
    assert conformal_quantile(np.arange(1.0, 9.0), alpha=0.1) == float("inf")  # k = 9 > n = 8
    assert conformal_quantile(np.arange(1.0, 20.0), alpha=0.1) == 18.0  # ceil(20*.9)=18 of 19
    with pytest.raises(ValueError, match="calibration"):
        conformal_quantile(np.array([]))


def test_conformal_empirical_coverage_under_exchangeability():
    rng = np.random.default_rng(0)
    cal = rng.normal(size=2000)
    test = rng.normal(size=20000)
    rep = coverage_report(cal, np.zeros(2000), test, np.zeros(20000), alpha=0.1)
    assert rep["empirical_coverage"] == pytest.approx(0.9, abs=0.02)


def test_pair_losses_censored_semantics():
    y = np.array([7.0, 5.0, 5.0])
    c = np.array([False, True, True])
    pred = np.array([6.0, 4.0, 6.0])
    out = pair_losses(y, pred, c)
    assert out["c_sq"].tolist() == [1.0, 0.0, 1.0]  # censored only penalised above 5.0
    assert out["sq"].tolist() == [1.0, 1.0, 1.0]
    assert out["exact_mask"].tolist() == [True, False, False]


def test_bootstrap_constant_loss_has_degenerate_interval():
    d, p = _codes()
    res = crossed_bootstrap(np.full(len(d), 4.0), d, p, n_boot=200)
    assert res.estimate == pytest.approx(2.0)
    assert res.low == pytest.approx(2.0)
    assert res.high == pytest.approx(2.0)


def test_bootstrap_interval_contains_estimate_and_widens_with_fewer_entities():
    rng = np.random.default_rng(1)
    widths = []
    for n_d, n_p in ((40, 30), (8, 6)):
        d, p = _codes(n_d, n_p)
        loss = (rng.normal(size=len(d)) + rng.normal(size=n_d)[d]) ** 2
        res = crossed_bootstrap(loss, d, p, n_boot=300)
        assert res.low <= res.estimate <= res.high
        widths.append(res.high - res.low)
    assert widths[1] > widths[0]


def test_paired_difference_identical_models_is_zero_and_better_model_is_negative():
    d, p = _codes()
    loss = np.random.default_rng(2).uniform(1, 2, len(d))
    same = paired_difference(loss, loss, d, p, n_boot=100)
    assert (same.estimate, same.low, same.high) == (0.0, 0.0, 0.0)
    better = paired_difference(loss * 0.5, loss, d, p, n_boot=200)
    assert better.estimate < 0
    assert better.high < 0
