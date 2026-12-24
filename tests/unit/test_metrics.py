"""Metrics against hand-computed values, including the censoring-aware protocols."""

from __future__ import annotations

import math

import numpy as np
import pytest

from affinitylens.metrics import (
    binder_report,
    c_rmse,
    censor_aware_ci,
    concordance_index,
    davis_report,
    mae,
    pearson,
    regression_report,
    rmse,
    spearman,
)


def test_rmse_and_mae_by_hand() -> None:
    # errors: 1, -1, 2  ->  MSE = 6/3 = 2, MAE = 4/3
    assert rmse([1.0, 2.0, 3.0], [2.0, 1.0, 5.0]) == pytest.approx(math.sqrt(2.0))
    assert mae([1.0, 2.0, 3.0], [2.0, 1.0, 5.0]) == pytest.approx(4 / 3)


def test_perfect_prediction() -> None:
    values = [1.0, 4.0, 2.0, 9.0]
    assert rmse(values, values) == 0.0
    assert pearson(values, values) == pytest.approx(1.0)
    assert spearman(values, values) == pytest.approx(1.0)
    assert concordance_index(values, values) == 1.0


def test_constant_prediction_has_undefined_correlation_not_zero() -> None:
    assert math.isnan(pearson([1.0, 2.0, 3.0], [5.0, 5.0, 5.0]))
    assert math.isnan(spearman([1.0, 2.0, 3.0], [5.0, 5.0, 5.0]))


def test_concordance_index_by_hand() -> None:
    # truth 1<2<3 ; predictions order 1<3<2 -> pairs (1,2)c (1,3)c (2,3)d => 2/3
    assert concordance_index([1, 2, 3], [0.1, 0.9, 0.5]) == pytest.approx(2 / 3)
    assert concordance_index([1, 2, 3], [3, 2, 1]) == 0.0


def test_concordance_index_counts_tied_predictions_as_half() -> None:
    # three comparable pairs, all predicted equal -> 0.5
    assert concordance_index([1, 2, 3], [7, 7, 7]) == pytest.approx(0.5)


def test_concordance_index_is_block_size_invariant() -> None:
    rng = np.random.default_rng(0)
    y, p = rng.normal(size=300), rng.normal(size=300)
    assert concordance_index(y, p, block=7) == pytest.approx(concordance_index(y, p, block=1024))


def test_metrics_reject_bad_inputs() -> None:
    with pytest.raises(ValueError, match="equal length"):
        rmse([1.0, 2.0], [1.0])
    with pytest.raises(ValueError, match="empty"):
        rmse([], [])
    with pytest.raises(ValueError, match="finite"):
        rmse([1.0, float("nan")], [1.0, 2.0])


def test_regression_report_has_the_standard_keys() -> None:
    report = regression_report([1.0, 2.0, 3.0, 4.0], [1.1, 1.9, 3.2, 3.9])
    assert set(report) == {"rmse", "mae", "pearson", "spearman", "ci", "n"}


# --- Davis protocols ------------------------------------------------------------------------------


def test_c_rmse_does_not_penalise_a_censored_pair_predicted_below_the_bound() -> None:
    # one censored pair, prediction 4.0 < 5.0 -> zero error
    assert c_rmse([5.0], [True], [4.0]) == 0.0


def test_c_rmse_penalises_a_censored_pair_predicted_above_the_bound() -> None:
    # censored, predicted 7.0 -> error 2.0 ; exact 8.0 predicted 7.0 -> error 1.0
    # RMSE = sqrt((4 + 1)/2)
    assert c_rmse([5.0, 8.0], [True, False], [7.0, 7.0]) == pytest.approx(math.sqrt(2.5))


def test_c_rmse_ignores_the_placeholder_label_of_censored_pairs() -> None:
    a = c_rmse([5.0, 8.0], [True, False], [6.0, 7.0])
    b = c_rmse([123.0, 8.0], [True, False], [6.0, 7.0])  # censored label value is irrelevant
    assert a == b


def test_c_rmse_differs_from_legacy_rmse_when_a_censored_pair_is_predicted_low() -> None:
    report = davis_report([5.0, 8.0], [True, False], [3.0, 8.0])
    assert report["c_rmse"] == 0.0
    assert report["legacy_rmse"] == pytest.approx(math.sqrt(2.0))  # (3-5)^2 / 2 = 2


def test_censor_aware_ci_excludes_censored_censored_pairs() -> None:
    # two censored pairs only -> nothing comparable
    assert math.isnan(censor_aware_ci([5.0, 5.0], [True, True], [1.0, 9.0]))


def test_censor_aware_ci_ranks_every_exact_pair_above_every_censored_pair() -> None:
    # exact (6.0) vs censored: comparable and predicted correctly -> 1.0
    assert censor_aware_ci([6.0, 5.0], [False, True], [7.0, 3.0]) == 1.0
    # predicted in the wrong order -> 0.0
    assert censor_aware_ci([6.0, 5.0], [False, True], [3.0, 7.0]) == 0.0


def test_censor_aware_ci_by_hand() -> None:
    # exact 6, exact 8, censored. Comparable: (8,6) (8,c) (6,c) = 3 pairs.
    # preds: 8->7, 6->9, c->1.  (8,6): 7>9? no. (8,c) yes. (6,c) yes. => 2/3
    value = censor_aware_ci([8.0, 6.0, 5.0], [False, False, True], [7.0, 9.0, 1.0])
    assert value == pytest.approx(2 / 3)


def test_censor_aware_ci_is_block_size_invariant() -> None:
    rng = np.random.default_rng(1)
    y = rng.uniform(5.1, 10, 200)
    c = rng.random(200) < 0.6
    p = rng.normal(6, 1, 200)
    assert censor_aware_ci(y, c, p, block=9) == pytest.approx(censor_aware_ci(y, c, p, block=512))


def test_binder_labels_are_known_for_every_pair_including_censored() -> None:
    # censored pairs can never be binders (their pKd < 5 < 7)
    y = [8.0, 6.0, 5.0, 5.0]
    c = [False, False, True, True]
    report = binder_report(y, c, [9.0, 6.5, 1.0, 2.0])
    assert report["binder_prevalence"] == pytest.approx(0.25)
    assert report["binder_auroc"] == 1.0


def test_binder_report_is_nan_when_only_one_class_is_present() -> None:
    report = binder_report([5.0, 5.0], [True, True], [1.0, 2.0])
    assert math.isnan(report["binder_auroc"])
    assert report["binder_prevalence"] == 0.0


def test_davis_report_labels_every_protocol_and_counts_censored() -> None:
    report = davis_report([8.0, 6.0, 5.0], [False, False, True], [7.5, 6.5, 4.0])
    assert report["n_total"] == 3.0
    assert report["n_censored"] == 1.0
    assert {"exact_rmse", "c_rmse", "censor_ci", "binder_auroc", "legacy_rmse"} <= set(report)
    assert "rmse" not in report  # never a bare, protocol-less RMSE


def test_exact_metrics_are_omitted_when_there_are_no_exact_pairs() -> None:
    report = davis_report([5.0, 5.0], [True, True], [3.0, 4.0])
    assert not any(key.startswith("exact_") for key in report)
    assert report["c_rmse"] == 0.0
