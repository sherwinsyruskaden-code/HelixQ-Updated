"""Validation is reproducible and the model records what it was built from."""

from __future__ import annotations

import numpy as np
import pandas as pd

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


def test_cross_validation_is_deterministic() -> None:
    df = _df()
    a = tm.cross_validate(df, folds=3, members=2, boot=40, seed=3)
    b = tm.cross_validate(df, folds=3, members=2, boot=40, seed=3)
    for k in ("rmse", "spearman", "conformal_half_width_90", "conformal_half_width_90_in_domain",
              "conformal_half_width_90_out_of_domain"):  # fmt: skip
        assert a[k] == b[k], k
    assert a["spearman_ci"] == b["spearman_ci"] and a["status"] == b["status"]


def test_domain_aware_widths_and_fold_coverage_are_recorded() -> None:
    m = tm.cross_validate(_df(), folds=3, members=2, boot=40, seed=0)
    assert len(m["conformal_coverage_by_fold_domain_aware"]) == 3
    assert 0.0 <= m["share_out_of_domain"] <= 1.0
    assert (
        m["conformal_half_width_90_in_domain"] > 0
        and m["conformal_half_width_90_out_of_domain"] > 0
    )


def test_provenance_identifies_the_data_and_the_software() -> None:
    df = _df()
    p = tm.provenance(df, key="t", seed=1)
    assert p["data_sha256"] == tm.data_hash(df) and len(p["data_sha256"]) == 64
    assert p["features"]["bits"] == 2048 and p["features"]["descriptors"] == tm.DESCRIPTORS
    assert {"rdkit", "xgboost", "scikit-learn", "python"} <= set(p["versions"])
    changed = df.copy()
    changed.loc[0, "pact"] += 1.0
    assert tm.data_hash(changed) != p["data_sha256"]  # a changed measurement is detected
    assert p["xgboost_params"]["n_estimators"] == tm.XGB["n_estimators"] and p["n_members"] == 5


def test_same_seed_gives_the_same_predictions() -> None:
    df = _df()
    a, b = (
        tm.train(df, key="t", seed=2, validate=False),
        tm.train(df, key="t", seed=2, validate=False),
    )
    for m in (a, b):  # no validation was run, so give predict a width to use
        m.metrics.update(conformal_half_width_90=1.0)
    s = df.smiles.tolist()[:5]
    assert np.allclose(a.predict(s).pred, b.predict(s).pred)


def test_predict_reports_the_closest_measured_compound() -> None:
    df = _df()
    m = tm.train(df, key="t", seed=2, validate=False)
    m.metrics.update(conformal_half_width_90=1.0)
    first = df.iloc[0]
    p = m.predict([first.smiles]).iloc[0]
    assert p.nearest_measured_smiles == first.smiles  # a training compound is its own neighbour
    assert p.nearest_training_similarity == 1.0
    assert abs(p.nearest_measured_pact - first.pact) < 1e-9
