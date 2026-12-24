import numpy as np
import pandas as pd
import pytest

from affinitylens.features import drug, protein
from affinitylens.features.store import drug_matrix, protein_matrix


def test_aac_is_a_distribution_with_hand_counts():
    v = protein.aac("AAAC")
    assert v.sum() == pytest.approx(1.0)
    assert v.max() == pytest.approx(0.75)


def test_dpc_counts_ordered_dipeptides():
    v = protein.dpc("AAC")  # AA, AC
    assert v.sum() == pytest.approx(1.0)
    assert (v > 0).sum() == 2
    assert v.max() == pytest.approx(0.5)


def test_sequence_features_shape_and_nonstandard_residues_do_not_crash():
    out = protein.sequence_features(["ACDEFGHIKLMNPQRSTVWY", "AXZ"])
    assert out.shape == (2, 421)
    assert np.isfinite(out).all()


def test_morgan_counts_shape_dtype_and_identity():
    m = drug.morgan_counts(["CCO", "CCO", "c1ccccc1"])
    assert m.shape == (3, 1024)
    assert m.dtype == np.float32
    assert np.array_equal(m[0], m[1])
    assert not np.array_equal(m[0], m[2])


def test_descriptors_are_finite():
    d = drug.rdkit_descriptors(["CCO", "c1ccccc1O"])
    assert d.shape[0] == 2
    assert np.isfinite(d).all()


def test_feature_cache_is_content_addressed(tmp_path):
    drugs = pd.DataFrame({"smiles_canonical": ["CCO", "CCN"]})
    first = drug_matrix(drugs, "morgan", tmp_path)
    cached = list(tmp_path.glob("*"))
    assert cached
    again = drug_matrix(drugs, "morgan", tmp_path)
    assert np.array_equal(first, again)
    changed = drug_matrix(pd.DataFrame({"smiles_canonical": ["CCO", "CCC"]}), "morgan", tmp_path)
    assert not np.array_equal(first[1], changed[1])  # a changed SMILES never serves stale rows
    prot = protein_matrix(pd.DataFrame({"sequence": ["ACD", "WWW"]}), "aac_dpc", tmp_path)
    assert prot.shape == (2, 421)


def test_unknown_feature_kind_is_rejected(tmp_path):
    with pytest.raises(ValueError, match="unknown drug features"):
        drug_matrix(pd.DataFrame({"smiles_canonical": ["C"]}), "nope", tmp_path)
