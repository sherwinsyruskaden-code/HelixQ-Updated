import numpy as np
import pytest

from affinitylens.explain.analysis import (
    band_table,
    block_of,
    feature_names,
    morgan_bits,
    novelty_table,
    protein_feature_names,
    tanimoto_nearest,
)


def test_tanimoto_hand_values():
    q = np.array([[1, 1, 0, 0]], dtype=bool)
    r = np.array([[1, 0, 0, 0], [1, 1, 1, 0]], dtype=bool)
    # vs r0: inter 1 / union 2 = 0.5 ; vs r1: inter 2 / union 3 = 0.667 -> max 0.667
    assert tanimoto_nearest(q, r)[0] == pytest.approx(2 / 3)
    assert tanimoto_nearest(r[:1], r[:1])[0] == pytest.approx(1.0)


def test_morgan_bits_identical_molecules_have_similarity_one():
    bits = morgan_bits(["CCO", "CCO", "c1ccccc1"])
    assert tanimoto_nearest(bits[:1], bits[1:2])[0] == pytest.approx(1.0)
    assert tanimoto_nearest(bits[:1], bits[2:])[0] < 0.5


def test_novelty_and_band_tables_are_hand_checkable():
    sim = np.array([0.1, 0.2, 0.55, 0.9])
    sq = np.array([4.0, 4.0, 1.0, 0.0])
    t = novelty_table(sim, sq)
    assert t.n.tolist() == [2, 1, 1]
    assert t.rmse.tolist() == pytest.approx([2.0, 1.0, 0.0])
    b = band_table(np.arange(8.0), np.ones(8), n_bands=4)
    assert b.n.tolist() == [2, 2, 2, 2]
    assert b.rmse.tolist() == pytest.approx([1.0] * 4)


def test_feature_names_match_feature_layout():
    assert len(protein_feature_names()) == 421
    names = feature_names()
    assert block_of(names[0]) == "drug: Morgan counts"
    assert block_of(names[1024]) == "drug: RDKit descriptors"
    assert block_of(names[-1]) == "protein: AAC/DPC/length"
