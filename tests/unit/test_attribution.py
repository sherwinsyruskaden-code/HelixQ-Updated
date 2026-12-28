from __future__ import annotations

import numpy as np
import pytest

from affinitylens.explain import attribution as at
from affinitylens.features import drug as drug_features

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"


def test_environments_match_the_model_fingerprint():
    envs = at.morgan_environments(ASPIRIN)
    fp = drug_features.morgan_counts([ASPIRIN])[0]
    assert set(envs) == set(np.flatnonzero(fp))


def test_bit_occlusion_recovers_a_known_linear_model():
    fp = drug_features.morgan_counts([ASPIRIN])[0]
    rng = np.random.default_rng(0)
    coef = rng.normal(size=fp.size)

    def score(d, p):  # linear in the drug block, ignores the protein
        return d @ coef

    effects = at.bit_occlusion(score, fp, np.zeros(3, dtype=np.float32), ASPIRIN)
    for e in effects:
        assert e.delta == pytest.approx(float(coef[e.bit] * fp[e.bit]), abs=1e-4)


def test_atom_weights_conserve_the_total_effect():
    fp = drug_features.morgan_counts([ASPIRIN])[0]
    effects = at.bit_occlusion(lambda d, p: d.sum(1), fp, np.zeros(1, np.float32), ASPIRIN)
    w = at.atom_weights(ASPIRIN, effects)
    assert w.sum() == pytest.approx(sum(e.delta for e in effects), rel=1e-6)


def test_window_plan_covers_the_sequence_and_respects_the_cap():
    for n in (10, 15, 100, 961):
        plan = at.window_plan(n, 15, 40)
        assert len(plan) <= 40
        covered = np.zeros(n, bool)
        for s, e in plan:
            covered[s:e] = True
        assert covered.all()


def test_residue_occlusion_finds_the_planted_motif():
    seq = "A" * 40 + "WWWWWW" + "A" * 40

    def score(seqs):  # prediction depends on the number of W residues
        return np.array([q.count("W") for q in seqs], float)

    per, base, _ = at.residue_occlusion(score, seq, window=10)
    assert base == 6
    assert per[40:46].mean() > 5 * max(per[:25].mean(), 1e-9)
    assert per[:20].max() == 0


def test_residue_occlusion_rejects_empty():
    with pytest.raises(ValueError, match="empty"):
        at.window_plan(0, 5, 10)
