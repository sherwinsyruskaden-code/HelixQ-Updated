import numpy as np
import pytest

from affinitylens.features.esm import pool_sequence, window_starts


def test_window_starts_cover_and_end_flush():
    assert window_starts(10, window=20, stride=10) == [0]
    starts = window_starts(2500, window=1022, stride=511)
    assert starts[0] == 0
    assert starts[-1] + 1022 == 2500
    covered = np.zeros(2500, bool)
    for s in starts:
        covered[s : s + 1022] = True
    assert covered.all()
    assert window_starts(1022) == [0]
    assert window_starts(1023) == [0, 1]


def _context_free_encoder(residues: str) -> np.ndarray:
    # Embedding depends only on the residue identity, so overlap-averaging must be a no-op.
    table = {
        c: np.array([i, i * i % 7], dtype=np.float64) for i, c in enumerate("ACDEFGHIKLMNPQRSTVWY")
    }
    return np.stack([table[c] for c in residues])


def test_windowed_pooling_equals_unwindowed_for_context_free_encoder():
    rng = np.random.default_rng(0)
    seq = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), size=137))
    whole = pool_sequence(seq, _context_free_encoder, window=1000, stride=500)
    windowed = pool_sequence(seq, _context_free_encoder, window=40, stride=20)
    assert windowed == pytest.approx(whole)


def test_overlap_average_weights_every_residue_once():
    # Encoder returns the window index it was called with in column 0; residues covered by two
    # windows must average the two values, never double count.
    calls = []

    def encode(residues: str) -> np.ndarray:
        calls.append(len(residues))
        return np.full((len(residues), 1), float(len(calls)))

    out = pool_sequence("A" * 30, encode, window=20, stride=10)  # windows: 0-20, 10-30
    # residues 0-9 -> 1.0, 10-19 -> mean(1,2)=1.5, 20-29 -> 2.0 ; overall mean = 1.5
    assert out[0] == pytest.approx(1.5)
