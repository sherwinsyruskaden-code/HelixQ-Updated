"""Basic facts computed from an amino-acid sequence (no external service)."""

from __future__ import annotations

from collections import Counter

# Average residue masses (Da, residue = amino acid minus water).
MASS = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388, "E": 129.1155,
    "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594, "L": 113.1594, "K": 128.1741,
    "M": 131.1926, "F": 147.1766, "P": 97.1167, "S": 87.0782, "T": 101.1051, "W": 186.2132,
    "Y": 163.1760, "V": 99.1326,
}  # fmt: skip
WATER = 18.01524
# Textbook side-chain and terminal pKa values (EMBOSS set); the pI is an estimate.
_POS = {"K": 10.8, "R": 12.5, "H": 6.5}
_NEG = {"D": 3.9, "E": 4.1, "C": 8.5, "Y": 10.1}
_NTERM, _CTERM = 8.6, 3.6
GROUPS = {
    "Hydrophobic": "AVLIMFWC",
    "Polar": "STNQGPY",
    "Positive": "KRH",
    "Negative": "DE",
}


def molecular_weight(seq: str) -> float:
    return sum(MASS[a] for a in seq) + WATER


def _charge(counts: Counter[str], ph: float) -> float:
    pos = 1 / (1 + 10 ** (ph - _NTERM)) + sum(
        n / (1 + 10 ** (ph - _POS[a])) for a, n in counts.items() if a in _POS
    )
    neg = 1 / (1 + 10 ** (_CTERM - ph)) + sum(
        n / (1 + 10 ** (_NEG[a] - ph)) for a, n in counts.items() if a in _NEG
    )
    return pos - neg


def isoelectric_point(seq: str) -> float:
    counts = Counter(seq)
    lo, hi = 0.0, 14.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if _charge(counts, mid) > 0:
            lo = mid
        else:
            hi = mid
    return round((lo + hi) / 2, 2)


def profile(seq: str) -> dict[str, object]:
    n = len(seq)
    counts = Counter(seq)
    return {
        "length": n,
        "mass_kda": round(molecular_weight(seq) / 1000, 1),
        "pi": isoelectric_point(seq),
        "groups": {g: round(100 * sum(counts[a] for a in aa) / n, 1) for g, aa in GROUPS.items()},
    }
