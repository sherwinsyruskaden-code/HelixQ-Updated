"""Deterministic, cacheable drug and protein featurisation.

Status: IMPLEMENTED (Phase 3) for Morgan count fingerprints, RDKit 2-D descriptors and protein
sequence composition. Frozen ESM-2 embeddings are added in Phase 6.
"""

from affinitylens.features.store import (
    DRUG_FEATURES,
    PROTEIN_FEATURES,
    PairFeatures,
    build_pair_features,
)

__all__ = ["DRUG_FEATURES", "PROTEIN_FEATURES", "PairFeatures", "build_pair_features"]
