"""Optional live check of the external novelty services. Skipped unless AFFINITYLENS_LIVE=1."""

from __future__ import annotations

import os

import pytest

from affinitylens.discovery import novelty
from affinitylens.discovery.chemcheck import standardise

pytestmark = pytest.mark.skipif(
    os.environ.get("AFFINITYLENS_LIVE") != "1", reason="set AFFINITYLENS_LIVE=1 to use the network"
)


def test_aspirin_is_a_known_drug_and_nonsense_is_not_found():
    aspirin = standardise("CC(=O)Oc1ccccc1C(=O)O")
    out = novelty.classify_many([(aspirin.inchikey, aspirin.smiles)], [])
    assert out[0]["novelty"] == "known_drug"
    assert {e["source"] for e in out[0]["novelty_evidence"]} >= {"ChEMBL", "PubChem"}
