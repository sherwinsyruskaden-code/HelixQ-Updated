"""Live check of protein identification (UniProt + ChEMBL). Skipped unless AFFINITYLENS_LIVE=1."""

import os

import pytest

from affinitylens.discovery import resolve, uniprot

pytestmark = pytest.mark.skipif(
    os.environ.get("AFFINITYLENS_LIVE") != "1", reason="set AFFINITYLENS_LIVE=1 to use the network"
)


def test_bace1_sequence_resolves_to_its_reviewed_entry_and_chembl_target() -> None:
    seq = uniprot.entry("P56817")["sequence"]
    r = resolve.identify(seq, similarity=False)
    assert r.match["accession"] == "P56817" and r.match["reviewed"]
    assert r.target is not None and r.target.chembl_target == "CHEMBL4822"
    assert not r.needs_selection


def test_protein_without_binding_data_is_refused() -> None:
    r = resolve.identify(uniprot.entry("P01308")["sequence"], similarity=False)
    assert "no exact binding" in r.problem
