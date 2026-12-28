import json
import re

import numpy as np
import pytest

from affinitylens.ui import viewer


def test_conformers_have_consistent_geometry() -> None:
    mol = viewer.build_molecule("CC(=O)Nc1ccc(O)cc1", n_confs=3)
    assert mol is not None
    n = len(mol["atoms"])
    assert n == 11  # paracetamol heavy atoms
    assert all(len(c) == n for c in mol["confs"])
    assert all(0 <= a < n and 0 <= b < n for a, b, _ in mol["bonds"])
    assert mol["rel_energy"][0] == 0.0
    assert mol["rel_energy"] == sorted(mol["rel_energy"])
    # bond lengths are chemically plausible (1.0 to 1.8 angstrom between heavy atoms)
    xyz = np.array(mol["confs"][0])
    for a, b, _ in mol["bonds"]:
        assert 1.0 < np.linalg.norm(xyz[a] - xyz[b]) < 1.8


def test_invalid_smiles_gives_none() -> None:
    assert viewer.build_molecule("not a molecule") is None


def test_scene_html_embeds_data_and_escapes_script_end() -> None:
    mol = viewer.build_molecule("CCO", n_confs=1)
    assert mol is not None
    html = viewer.scene_html([{"name": "</script><b>x", "detail": "d", **mol}], height=300)
    assert "</script><b>" not in html.split("<script>")[1].rsplit("</script>", 1)[0]
    payload = re.search(r"const D=(\{.*?\});const items", html, re.S)
    assert payload is not None
    data = json.loads(payload.group(1))
    assert data["items"][0]["atoms"] == mol["atoms"]
    assert "not a docked pose" in data["note"]
    assert "http" not in html.lower()  # no external scripts or fonts


@pytest.mark.parametrize("size", [91])
def test_oversized_molecule_is_refused(size: int) -> None:
    assert viewer.build_molecule("C" * size) is None
