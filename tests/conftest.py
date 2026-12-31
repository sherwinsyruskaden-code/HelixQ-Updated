from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session")
def repo_root() -> Path:
    return REPO_ROOT


@pytest.fixture
def default_config_path(repo_root: Path) -> Path:
    return repo_root / "configs" / "default.yaml"


@pytest.fixture(autouse=True)
def _no_pubchem_batch_traffic(request, monkeypatch):
    """Tests never reach PubChem; those that exercise the batch lookup patch it themselves."""
    if request.node.get_closest_marker("pubchem_batch"):
        return
    from affinitylens.discovery import novelty

    monkeypatch.setattr(novelty, "pubchem_exact_batch", lambda keys: {})
