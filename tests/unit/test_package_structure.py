import importlib

import pytest

# Packages a phase has genuinely implemented. They are exempt from the "PLANNED" guard and are
# expected to contain real modules.
IMPLEMENTED_SUBPACKAGES = [
    "data",  # Phase 1-2
    "features",  # Phase 3
    "metrics",  # Phase 3
    "models",  # Phase 3
    "train",  # Phase 3
    "stats",  # Phase 8
    "uncertainty",  # Phase 8
    "explain",  # Phase 8
    "registry",  # Phase 9
    "infer",  # Phase 9
    "optimize",  # v2 Phase 7
    "ui",  # v2 Phase 9
    "discovery",  # v3
]

PLANNED_SUBPACKAGES = []


@pytest.mark.parametrize("name", PLANNED_SUBPACKAGES)
def test_planned_subpackage_imports_and_declares_it_is_unimplemented(name: str) -> None:
    module = importlib.import_module(f"affinitylens.{name}")
    assert module.__doc__ is not None
    # Honesty guard: a planned package must say so until it is genuinely implemented.
    # When a phase implements a package, update the docstring, STATUS.md and this test.
    assert "PLANNED" in module.__doc__


def test_planned_subpackages_contain_no_code_yet() -> None:
    # Phase 0 must not ship model or science code. Only docstring-only __init__ modules exist.
    import pkgutil

    import affinitylens

    submodules = {
        m.name
        for m in pkgutil.walk_packages(affinitylens.__path__, prefix="affinitylens.")
        if m.name.split(".")[1] in PLANNED_SUBPACKAGES
    }
    assert submodules == {f"affinitylens.{n}" for n in PLANNED_SUBPACKAGES}


@pytest.mark.parametrize("name", IMPLEMENTED_SUBPACKAGES)
def test_implemented_subpackage_does_not_claim_to_be_planned(name: str) -> None:
    module = importlib.import_module(f"affinitylens.{name}")
    assert module.__doc__ is not None
    assert "PLANNED" not in module.__doc__
    assert "IMPLEMENTED" in module.__doc__
