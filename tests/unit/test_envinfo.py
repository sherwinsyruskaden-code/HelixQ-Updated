import sys
from pathlib import Path

from affinitylens.envinfo import (
    TRACKED_PACKAGES,
    collect_environment,
    external_tool_version,
    git_commit,
    package_version,
)


def test_package_version_reports_none_for_missing_distribution() -> None:
    assert package_version("definitely-not-an-installed-distribution") is None


def test_package_version_reports_installed_distribution() -> None:
    assert package_version("pytest")  # pytest is required to run this test


def test_collect_environment_has_expected_structure() -> None:
    report = collect_environment()
    assert report["python"]["executable"] == sys.executable
    assert set(report["packages"]) == set(TRACKED_PACKAGES)
    assert report["cuda"]["torch_installed"] in (True, False)


def test_git_commit_outside_a_repository_is_reported_not_raised(tmp_path: Path) -> None:
    assert git_commit(tmp_path) == {"sha": None, "dirty": None}


def test_missing_external_tool_is_reported_not_raised() -> None:
    assert external_tool_version("definitely-not-a-binary", ["--version"]) == {
        "path": None,
        "version": None,
    }
