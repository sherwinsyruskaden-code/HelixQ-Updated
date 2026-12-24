"""Integrity gate and manifest writing, including the tamper cases that must fail."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from affinitylens.data import sources
from affinitylens.data.manifest import (
    DataIntegrityError,
    build_manifest,
    check_files,
    sha256_of,
    verify,
    write_manifest,
)
from affinitylens.data.sources import RAW_FILES, RawFile, files_for


def _planted(tmp_path: Path, payload: bytes) -> tuple[Path, RawFile]:
    """Write ``payload`` and return a registry entry whose digest describes it exactly."""
    path = tmp_path / "davis" / "tiny.txt"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(payload)
    entry = RawFile(
        dataset="davis",
        filename="tiny.txt",
        sha256=hashlib.sha256(payload).hexdigest(),
        size_bytes=len(payload),
        git_blob_sha="0" * 40,
        role="synthetic fixture",
        used=True,
    )
    return path, entry


def test_sha256_of_matches_hashlib(tmp_path: Path) -> None:
    payload = b"affinity\n" * 1000
    path, _ = _planted(tmp_path, payload)
    assert sha256_of(path) == hashlib.sha256(payload).hexdigest()


def test_verify_accepts_a_matching_file(tmp_path: Path) -> None:
    _, entry = _planted(tmp_path, b"exact bytes")
    checks = verify(tmp_path, [entry])
    assert [c.ok for c in checks] == [True]
    assert checks[0].describe().endswith(": ok")


def test_verify_rejects_altered_content(tmp_path: Path) -> None:
    path, entry = _planted(tmp_path, b"original")
    path.write_bytes(b"tampered")
    with pytest.raises(DataIntegrityError, match="sha256"):
        verify(tmp_path, [entry])


def test_verify_rejects_a_truncated_file(tmp_path: Path) -> None:
    path, entry = _planted(tmp_path, b"0123456789")
    path.write_bytes(b"01234")
    with pytest.raises(DataIntegrityError, match="size"):
        verify(tmp_path, [entry])


def test_verify_rejects_a_missing_file(tmp_path: Path) -> None:
    path, entry = _planted(tmp_path, b"gone soon")
    path.unlink()
    with pytest.raises(DataIntegrityError, match="MISSING"):
        verify(tmp_path, [entry])


def test_check_files_reports_without_raising(tmp_path: Path) -> None:
    path, entry = _planted(tmp_path, b"original")
    path.write_bytes(b"different")
    checks = check_files(tmp_path, [entry])
    assert checks[0].ok is False


def test_manifest_records_provenance_and_mismatches(tmp_path: Path, monkeypatch) -> None:
    path, entry = _planted(tmp_path, b"original")
    monkeypatch.setattr("affinitylens.data.manifest.RAW_FILES", [entry])
    manifest = build_manifest(tmp_path)
    assert manifest["upstream_commit"] == sources.UPSTREAM_COMMIT
    assert manifest["files"][0]["matches_pinned_registry"] is True
    assert manifest["files"][0]["url"].endswith("/davis/tiny.txt")

    path.write_bytes(b"tampered")
    assert build_manifest(tmp_path)["files"][0]["matches_pinned_registry"] is False


def test_write_manifest_emits_sorted_json(tmp_path: Path, monkeypatch) -> None:
    _, entry = _planted(tmp_path, b"original")
    monkeypatch.setattr("affinitylens.data.manifest.RAW_FILES", [entry])
    destination = tmp_path / "out" / "MANIFEST.json"
    write_manifest(tmp_path, destination)
    text = destination.read_text(encoding="utf-8")
    assert text.endswith("\n")
    assert json.loads(text)["manifest_version"] == 1


def test_registry_pins_a_commit_not_a_branch() -> None:
    assert len(sources.UPSTREAM_COMMIT) == 40
    for entry in RAW_FILES:
        assert sources.UPSTREAM_COMMIT in entry.url
        assert len(entry.sha256) == 64
        assert entry.size_bytes > 0


def test_registry_has_no_duplicate_paths() -> None:
    paths = [f.relative_path for f in RAW_FILES]
    assert len(paths) == len(set(paths))


def test_pickled_arrays_are_registered_but_never_used() -> None:
    # Loading a pickle executes whatever it encodes; the text matrices carry the same values.
    pickles = [f for f in RAW_FILES if f.filename == "Y"]
    assert len(pickles) == 2
    assert all(not f.used for f in pickles)


def test_files_for_filters_by_dataset_and_rejects_unknown() -> None:
    assert {f.dataset for f in files_for("davis")} == {"davis"}
    assert len(files_for("kiba")) == 5
    with pytest.raises(ValueError, match="unknown dataset"):
        files_for("pdbbind")
