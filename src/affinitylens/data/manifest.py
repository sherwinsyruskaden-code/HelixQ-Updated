"""Integrity verification and provenance manifest for the raw data directory.

The raw files are not in version control (see ``data/README.md``), so the manifest is the record
that ties a checkout to the exact bytes an analysis ran on. ``verify`` is the gate every loader
goes through: a file whose digest does not match the pinned registry is a hard error, never a
warning, because a silently different input invalidates every number computed from it.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from affinitylens.data.sources import (
    RAW_FILES,
    RETRIEVED_AT,
    UPSTREAM_COMMIT,
    UPSTREAM_REPO,
    RawFile,
)

MANIFEST_VERSION = 1
_CHUNK = 1 << 20


class DataIntegrityError(RuntimeError):
    """A raw file is missing, truncated, or does not match its pinned digest."""


def sha256_of(path: Path) -> str:
    """Streaming SHA-256 of a file, so a multi-megabyte matrix is not read into memory."""
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(_CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


@dataclass(frozen=True, slots=True)
class FileCheck:
    """Outcome of checking one registry entry against the filesystem."""

    entry: RawFile
    present: bool
    actual_sha256: str | None
    actual_size: int | None

    @property
    def ok(self) -> bool:
        return (
            self.present
            and self.actual_sha256 == self.entry.sha256
            and self.actual_size == self.entry.size_bytes
        )

    def describe(self) -> str:
        if not self.present:
            return f"{self.entry.relative_path}: MISSING"
        if self.actual_size != self.entry.size_bytes:
            return (
                f"{self.entry.relative_path}: size {self.actual_size} "
                f"!= expected {self.entry.size_bytes}"
            )
        if self.actual_sha256 != self.entry.sha256:
            return (
                f"{self.entry.relative_path}: sha256 {self.actual_sha256} "
                f"!= expected {self.entry.sha256}"
            )
        return f"{self.entry.relative_path}: ok"


def check_files(raw_dir: Path, entries: Iterable[RawFile] | None = None) -> list[FileCheck]:
    """Hash every registry entry found under ``raw_dir``. Never raises on a mismatch.

    ``entries`` defaults to the pinned registry, resolved at call time rather than bound as a
    default argument, so callers and tests can substitute a different set.
    """
    checks: list[FileCheck] = []
    for entry in RAW_FILES if entries is None else entries:
        path = raw_dir / entry.relative_path
        if not path.is_file():
            checks.append(FileCheck(entry, False, None, None))
            continue
        checks.append(FileCheck(entry, True, sha256_of(path), path.stat().st_size))
    return checks


def verify(raw_dir: Path, entries: Iterable[RawFile] | None = None) -> list[FileCheck]:
    """Verify raw files, raising :class:`DataIntegrityError` on the first problem found."""
    checks = check_files(raw_dir, entries)
    problems = [c.describe() for c in checks if not c.ok]
    if problems:
        raise DataIntegrityError(
            "raw data does not match the pinned registry:\n  " + "\n  ".join(problems)
        )
    return checks


def build_manifest(raw_dir: Path) -> dict[str, object]:
    """Build the provenance manifest from what is actually on disk."""
    checks = check_files(raw_dir)
    return {
        "manifest_version": MANIFEST_VERSION,
        "upstream_repo": UPSTREAM_REPO,
        "upstream_commit": UPSTREAM_COMMIT,
        "retrieved_at": RETRIEVED_AT,
        "files": [
            {
                "dataset": c.entry.dataset,
                "filename": c.entry.filename,
                "url": c.entry.url,
                "sha256": c.actual_sha256,
                "size_bytes": c.actual_size,
                "git_blob_sha": c.entry.git_blob_sha,
                "role": c.entry.role,
                "used_by_this_project": c.entry.used,
                "matches_pinned_registry": c.ok,
            }
            for c in checks
        ],
    }


def write_manifest(raw_dir: Path, destination: Path) -> dict[str, object]:
    """Write the manifest as sorted, newline-terminated JSON."""
    manifest = build_manifest(raw_dir)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return manifest
