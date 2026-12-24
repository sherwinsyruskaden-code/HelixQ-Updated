"""Dataset acquisition, integrity verification, loading and auditing.

Status: IMPLEMENTED (Phase 1) for Davis and KIBA acquisition, provenance and curation audit.
Split construction is Phase 2 and lives outside this package.

Raw files are immutable and are not in version control; ``data/MANIFEST.json`` records their
provenance and digests. Acquire them with ``scripts/fetch_raw_data.sh``.
"""

from affinitylens.data.loaders import Dataset, load, load_davis, load_kiba
from affinitylens.data.manifest import DataIntegrityError, build_manifest, verify, write_manifest

__all__ = [
    "DataIntegrityError",
    "Dataset",
    "build_manifest",
    "load",
    "load_davis",
    "load_kiba",
    "verify",
    "write_manifest",
]
