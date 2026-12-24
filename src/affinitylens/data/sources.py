"""Pinned registry of the raw benchmark files, with provenance and integrity digests.

Every entry names an immutable URL (a GitHub *commit* pin, never a branch) and the SHA-256 of
the bytes that were actually retrieved on the recorded date. ``git_blob_sha`` is GitHub's own
sha1 for the blob, taken from its contents API at the same commit; it is an *independent*
integrity witness, because it was obtained from a different endpoint than the file bytes.

Nothing here is downloaded automatically at import time. Acquisition is explicit:
``scripts/fetch_raw_data.sh``.
"""

from __future__ import annotations

from dataclasses import dataclass

#: Upstream repository supplying the benchmark variant of both datasets.
UPSTREAM_REPO = "https://github.com/hkmztrk/DeepDTA"

#: Commit the files are pinned to (a branch name would not be reproducible).
UPSTREAM_COMMIT = "a546a8433a6822e958f36171c4356ad6f414d623"

#: Date the files in this registry were retrieved and hashed (UTC).
RETRIEVED_AT = "2026-12-24"

_RAW_BASE = f"https://raw.githubusercontent.com/hkmztrk/DeepDTA/{UPSTREAM_COMMIT}/data"


@dataclass(frozen=True, slots=True)
class RawFile:
    """One immutable raw input file."""

    dataset: str
    filename: str
    sha256: str
    size_bytes: int
    git_blob_sha: str
    role: str
    used: bool
    """Whether this project reads the file. Unused files are kept for provenance only."""

    @property
    def url(self) -> str:
        return f"{_RAW_BASE}/{self.dataset}/{self.filename}"

    @property
    def relative_path(self) -> str:
        return f"{self.dataset}/{self.filename}"


DAVIS_AFFINITY = "drug-target_interaction_affinities_Kd__Davis_et_al.2011v1.txt"
KIBA_AFFINITY = "kiba_binding_affinity_v2.txt"

RAW_FILES: tuple[RawFile, ...] = (
    RawFile(
        dataset="davis",
        filename=DAVIS_AFFINITY,
        sha256="e2c3d003d49aff61f70be24feafd8d084b0df9404d919338088855828e252d88",
        size_bytes=164306,
        git_blob_sha="3c28d096a9e8b57402d91759558cacb236f38dc4",
        role="affinity matrix, Kd in nM, whitespace separated, drugs x proteins",
        used=True,
    ),
    RawFile(
        dataset="davis",
        filename="ligands_can.txt",
        sha256="141094d99510a52091d2ea1b05be7c1f66b2c5fcaeeeb261eaf4cbf2128bde6d",
        size_bytes=5306,
        git_blob_sha="5d252572cc00a6d249edbe5f5175605adc5c6fed",
        role="JSON mapping PubChem CID -> canonical SMILES; key order gives the matrix row order",
        used=True,
    ),
    RawFile(
        dataset="davis",
        filename="ligands_iso.txt",
        sha256="58b3cd168ed12962eb856e4e4e5dab1abbd42d6c0912eed2b9987bf578c7fafd",
        size_bytes=5452,
        git_blob_sha="07c406fc7f7b625a347365755aad3a27c50928e7",
        role="JSON mapping PubChem CID -> isomeric SMILES",
        used=True,
    ),
    RawFile(
        dataset="davis",
        filename="proteins.txt",
        sha256="187cedeee10cd3b58af915a2861a5ed0c4ff42a2d728f4dea5e0b47e3d75b291",
        size_bytes=355211,
        git_blob_sha="89dea0221c693005aba2f01d18e530542f2a96c7",
        role="JSON mapping kinase assay name -> sequence; key order gives the matrix column order",
        used=True,
    ),
    RawFile(
        dataset="davis",
        filename="Y",
        sha256="9855c4f234ec6dd18295b0e0cd6ee54214cafa908c6eb1d447b47d454fc0294a",
        size_bytes=240605,
        git_blob_sha="54c51994801a96c9e808bd897cd93849e6876de0",
        role="pickled numpy array of the same matrix; retained for provenance, never loaded",
        used=False,
    ),
    RawFile(
        dataset="kiba",
        filename=KIBA_AFFINITY,
        sha256="0b062d3f51e80b63acda95bcc6364cacafa744d1dcd2d97293ccc878540b5732",
        size_bytes=2864308,
        git_blob_sha="8215cca856a88d652179b1ac408ea6637636102e",
        role="affinity matrix, KIBA score, tab separated with CRLF, 'nan' for unmeasured pairs",
        used=True,
    ),
    RawFile(
        dataset="kiba",
        filename="ligands_can.txt",
        sha256="a95797abaf31b17bd2471dbf3e3476f588d5a79797903cc156528f66e55c963b",
        size_bytes=165908,
        git_blob_sha="9a88e2ef7f983cf1cda54d43cfc04de8135f118c",
        role="JSON mapping ChEMBL ID -> canonical SMILES; key order gives the matrix row order",
        used=True,
    ),
    RawFile(
        dataset="kiba",
        filename="ligands_iso.txt",
        sha256="b141f83ca38af4bf53c6bb70cd466e8bdf4fd175d52102ebc41f15a986df9012",
        size_bytes=169771,
        git_blob_sha="b47d0c412163df152d83a9a2e66caba6d1b61ba8",
        role="JSON mapping ChEMBL ID -> isomeric SMILES",
        used=True,
    ),
    RawFile(
        dataset="kiba",
        filename="proteins.txt",
        sha256="2ba9dbc2959d88b0740aaf28828c4c611c2dbd1c2019547eb2ec1c3daa192604",
        size_bytes=170137,
        git_blob_sha="bd19a19f106ea2c30a20dfdbe8db369c82c3d27b",
        role="JSON mapping UniProt accession -> sequence; key order gives the matrix column order",
        used=True,
    ),
    RawFile(
        dataset="kiba",
        filename="Y",
        sha256="53857b84218ba3d60293c70ab79e2abd83d615d06218c73c150f6dfb4c7134a6",
        size_bytes=3867510,
        git_blob_sha="c942af67be84496bf225c119fcc4981c1f4a6915",
        role="pickled numpy array of the same matrix; retained for provenance, never loaded",
        used=False,
    ),
)

DATASETS: tuple[str, ...] = ("davis", "kiba")


def files_for(dataset: str) -> tuple[RawFile, ...]:
    """Registry entries for one dataset, in registry order."""
    if dataset not in DATASETS:
        raise ValueError(f"unknown dataset {dataset!r}; expected one of {DATASETS}")
    return tuple(f for f in RAW_FILES if f.dataset == dataset)
