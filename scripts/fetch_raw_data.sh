#!/usr/bin/env bash
# Acquire the raw Davis and KIBA benchmark files into data/raw/.
#
# The files come from a pinned commit of the DeepDTA repository (never a branch), so the bytes are
# reproducible. After downloading, every file is verified against the SHA-256 digests pinned in
# src/affinitylens/data/sources.py; the script fails if any digest differs.
#
# The raw tree is made read-only on success. Re-running is safe: existing files are left alone and
# re-verified rather than re-downloaded.
#
# Licensing: the upstream repository publishes no licence file, so these bytes are NOT
# redistributed by this project and are git-ignored. See data/DATA_CARD.md.
#
#   usage: bash scripts/fetch_raw_data.sh [--force]
set -euo pipefail

COMMIT="a546a8433a6822e958f36171c4356ad6f414d623"
BASE="https://raw.githubusercontent.com/hkmztrk/DeepDTA/${COMMIT}/data"

cd "$(dirname "$0")/.."
RAW="data/raw"
ENV_NAME="${ENV:-affinitylens}"
FORCE="${1:-}"

DAVIS_FILES=(
  "drug-target_interaction_affinities_Kd__Davis_et_al.2011v1.txt"
  "ligands_can.txt"
  "ligands_iso.txt"
  "proteins.txt"
  "Y"
)
KIBA_FILES=(
  "kiba_binding_affinity_v2.txt"
  "ligands_can.txt"
  "ligands_iso.txt"
  "proteins.txt"
  "Y"
)

fetch_one() {
  local dataset="$1" filename="$2" out="$RAW/$1/$2"
  if [ -f "$out" ] && [ "$FORCE" != "--force" ]; then
    echo "  have    $dataset/$filename"
    return
  fi
  # Writable while we replace it; the whole tree is re-locked at the end.
  [ -f "$out" ] && chmod u+w "$out"
  echo "  fetch   $dataset/$filename"
  curl -fsSL --proto '=https' --tlsv1.2 "$BASE/$dataset/$filename" -o "$out"
}

mkdir -p "$RAW/davis" "$RAW/kiba"
echo "Downloading from ${BASE}"
for f in "${DAVIS_FILES[@]}"; do fetch_one davis "$f"; done
for f in "${KIBA_FILES[@]}"; do fetch_one kiba "$f"; done

echo "Verifying digests against the pinned registry"
micromamba run -n "$ENV_NAME" affinitylens data verify

echo "Writing data/MANIFEST.json"
micromamba run -n "$ENV_NAME" affinitylens data manifest

# Immutable raw: read-only files, so an accidental write fails instead of corrupting provenance.
find "$RAW" -type f -exec chmod a-w {} +
echo "Done. data/raw is read-only; re-run with --force to replace a file."
