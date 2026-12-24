#!/usr/bin/env bash
# Fetch every activity ChEMBL holds for the Davis et al. (2011) paper, as immutable raw JSON pages.
#
# Why: the DeepDTA benchmark file stores non-binders as Kd = 10000 nM and cannot distinguish an
# imputed blank from a genuine measurement. ChEMBL records each original value together with its
# relation ('=' or '>'), which is the evidence needed to separate them (see docs/DATA_AUDIT.md).
#
# Source:  https://www.ebi.ac.uk/chembl/  (EMBL-EBI, public REST API, no credentials)
# Document: CHEMBL1908390 -- Davis MI et al., Nat Biotechnol 29(11):1046-1051 (2011)
# Licence: ChEMBL data is CC BY-SA 3.0 (attribution + share-alike). Pages are git-ignored anyway.
#
# Pages are stored byte-for-byte as served, in data/raw/chembl_davis/, then made read-only.
# Re-running skips pages already present. Digests are written to data/raw/chembl_davis/SHA256SUMS.
#
#   usage: bash scripts/fetch_chembl_davis.sh
set -euo pipefail

DOC="CHEMBL1908390"
PAGE=1000
BASE="https://www.ebi.ac.uk/chembl/api/data/activity.json"

cd "$(dirname "$0")/.."
OUT="data/raw/chembl_davis"
mkdir -p "$OUT"

offset=0
while :; do
  file="$OUT/page_$(printf '%05d' "$offset").json"
  if [ ! -f "$file" ]; then
    echo "  fetch   offset=$offset"
    curl -fsSL --proto '=https' --tlsv1.2 --retry 3 --retry-delay 5 -m 120 \
      "${BASE}?document_chembl_id=${DOC}&limit=${PAGE}&offset=${offset}" -o "$file.part"
    mv "$file.part" "$file"
    sleep 1   # be polite to a free public service
  else
    echo "  have    offset=$offset"
  fi
  # Stop when the server reports no next page.
  next="$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["page_meta"]["next"] or "")' "$file")"
  [ -z "$next" ] && break
  offset=$((offset + PAGE))
done

( cd "$OUT" && chmod u+w ./*.json 2>/dev/null || true; sha256sum page_*.json > SHA256SUMS; chmod a-w ./*.json SHA256SUMS )
echo "Done: $(ls "$OUT"/page_*.json | wc -l) pages, digests in $OUT/SHA256SUMS"
