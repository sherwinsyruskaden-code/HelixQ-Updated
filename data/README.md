# data/

**Dataset files are not in version control.** The upstream source publishes no licence, so this
project does not redistribute the bytes; see [DATA_CARD.md](DATA_CARD.md).

Tracked here: [MANIFEST.json](MANIFEST.json) (source URL, pinned commit, retrieval date, size and
SHA-256 for every file) and [DATA_CARD.md](DATA_CARD.md) (provenance, licensing, transformations,
limitations). Both are our own records and contain no dataset content.

## Getting the data

```bash
make fetch-data        # or: bash scripts/fetch_raw_data.sh
```

This downloads Davis and KIBA from a pinned commit, verifies every file against the SHA-256
digests in `src/affinitylens/data/sources.py`, rewrites `MANIFEST.json`, and makes `data/raw/`
read-only. Re-running re-verifies rather than re-downloading; `--force` replaces a file.

## Layout

```
data/
  raw/          immutable, read-only, git-ignored  <- downloaded, never written to
    davis/
    kiba/
  processed/    derived artefacts, git-ignored     <- created by later phases
  MANIFEST.json tracked
  DATA_CARD.md  tracked
```

Raw stays immutable: anything derived is written to `processed/`, so a result can always be traced
back to bytes whose digest is on record.

## Checking what you have

```bash
affinitylens data verify     # digests against the pinned registry
affinitylens data audit      # the full data-quality audit, as JSON
```

Findings from that audit, with evidence and open questions, are in
[../docs/DATA_AUDIT.md](../docs/DATA_AUDIT.md).
