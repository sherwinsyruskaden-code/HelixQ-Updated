"""Download and curate ChEMBL activity data for the demonstration targets (or one UniProt id).

Writes data/processed/targets/<key>.parquet (one row per compound) and <key>.report.json with
every exclusion counted. Slow on first run (the ChEMBL API takes seconds per page); cached after.
Usage: python scripts/build_target_data.py [target_key ...]
"""

from __future__ import annotations

import logging
import sys

from affinitylens.discovery import evidence, targets

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")


def build(t: targets.Target) -> None:
    _, report = evidence.build(t, print, refresh=True)
    print(t.key, report)


if __name__ == "__main__":
    wanted = set(sys.argv[1:])
    for tgt in targets.load_demos():
        if not wanted or tgt.key in wanted:
            build(tgt)
