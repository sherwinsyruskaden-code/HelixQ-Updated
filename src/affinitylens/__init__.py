"""AffinityLens: leakage-aware benchmarking of drug-target binding-affinity prediction.

Status: Phase 0 (project foundation). Only configuration loading, an environment report
and a small CLI are implemented. See STATUS.md for the authoritative feature status.
"""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("affinitylens")
except PackageNotFoundError:  # running from a source tree that was never installed
    __version__ = "0.0.0+unknown"

__all__ = ["__version__"]
