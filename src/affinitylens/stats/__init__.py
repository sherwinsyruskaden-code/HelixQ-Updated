"""Entity-level (crossed) bootstrap for pooled test predictions.

Status: IMPLEMENTED (Phase 8).
"""

from affinitylens.stats.bootstrap import (
    BootstrapResult,
    crossed_bootstrap,
    pair_losses,
    paired_difference,
)

__all__ = ["BootstrapResult", "crossed_bootstrap", "pair_losses", "paired_difference"]
