"""Deployment registry: which trained row the app uses for each generalisation regime.

Status: IMPLEMENTED (Phase 9).
"""

from affinitylens.registry.build import ALLOWED_ROWS, build_registry, load_registry

__all__ = ["ALLOWED_ROWS", "build_registry", "load_registry"]
