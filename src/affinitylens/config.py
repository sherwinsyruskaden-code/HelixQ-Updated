"""Typed, validated, hashable experiment configuration.

Design goals (see docs/decisions/0005-config-system.md):

* Strict schema: unknown keys are errors, so a typo can never silently change an experiment.
* Layering: a config may ``extends`` another YAML file; mappings are merged recursively,
  everything else is replaced.
* Command-line style overrides (``project.seed=3``) applied after layering.
* A canonical SHA-256 ``config_hash`` so every run can be traced to the exact settings used.

Only project-wide settings exist in Phase 0. Dataset, split, feature and model sections are
added by the phase that implements them, each with its own strict sub-model.
"""

from __future__ import annotations

import copy
import hashlib
import json
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, ValidationError, field_validator

CONFIG_SCHEMA_VERSION = 1
_EXTENDS_KEY = "extends"


class ConfigError(ValueError):
    """Raised for any problem loading, layering, overriding or validating a configuration."""


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class ProjectSection(_Strict):
    name: str = Field(min_length=1)
    seed: int = Field(ge=0, description="Master seed for this experiment.")


class PathsSection(_Strict):
    """Directories, relative to the project root unless absolute."""

    data_dir: str = "data"
    runs_dir: str = "runs"
    reports_dir: str = "reports"

    @field_validator("data_dir", "runs_dir", "reports_dir")
    @classmethod
    def _non_empty(cls, value: str) -> str:
        if not value.strip():
            raise ValueError("path must not be empty")
        return value


class TrackingSection(_Strict):
    """Local MLflow tracking store (no server, no cloud)."""

    tracking_uri: str = "sqlite:///runs/mlflow.db"
    experiment_name: str = Field(default="affinitylens", min_length=1)


class SplitsSection(_Strict):
    """Entity resolution and split construction (Phase 2).

    ``min_seq_id`` and ``coverage`` are MMseqs2 clustering parameters. 0.4 identity over 0.8
    coverage groups close homologues, so a cold-protein fold measures generalisation to an unseen
    kinase family rather than to a near-duplicate of a training target.
    """

    n_folds: int = Field(default=5, ge=2, le=20)
    val_fraction: float = Field(default=0.2, gt=0.0, lt=1.0)
    min_seq_id: float = Field(default=0.4, gt=0.0, le=1.0)
    coverage: float = Field(default=0.8, gt=0.0, le=1.0)
    mmseqs_threads: int = Field(default=1, ge=1, le=64)


class AffinityLensConfig(_Strict):
    config_version: Literal[1] = CONFIG_SCHEMA_VERSION
    project: ProjectSection
    paths: PathsSection = PathsSection()
    tracking: TrackingSection = TrackingSection()
    splits: SplitsSection = SplitsSection()

    def resolved_path(
        self, key: Literal["data_dir", "runs_dir", "reports_dir"], root: Path
    ) -> Path:
        """Resolve a configured directory against an explicit project root (never the CWD)."""
        raw = Path(getattr(self.paths, key))
        return raw if raw.is_absolute() else (Path(root) / raw).resolve()


# --------------------------------------------------------------------------- loading


def _read_yaml_mapping(path: Path) -> dict[str, Any]:
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise ConfigError(f"cannot read config file {path}: {exc}") from exc
    try:
        data = yaml.safe_load(text)
    except yaml.YAMLError as exc:
        raise ConfigError(f"invalid YAML in {path}: {exc}") from exc
    if not isinstance(data, dict):
        raise ConfigError(f"{path}: top level must be a mapping, got {type(data).__name__}")
    return data


def deep_merge(base: Mapping[str, Any], override: Mapping[str, Any]) -> dict[str, Any]:
    """Recursively merge ``override`` into ``base``; non-mapping values are replaced."""
    merged: dict[str, Any] = copy.deepcopy(dict(base))
    for key, value in override.items():
        if isinstance(value, Mapping) and isinstance(merged.get(key), Mapping):
            merged[key] = deep_merge(merged[key], value)
        else:
            merged[key] = copy.deepcopy(value)
    return merged


def _load_layered(path: Path, _stack: tuple[Path, ...] = ()) -> dict[str, Any]:
    path = path.resolve()
    if path in _stack:
        chain = " -> ".join(p.name for p in (*_stack, path))
        raise ConfigError(f"circular 'extends' chain: {chain}")
    data = _read_yaml_mapping(path)
    parent = data.pop(_EXTENDS_KEY, None)
    if parent is None:
        return data
    if not isinstance(parent, str):
        raise ConfigError(f"{path}: '{_EXTENDS_KEY}' must be a relative file path string")
    base = _load_layered((path.parent / parent), (*_stack, path))
    return deep_merge(base, data)


def apply_overrides(data: Mapping[str, Any], overrides: Iterable[str]) -> dict[str, Any]:
    """Apply ``dotted.key=value`` overrides; values are parsed as YAML scalars/collections."""
    result = copy.deepcopy(dict(data))
    for item in overrides:
        key, sep, raw_value = item.partition("=")
        if not sep or not key.strip():
            raise ConfigError(f"override must look like 'section.key=value', got {item!r}")
        try:
            value = yaml.safe_load(raw_value)
        except yaml.YAMLError as exc:
            raise ConfigError(f"override {item!r}: cannot parse value: {exc}") from exc
        node = result
        *parents, leaf = key.strip().split(".")
        for part in parents:
            child = node.get(part)
            if child is None:
                child = node[part] = {}
            if not isinstance(child, dict):
                raise ConfigError(f"override {item!r}: '{part}' is not a section")
            node = child
        node[leaf] = value
    return result


def validate_config(data: Mapping[str, Any]) -> AffinityLensConfig:
    try:
        return AffinityLensConfig.model_validate(dict(data))
    except ValidationError as exc:
        lines = [f"  {'.'.join(str(p) for p in e['loc'])}: {e['msg']}" for e in exc.errors()]
        raise ConfigError("invalid configuration:\n" + "\n".join(lines)) from exc


def load_config(path: str | Path, overrides: Iterable[str] = ()) -> AffinityLensConfig:
    """Load, layer (``extends``), override and validate a configuration file."""
    return validate_config(apply_overrides(_load_layered(Path(path)), overrides))


def config_hash(config: AffinityLensConfig) -> str:
    """SHA-256 of the canonical JSON form; independent of YAML key order and formatting."""
    canonical = json.dumps(
        config.model_dump(mode="json"), sort_keys=True, separators=(",", ":"), ensure_ascii=True
    )
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()
