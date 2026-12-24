import hashlib
from pathlib import Path

import pytest

from affinitylens.config import (
    AffinityLensConfig,
    ConfigError,
    apply_overrides,
    config_hash,
    deep_merge,
    load_config,
)


def write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


MINIMAL = "project:\n  name: t\n  seed: 1\n"


def test_default_config_loads_and_validates(default_config_path: Path) -> None:
    cfg = load_config(default_config_path)
    assert isinstance(cfg, AffinityLensConfig)
    assert cfg.project.seed == 0
    assert cfg.config_version == 1


def test_defaults_fill_optional_sections(tmp_path: Path) -> None:
    cfg = load_config(write(tmp_path / "c.yaml", MINIMAL))
    assert cfg.paths.data_dir == "data"
    assert cfg.tracking.experiment_name == "affinitylens"


def test_config_is_immutable(default_config_path: Path) -> None:
    cfg = load_config(default_config_path)
    with pytest.raises(
        ValueError, match="frozen"
    ):  # pydantic ValidationError subclasses ValueError
        cfg.project.seed = 5  # type: ignore[misc]


@pytest.mark.parametrize(
    ("text", "fragment"),
    [
        ("project:\n  name: t\n", "seed"),  # missing required field
        ("project:\n  name: t\n  seed: -1\n", "seed"),  # negative seed
        ("project:\n  name: t\n  seed: 1\n  sead: 2\n", "sead"),  # typo'd key
        ("project:\n  name: ''\n  seed: 1\n", "name"),  # empty name
        ("project:\n  name: t\n  seed: 1\nextra_section: {}\n", "extra_section"),
        ("config_version: 2\nproject:\n  name: t\n  seed: 1\n", "config_version"),
        ("paths:\n  data_dir: ' '\nproject:\n  name: t\n  seed: 1\n", "data_dir"),
    ],
)
def test_invalid_configs_are_rejected_with_a_useful_message(
    tmp_path: Path, text: str, fragment: str
) -> None:
    with pytest.raises(ConfigError, match=fragment):
        load_config(write(tmp_path / "c.yaml", text))


def test_non_mapping_and_malformed_yaml_are_rejected(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="mapping"):
        load_config(write(tmp_path / "list.yaml", "- a\n- b\n"))
    with pytest.raises(ConfigError, match="invalid YAML"):
        load_config(write(tmp_path / "bad.yaml", "project: [unclosed\n"))
    with pytest.raises(ConfigError, match="cannot read"):
        load_config(tmp_path / "missing.yaml")


def test_hash_is_stable_and_sensitive_to_content(tmp_path: Path) -> None:
    a = load_config(write(tmp_path / "a.yaml", MINIMAL))
    b = load_config(write(tmp_path / "b.yaml", MINIMAL))
    c = load_config(write(tmp_path / "c.yaml", MINIMAL.replace("seed: 1", "seed: 2")))
    assert config_hash(a) == config_hash(b)
    assert config_hash(a) != config_hash(c)
    assert len(config_hash(a)) == 64


def test_hash_ignores_key_order_and_formatting(tmp_path: Path) -> None:
    ordered = load_config(write(tmp_path / "a.yaml", "project:\n  name: t\n  seed: 1\n"))
    shuffled = load_config(write(tmp_path / "b.yaml", "project: {seed: 1, name: t}\n"))
    assert config_hash(ordered) == config_hash(shuffled)


def test_hash_matches_an_independent_computation(default_config_path: Path) -> None:
    # Independent oracle: the canonical JSON is written out by hand, so this also guards
    # against accidental, silent changes to the schema or its defaults.
    canonical = (
        '{"config_version":1,'
        '"paths":{"data_dir":"data","reports_dir":"reports","runs_dir":"runs"},'
        '"project":{"name":"affinitylens","seed":0},'
        '"splits":{"coverage":0.8,"min_seq_id":0.4,"mmseqs_threads":1,'
        '"n_folds":5,"val_fraction":0.2},'
        '"tracking":{"experiment_name":"affinitylens","tracking_uri":"sqlite:///runs/mlflow.db"}}'
    )
    expected = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    assert config_hash(load_config(default_config_path)) == expected


def test_overrides_apply_and_are_validated(default_config_path: Path) -> None:
    cfg = load_config(default_config_path, ["project.seed=7", "paths.data_dir=/abs/data"])
    assert cfg.project.seed == 7
    assert cfg.paths.data_dir == "/abs/data"
    with pytest.raises(ConfigError, match="seed"):
        load_config(default_config_path, ["project.seed=-3"])
    with pytest.raises(ConfigError, match="bogus"):
        load_config(default_config_path, ["project.bogus=1"])
    with pytest.raises(ConfigError, match=r"section\.key=value"):
        load_config(default_config_path, ["not-an-override"])


def test_override_cannot_descend_into_a_scalar() -> None:
    with pytest.raises(ConfigError, match="not a section"):
        apply_overrides({"project": {"seed": 1}}, ["project.seed.deeper=2"])


def test_extends_merges_recursively_and_child_wins(tmp_path: Path) -> None:
    base_paths = "paths:\n  data_dir: base_data\n  runs_dir: base_runs\n"
    write(tmp_path / "base.yaml", MINIMAL + base_paths)
    child = write(
        tmp_path / "child.yaml",
        "extends: base.yaml\nproject:\n  seed: 9\npaths:\n  runs_dir: child_runs\n",
    )
    cfg = load_config(child)
    assert cfg.project.name == "t"  # inherited
    assert cfg.project.seed == 9  # overridden
    assert cfg.paths.data_dir == "base_data"  # inherited from nested mapping
    assert cfg.paths.runs_dir == "child_runs"  # overridden in nested mapping


def test_extends_supports_chains_and_detects_cycles(tmp_path: Path) -> None:
    write(tmp_path / "a.yaml", MINIMAL)
    write(tmp_path / "b.yaml", "extends: a.yaml\nproject:\n  seed: 2\n")
    write(tmp_path / "c.yaml", "extends: b.yaml\nproject:\n  seed: 3\n")
    assert load_config(tmp_path / "c.yaml").project.seed == 3

    write(tmp_path / "x.yaml", "extends: y.yaml\n")
    write(tmp_path / "y.yaml", "extends: x.yaml\n")
    with pytest.raises(ConfigError, match="circular"):
        load_config(tmp_path / "x.yaml")


def test_extends_must_be_a_string(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="extends"):
        load_config(write(tmp_path / "c.yaml", MINIMAL + "extends: [a, b]\n"))


def test_deep_merge_does_not_mutate_inputs() -> None:
    base = {"a": {"x": 1}, "b": 2}
    override = {"a": {"y": 3}}
    merged = deep_merge(base, override)
    assert merged == {"a": {"x": 1, "y": 3}, "b": 2}
    assert base == {"a": {"x": 1}, "b": 2}
    assert override == {"a": {"y": 3}}


def test_resolved_path_uses_explicit_root_not_cwd(
    default_config_path: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cfg = load_config(default_config_path)
    monkeypatch.chdir(tmp_path)
    root = tmp_path / "project_root"
    assert cfg.resolved_path("data_dir", root) == (root / "data").resolve()
    absolute = load_config(default_config_path, [f"paths.data_dir={tmp_path.as_posix()}"])
    assert absolute.resolved_path("data_dir", root) == tmp_path
