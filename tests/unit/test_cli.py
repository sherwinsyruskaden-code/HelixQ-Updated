import json
from pathlib import Path

import pytest

from affinitylens import __version__
from affinitylens.cli import main
from affinitylens.config import config_hash, load_config


def test_version_command(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["version"]) == 0
    assert capsys.readouterr().out.strip() == __version__


def test_config_hash_command_matches_library(
    capsys: pytest.CaptureFixture[str], default_config_path: Path
) -> None:
    assert main(["config", "hash", str(default_config_path)]) == 0
    assert capsys.readouterr().out.strip() == config_hash(load_config(default_config_path))


def test_config_hash_command_honours_overrides(
    capsys: pytest.CaptureFixture[str], default_config_path: Path
) -> None:
    main(["config", "hash", str(default_config_path)])
    base = capsys.readouterr().out.strip()
    main(["config", "hash", str(default_config_path), "-o", "project.seed=5"])
    assert capsys.readouterr().out.strip() != base


def test_config_show_prints_resolved_yaml(
    capsys: pytest.CaptureFixture[str], default_config_path: Path
) -> None:
    assert main(["config", "show", str(default_config_path), "-o", "project.seed=4"]) == 0
    out = capsys.readouterr().out
    assert "seed: 4" in out
    assert "tracking_uri: sqlite:///runs/mlflow.db" in out


def test_invalid_config_returns_exit_code_2(
    capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    bad = tmp_path / "bad.yaml"
    bad.write_text("project:\n  name: t\n", encoding="utf-8")
    assert main(["config", "show", str(bad)]) == 2
    assert "seed" in capsys.readouterr().err


def test_env_report_json_is_parseable(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["env-report", "--json"]) == 0
    report = json.loads(capsys.readouterr().out)
    assert {"python", "platform", "packages", "tools", "cuda", "git"} <= report.keys()


def test_env_report_text_mentions_python(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["env-report"]) == 0
    assert capsys.readouterr().out.startswith("python")


def test_unknown_command_exits_nonzero() -> None:
    with pytest.raises(SystemExit) as excinfo:
        main(["definitely-not-a-command"])
    assert excinfo.value.code != 0
