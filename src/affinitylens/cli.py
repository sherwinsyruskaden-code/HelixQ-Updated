"""Command-line entry point: ``affinitylens``.

Phase 0 commands only: ``version``, ``config show``, ``config hash`` and ``env-report``.
Data, training and evaluation commands are added by the phases that implement them.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Sequence

import yaml

from affinitylens import __version__
from affinitylens.config import ConfigError, config_hash, load_config
from affinitylens.envinfo import collect_environment


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="affinitylens", description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("version", help="print the package version")

    env = sub.add_parser("env-report", help="print interpreter, package and CUDA information")
    env.add_argument("--json", action="store_true", help="machine-readable output")

    cfg = sub.add_parser("config", help="inspect a configuration file")
    cfg_sub = cfg.add_subparsers(dest="config_command", required=True)
    for name, helptext in (
        ("show", "print the fully resolved configuration as YAML"),
        ("hash", "print the SHA-256 of the canonical configuration"),
    ):
        p = cfg_sub.add_parser(name, help=helptext)
        p.add_argument("path", help="path to a YAML configuration file")
        p.add_argument(
            "-o", "--override", action="append", default=[], metavar="KEY=VALUE",
            help="override a value, e.g. project.seed=3 (repeatable)",
        )  # fmt: skip
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)

    if args.command == "version":
        print(__version__)
        return 0

    if args.command == "env-report":
        report = collect_environment()
        print(json.dumps(report, indent=2, sort_keys=True) if args.json else _format_env(report))
        return 0

    try:
        config = load_config(args.path, args.override)
    except ConfigError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.config_command == "hash":
        print(config_hash(config))
    else:
        print(yaml.safe_dump(config.model_dump(mode="json"), sort_keys=True).rstrip())
    return 0


def _format_env(report: dict) -> str:
    lines = [
        f"python    {report['python']['version']} ({report['python']['implementation']})",
        f"platform  {report['platform']['system']} {report['platform']['release']}"
        f" {report['platform']['machine']}",
    ]
    lines += [f"{name:<22}{ver or '-'}" for name, ver in report["packages"].items()]
    mmseqs = report["tools"]["mmseqs"]
    lines.append(f"{'mmseqs':<22}{mmseqs['version'] or '-'}")
    cuda = report["cuda"]
    if cuda["torch_installed"]:
        lines.append(f"cuda      available={cuda['cuda_available']} runtime={cuda['cuda_runtime']}")
    git = report["git"]
    lines.append(f"git       {git['sha'] or '-'} dirty={git['dirty']}")
    return "\n".join(lines)


if __name__ == "__main__":
    raise SystemExit(main())
