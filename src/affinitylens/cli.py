"""Command-line entry point: ``affinitylens``.

Commands: ``version``, ``config show``, ``config hash``, ``env-report`` (Phase 0) and
``data verify``, ``data manifest``, ``data audit`` (Phase 1). Training and evaluation commands
are added by the phases that implement them.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Sequence
from pathlib import Path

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

    data = sub.add_parser("data", help="verify, describe and audit the raw datasets")
    data_sub = data.add_subparsers(dest="data_command", required=True)
    for name, helptext in (
        ("verify", "check every raw file against its pinned SHA-256"),
        ("manifest", "write data/MANIFEST.json from the files on disk"),
        ("audit", "print the data-quality audit as JSON"),
        ("prepare", "resolve entities, build splits, audit leakage, write data/processed"),
    ):
        p = data_sub.add_parser(name, help=helptext)
        p.add_argument(
            "--raw-dir", default="data/raw", help="raw data directory (default: data/raw)"
        )
    data_sub.choices["manifest"].add_argument(
        "--out", default="data/MANIFEST.json", help="manifest destination"
    )
    prep = data_sub.choices["prepare"]
    prep.add_argument("--config", default="configs/default.yaml", help="configuration file")
    prep.add_argument("--out", default="data/processed", help="output directory")
    prep.add_argument("--seed", type=int, default=None, help="override project.seed")
    prep.add_argument(
        "--dataset", choices=("davis", "kiba"), action="append", default=None,
        help="restrict to one dataset (repeatable; default: both)",
    )  # fmt: skip
    data_sub.choices["audit"].add_argument(
        "--dataset", choices=("davis", "kiba"), action="append", default=None,
        help="restrict the audit to one dataset (repeatable; default: both)",
    )  # fmt: skip
    train = sub.add_parser("train", help="run model rows (validation only; test is sealed)")
    train.add_argument("kind", choices=("baselines", "report", "evaluate"))
    train.add_argument("--dataset", choices=("davis", "kiba"), required=True)
    train.add_argument("--config", default="configs/classical.yaml")
    train.add_argument("--row", action="append", default=None, help="restrict to rows")
    train.add_argument("--split", action="append", default=None, help="restrict to designs")
    train.add_argument("--fold", type=int, action="append", default=None)
    train.add_argument("--data-dir", default="data")
    train.add_argument("--runs-dir", default="runs")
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

    if args.command == "data":
        return _run_data_command(args)

    if args.command == "train":
        return _run_train(args)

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


#: Label column each dataset's audit summarises, with its measurement scale.
_LABEL_COLUMNS = {"davis": "pkd", "kiba": "kiba_score"}


def _run_data_command(args: argparse.Namespace) -> int:
    from affinitylens.data.audit import audit_dataset
    from affinitylens.data.loaders import load
    from affinitylens.data.manifest import DataIntegrityError, verify, write_manifest

    raw_dir = Path(args.raw_dir)

    if args.data_command == "verify":
        try:
            checks = verify(raw_dir)
        except DataIntegrityError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        for check in checks:
            print(check.describe())
        print(f"{len(checks)} files verified against the pinned registry")
        return 0

    if args.data_command == "manifest":
        destination = Path(args.out)
        manifest = write_manifest(raw_dir, destination)
        unmatched = [f for f in manifest["files"] if not f["matches_pinned_registry"]]
        print(f"wrote {destination} ({len(manifest['files'])} files)")
        if unmatched:
            names = ", ".join(f"{f['dataset']}/{f['filename']}" for f in unmatched)
            print(f"error: not matching the pinned registry: {names}", file=sys.stderr)
            return 2
        return 0

    if args.data_command == "prepare":
        return _prepare(args, raw_dir)

    datasets = args.dataset or ["davis", "kiba"]
    try:
        verify(raw_dir)
    except DataIntegrityError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    reports = [audit_dataset(load(name, raw_dir), _LABEL_COLUMNS[name]) for name in datasets]
    print(json.dumps(reports, indent=2, sort_keys=True))
    return 0


def _run_train(args: argparse.Namespace) -> int:
    import logging

    from affinitylens.train.experiment import load_experiment
    from affinitylens.train.runner import SPLIT_DESIGNS, run_baselines

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    runs = Path(args.runs_dir)
    if args.kind == "evaluate":
        return _run_evaluate(args, runs)
    if args.kind == "report":
        from affinitylens.train.summary import collect, summarise, to_markdown

        frame = collect(runs, args.dataset)
        print(to_markdown(summarise(frame, args.dataset)))
        return 0
    runs.mkdir(parents=True, exist_ok=True)
    paths = run_baselines(
        args.dataset,
        load_experiment(Path(args.config)),
        data_dir=Path(args.data_dir),
        runs_dir=runs,
        rows=args.row,
        splits=args.split or SPLIT_DESIGNS,
        folds=args.fold,
        tracking_uri=f"sqlite:///{(runs / 'mlflow.db').resolve()}",
    )
    print(f"{len(paths)} result files under {runs / 'results' / args.dataset}")
    return 0


def _run_evaluate(args: argparse.Namespace, runs: Path) -> int:
    from affinitylens.train.evaluate import PRESPECIFIED_ROWS, open_lock, predict_all
    from affinitylens.train.final_report import evaluate_dataset, write_report

    open_lock(runs, PRESPECIFIED_ROWS)
    data_dir = Path(args.data_dir)
    rows = PRESPECIFIED_ROWS[args.dataset]
    predict_all(args.dataset, data_dir=data_dir, runs_dir=runs, rows=rows)
    result = evaluate_dataset(args.dataset, rows, data_dir=data_dir, runs_dir=runs)
    print(write_report(result, Path("reports/final")))
    return 0


def _prepare(args: argparse.Namespace, raw_dir: Path) -> int:
    from affinitylens.data.leakage import InvariantViolationError
    from affinitylens.data.manifest import DataIntegrityError
    from affinitylens.data.prepare import prepare_dataset

    try:
        config = load_config(args.config, [])
    except ConfigError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    seed = config.project.seed if args.seed is None else args.seed
    splits = config.splits
    for name in args.dataset or ["davis", "kiba"]:
        try:
            result = prepare_dataset(
                name,
                raw_dir=raw_dir,
                output_dir=Path(args.out),
                seed=seed,
                n_folds=splits.n_folds,
                val_fraction=splits.val_fraction,
                min_seq_id=splits.min_seq_id,
                coverage=splits.coverage,
                mmseqs_threads=splits.mmseqs_threads,
            )
        except (DataIntegrityError, InvariantViolationError) as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        rows = result.manifest["rows"]
        print(f"{name}: prepared {rows} -> {result.output_dir}")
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
