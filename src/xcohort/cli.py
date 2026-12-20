"""Command-line interface for the xcohort benchmark."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from xcohort.config import load_config
from xcohort.data.fetch import fetch_raw, load_real_cohorts
from xcohort.pipeline import run_benchmark
from xcohort.report import write_report


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="xcohort",
        description="Cross-cohort leakage and generalisation benchmark for transcriptomic response models.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    demo = sub.add_parser("demo", help="Run the offline fixture benchmark.")
    demo.add_argument("--config", default=str(_repo_root() / "configs" / "demo.yaml"))
    demo.add_argument("--outdir", default=None)

    fetch = sub.add_parser("fetch", help="Download public cohort files into data/raw.")
    fetch.add_argument("--raw-dir", default="data/raw")

    bench = sub.add_parser("benchmark", help="Run a configured benchmark.")
    bench.add_argument("--config", required=True)
    bench.add_argument("--outdir", default=None)

    report = sub.add_parser("report", help="Write a markdown report from a results directory.")
    report.add_argument("--results", required=True)
    report.add_argument("--output", default="reports/generated_report.md")
    report.add_argument("--companion", action="append", default=[])

    audit = sub.add_parser("audit", help="Print the leakage audit for the fixture or a configured dataset.")
    audit.add_argument("--config", default=None, help="Optional YAML config. Defaults to the offline fixture.")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "demo":
        config = load_config(args.config)
        if args.outdir:
            config.outdir = Path(args.outdir)
        summary = run_benchmark(config)
        write_report(config.outdir, Path(config.outdir) / "technical_report.md")
        print(json.dumps({"source_kind": summary["source_kind"], "outdir": str(config.outdir)}, indent=2))
        return 0
    if args.command == "fetch":
        paths = fetch_raw(Path(args.raw_dir))
        dataset = load_real_cohorts(Path(args.raw_dir))
        print(dataset.summary_table().to_string(index=False))
        print(f"cached {len(paths)} files in {args.raw_dir}")
        return 0
    if args.command == "benchmark":
        config = load_config(args.config)
        if args.outdir:
            config.outdir = Path(args.outdir)
        summary = run_benchmark(config)
        print(json.dumps({"source_kind": summary["source_kind"], "n_samples": summary["n_samples"]}, indent=2))
        return 0
    if args.command == "report":
        path = write_report(Path(args.results), Path(args.output), [Path(p) for p in args.companion])
        print(path)
        return 0
    if args.command == "audit":
        from xcohort.pipeline import load_dataset
        from xcohort.validation.harness import leakage_audit

        if args.config:
            dataset = load_dataset(load_config(args.config))
            seed = load_config(args.config).seed
        else:
            from xcohort.data.synthetic import make_fixture

            dataset = make_fixture()
            seed = 0
        print(json.dumps(leakage_audit(dataset, seed=seed), indent=2))
        return 0
    parser.error(f"unknown command {args.command}")
    return 2


if __name__ == "__main__":
    sys.exit(main())
