"""``rct-rand`` command line interface.

Five subcommands: ``simple``, ``block``, ``stratified``, ``minimize`` and
``verify``. Generation commands always write a deterministic allocation CSV, a
SHA-256 audit manifest and (optionally) a Markdown audit certificate.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Sequence

from . import __version__
from .algorithms import (
    AllocationResult,
    minimize,
    parse_ratio,
    parse_strata,
    permuted_block,
    simple,
    stratified_block,
)
from .audit import (
    build_manifest,
    manifest_json,
    render_allocation_csv,
    render_audit_markdown,
    verify_allocation,
)

DEFAULT_SEED = 20260101


def _parse_arms(text: str) -> list[str]:
    arms = [arm.strip() for arm in text.split(",") if arm.strip()]
    if len(arms) < 2:
        raise argparse.ArgumentTypeError("--arms needs at least two comma-separated labels")
    return arms


def _parse_int_list(text: str) -> list[int]:
    try:
        values = [int(part.strip()) for part in text.split(",") if part.strip()]
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected comma-separated integers, got {text!r}") from exc
    if not values:
        raise argparse.ArgumentTypeError("expected at least one integer")
    return values


def _parse_weights(text: str) -> dict[str, float]:
    weights: dict[str, float] = {}
    for chunk in text.split(","):
        chunk = chunk.strip()
        if not chunk:
            continue
        if "=" not in chunk:
            raise argparse.ArgumentTypeError(f"weight {chunk!r} must look like factor=value")
        name, raw = chunk.split("=", 1)
        try:
            value = float(raw)
        except ValueError as exc:
            raise argparse.ArgumentTypeError(f"weight for {name!r} is not a number") from exc
        if value <= 0:
            raise argparse.ArgumentTypeError(f"weight for {name!r} must be positive")
        weights[name.strip()] = value
    return weights


def _add_output_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--out-dir", default=".", help="directory for CSV, manifest and certificate (default: .)"
    )
    parser.add_argument(
        "--prefix", default=None, help="output filename prefix (default: algorithm name)"
    )
    parser.add_argument(
        "--certificate", action="store_true", help="also write a Markdown audit certificate"
    )


def _write_outputs(
    result: AllocationResult, args: argparse.Namespace, filename_prefix: str | None = None
) -> int:
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix or filename_prefix or result.algorithm
    allocation_name = f"{prefix}_allocation.csv"
    manifest_name = f"{prefix}_manifest.json"

    allocation_text = render_allocation_csv(result)
    manifest = build_manifest(result, allocation_text, allocation_name)
    (out_dir / allocation_name).write_text(allocation_text, encoding="utf-8", newline="")
    (out_dir / manifest_name).write_text(manifest_json(manifest), encoding="utf-8", newline="")

    counts = ", ".join(
        f"{arm}={manifest['allocation']['counts'][arm]}" for arm in manifest["arms"]
    )
    print(f"method: {result.method_label}")
    print(f"participants: {result.n}")
    print(f"arm counts: {counts}")
    print(f"allocation csv: {out_dir / allocation_name}")
    print(f"sha256: {manifest['allocation']['sha256']}")
    print(f"manifest: {out_dir / manifest_name}")
    print(
        "chi-square: statistic "
        f"{manifest['balance']['statistic']:.4f}, df {manifest['balance']['df']}, "
        f"p {manifest['balance']['p_value']:.6f}"
    )

    if args.certificate:
        certificate_name = f"{prefix}_audit.md"
        markdown = render_audit_markdown(
            result, manifest, allocation_name, manifest_name
        )
        (out_dir / certificate_name).write_text(markdown, encoding="utf-8", newline="")
        print(f"certificate: {out_dir / certificate_name}")
    return 0


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="rct-rand",
        description=(
            "Generate reproducible clinical trial allocation schedules with SHA-256 "
            "audit manifests, chi-square balance checks and CONSORT methods text."
        ),
    )
    parser.add_argument("--version", action="version", version=f"rct-rand {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    simple_p = sub.add_parser("simple", help="simple randomization")
    simple_p.add_argument("--n", type=int, required=True, help="number of participants")
    simple_p.add_argument("--arms", type=_parse_arms, default=["A", "B"])
    simple_p.add_argument("--ratio", default="1:1")
    simple_p.add_argument("--seed", type=int, default=DEFAULT_SEED)
    _add_output_args(simple_p)

    block_p = sub.add_parser("block", help="permuted block randomization")
    block_p.add_argument("--n", type=int, required=True)
    block_p.add_argument("--arms", type=_parse_arms, default=["A", "B"])
    block_p.add_argument("--ratio", default="1:1")
    block_p.add_argument(
        "--block-sizes",
        type=_parse_int_list,
        default=[4, 6, 8],
        help="comma-separated block lengths, e.g. 6,9 (default: 4,6,8)",
    )
    block_p.add_argument("--seed", type=int, default=DEFAULT_SEED)
    _add_output_args(block_p)

    strat_p = sub.add_parser("stratified", help="stratified permuted block randomization")
    strat_p.add_argument(
        "--strata",
        required=True,
        help='strata spec, e.g. "center=C1,C2,C3;risk=low,high"',
    )
    strat_p.add_argument("--n-per-stratum", type=int, required=True)
    strat_p.add_argument("--arms", type=_parse_arms, default=["A", "B"])
    strat_p.add_argument("--ratio", default="1:1")
    strat_p.add_argument("--block-sizes", type=_parse_int_list, default=[4, 6])
    strat_p.add_argument("--seed", type=int, default=DEFAULT_SEED)
    _add_output_args(strat_p)

    min_p = sub.add_parser(
        "minimize", help="Pocock-Simon covariate-adaptive minimization"
    )
    min_p.add_argument("enrollment_csv", help="CSV of synthetic participants with factor columns")
    min_p.add_argument("--factors", required=True, help="comma-separated factor columns")
    min_p.add_argument("--arms", type=_parse_arms, default=["A", "B"])
    min_p.add_argument("--ratio", default="1:1")
    min_p.add_argument("--p-bias", type=float, default=0.75)
    min_p.add_argument("--criterion", choices=["range", "variance"], default="range")
    min_p.add_argument("--weights", type=_parse_weights, default=None)
    min_p.add_argument("--seed", type=int, default=DEFAULT_SEED)
    _add_output_args(min_p)

    verify_p = sub.add_parser(
        "verify", help="verify an allocation CSV against its audit manifest"
    )
    verify_p.add_argument("allocation_csv")
    verify_p.add_argument("--manifest", required=True)
    verify_p.add_argument("--quiet", action="store_true")
    return parser


def _read_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"{path} has no header row")
        return [dict(row) for row in reader]


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    try:
        if args.command == "simple":
            ratio = parse_ratio(args.ratio, len(args.arms))
            result = simple(args.n, args.arms, ratio, args.seed)
            return _write_outputs(result, args)
        if args.command == "block":
            ratio = parse_ratio(args.ratio, len(args.arms))
            result = permuted_block(
                args.n, args.arms, ratio, args.block_sizes, args.seed
            )
            return _write_outputs(result, args)
        if args.command == "stratified":
            ratio = parse_ratio(args.ratio, len(args.arms))
            strata = parse_strata(args.strata)
            result = stratified_block(
                strata,
                args.n_per_stratum,
                args.arms,
                ratio,
                args.block_sizes,
                args.seed,
            )
            return _write_outputs(result, args)
        if args.command == "minimize":
            ratio = parse_ratio(args.ratio, len(args.arms))
            factors = [name.strip() for name in args.factors.split(",") if name.strip()]
            rows = _read_rows(Path(args.enrollment_csv))
            result = minimize(
                rows,
                factors,
                args.arms,
                ratio,
                args.p_bias,
                args.seed,
                args.criterion,
                args.weights,
            )
            return _write_outputs(result, args)
        if args.command == "verify":
            csv_path = Path(args.allocation_csv)
            manifest_path = Path(args.manifest)
            report = verify_allocation(
                csv_path.read_text(encoding="utf-8"),
                json.loads(manifest_path.read_text(encoding="utf-8")),
            )
            if not args.quiet:
                for check in report["checks"]:
                    mark = "ok  " if check["ok"] else "FAIL"
                    print(f"[{mark}] {check['name']}: {check['detail']}")
                for error in report["errors"]:
                    print(f"error: {error}", file=sys.stderr)
            if report["ok"]:
                print("verification passed")
                return 0
            print("verification failed", file=sys.stderr)
            return 1
    except (ValueError, OSError, json.JSONDecodeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 2
