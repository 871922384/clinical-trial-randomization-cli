"""Command-line interface for clinical-rand."""

from __future__ import annotations

import argparse
import os
import sys
from typing import Any, Sequence

from . import __version__
from .audit import (
    build_receipt,
    csv_text,
    load_receipt,
    sha256_file,
    sha256_text,
    verify_receipt,
    write_receipt,
    write_text,
)
from .balance import balance_check
from .consort import consort_summary, render_markdown
from .engines import (
    GenerationResult,
    default_block_sizes,
    generate_permuted_block,
    generate_simple,
)
from .errors import ClinicalRandError
from .jsonutil import dumps
from .minimization import run_minimization
from .parsing import (
    load_records,
    parse_block_sizes,
    parse_columns,
    parse_ratio,
    parse_strata,
)
from .rcode import code_for
from .rng import seed_commitment
from .stats import binomial_exact_two_sided, chi2_gof
from .svg import write_love_plot


def _short(digest: str, length: int = 16) -> str:
    return digest[:length] + ("..." if len(digest) > length else "")


def _fmt(value: Any) -> str:
    if value is None:
        return "NA"
    if isinstance(value, float):
        if value != value:
            return "NA"
        if value in (float("inf"), float("-inf")):
            return "inf" if value > 0 else "-inf"
        return f"{value:.4f}"
    return str(value)


def _print_arm_counts(counts: dict[str, int]) -> None:
    width = max(len(name) for name in counts) if counts else 4
    for name, count in counts.items():
        print(f"  {name:<{width}}  {count}")


def _envelopes_markdown(result: GenerationResult, seed: str | int) -> str:
    factors = [item["name"] for item in result.parameters.get("strata", [])]
    block_sizes: dict[tuple[str, int], int] = {}
    for row in result.rows:
        key = (str(row["stratum"]), int(row["block"]))
        block_sizes[key] = block_sizes.get(key, 0) + 1
    lines = [
        "# Allocation envelopes",
        "",
        "> **CONFIDENTIAL.** For synthetic demonstration only (`synthetic_demo_only`).",
        "> Verify the schedule SHA-256 and the seed commitment before opening any envelope.",
        "> Open an envelope only after the participant is irreversibly enrolled.",
        "",
        f"- Tool: clinical-rand {__version__}",
        f"- Engine: `{result.engine}`",
        f"- Seed commitment (SHA-256): `{seed_commitment(seed)}`",
        f"- Schedule rows: {len(result.rows)}",
        "",
    ]
    for row in result.rows:
        key = (str(row["stratum"]), int(row["block"]))
        lines.append(f"## Envelope {int(row['envelope']):04d}")
        lines.append("")
        if row["stratum"]:
            lines.append(f"- Stratum: `{row['stratum']}`")
        for factor in factors:
            lines.append(f"- {factor}: {row.get(factor, '')}")
        lines.append(
            f"- Block {row['block']}, position {row['position_in_block']} of {block_sizes[key]}"
        )
        lines.append(f"- Allocation: **{row['arm']}**")
        lines.append("")
        lines.append("---")
        lines.append("")
    return "\n".join(lines)


def _summary_text(
    result: GenerationResult,
    *,
    seed: str | int,
    schedule_path: str | None,
    schedule_digest: str,
    receipt_path: str | None,
    envelope_path: str | None = None,
) -> None:
    print(f"engine: {result.engine}")
    print(f"total allocations: {result.summary['total']}")
    print(f"seed commitment (SHA-256): {seed_commitment(seed)}")
    print("arm counts:")
    _print_arm_counts(result.summary["by_arm"])
    if result.engine == "permuted-block":
        print(
            "block sizes: " + ", ".join(str(size) for size in result.parameters["block_sizes"])
        )
        strata = result.parameters.get("strata", [])
        if strata:
            print("strata:")
            for name, levels in [(item["name"], item["levels"]) for item in strata]:
                print(f"  {name}: {', '.join(levels)}")
            print(f"allocations per stratum: {result.parameters['n_per_stratum']}")
    if result.engine == "simple" and result.summary.get("allocation_test"):
        test = result.summary["allocation_test"]
        print(
            f"allocation chi-square: statistic={_fmt(test['statistic'])}, "
            f"df={test['df']}, p={_fmt(test['p_value'])}"
        )
        if test.get("exact_binomial_p") is not None:
            print(f"exact binomial p: {_fmt(test['exact_binomial_p'])}")
    if result.engine == "minimization":
        print(f"metric: {result.summary['metric']}, p_bias: {result.summary['p_bias']}")
        print("factor-level balance:")
        for factor, levels in result.summary["final_balance"].items():
            for level, info in levels.items():
                counts = ", ".join(
                    f"{arm}={count}" for arm, count in info["counts"].items()
                )
                print(f"  {factor}={level}: {counts} (score {_fmt(info['score'])})")
    print(f"schedule sha256: {schedule_digest}")
    if schedule_path:
        print(f"schedule: {schedule_path}")
    if receipt_path:
        print(f"receipt: {receipt_path}")
    if envelope_path:
        print(f"envelopes: {envelope_path}")


def _generation_payload(
    result: GenerationResult, *, seed: str | int, text: str
) -> dict:
    return {
        "schema": "clinical-rand-schedule/1",
        "engine": result.engine,
        "parameters": result.parameters,
        "summary": result.summary,
        "seed_commitment_sha256": seed_commitment(seed),
        "schedule_sha256": sha256_text(text),
        "columns": list(result.columns),
        "rows": result.rows,
    }


def _finalize_generation(
    result: GenerationResult, args: argparse.Namespace, *, input_path: str | None = None
) -> int:
    text = csv_text(result.columns, result.rows)
    digest = sha256_text(text)
    schedule_path = getattr(args, "out", None)
    receipt_path: str | None = None
    envelope_path = getattr(args, "envelopes", None)

    if args.receipt and not schedule_path:
        raise ClinicalRandError("--receipt requires --out so the receipt can name the artifact")
    if schedule_path:
        write_text(schedule_path, text)
        if not args.no_receipt:
            receipt_path = args.receipt or os.path.splitext(schedule_path)[0] + ".receipt.json"
    elif args.receipt:
        receipt_path = args.receipt

    if envelope_path:
        write_text(envelope_path, _envelopes_markdown(result, args.seed))

    if receipt_path:
        extra_checks: list[dict] = []
        input_descriptor = None
        if input_path:
            input_descriptor = {
                "filename": os.path.basename(input_path),
                "sha256": sha256_file(input_path),
                "bytes": os.path.getsize(input_path),
            }
        receipt = build_receipt(
            result,
            seed=args.seed,
            artifact_filename=schedule_path or "schedule.csv",
            artifact_text=text,
            extra_checks=extra_checks,
            input_descriptor=input_descriptor,
        )
        if result.summary.get("allocation_test"):
            receipt["allocation_test"] = result.summary["allocation_test"]
        write_receipt(receipt_path, receipt)

    if args.json:
        print(dumps(_generation_payload(result, seed=args.seed, text=text), indent=2), end="")
    else:
        _summary_text(
            result,
            seed=args.seed,
            schedule_path=schedule_path,
            schedule_digest=digest,
            receipt_path=receipt_path,
            envelope_path=envelope_path,
        )
    return 0


def _command_permuted_block(args: argparse.Namespace) -> int:
    arms = parse_ratio(args.arms)
    strata = parse_strata(args.strata)
    sizes = parse_block_sizes(args.block_sizes) or default_block_sizes(arms)
    if args.r_code:
        print(
            code_for(
                "permuted-block",
                arms=arms,
                n=args.n,
                block_sizes=sizes,
                strata=strata,
                seed=args.seed,
            )
        )
        return 0
    result = generate_permuted_block(
        arms,
        args.n,
        block_sizes=sizes,
        strata=strata,
        seed=args.seed,
    )
    return _finalize_generation(result, args)


def _command_simple(args: argparse.Namespace) -> int:
    arms = parse_ratio(args.arms)
    if args.r_code:
        print(code_for("simple", arms=arms, n=args.n, seed=args.seed))
        return 0
    result = generate_simple(arms, args.n, seed=args.seed)
    names = [name for name, _ in arms]
    probabilities = [weight / sum(weight for _, weight in arms) for _, weight in arms]
    observed = [result.summary["by_arm"][name] for name in names]
    gof = chi2_gof(observed, probabilities)
    exact = None
    if len(names) == 2:
        exact = binomial_exact_two_sided(observed[0], args.n, probabilities[0])
    result.summary["allocation_test"] = {
        "method": "Pearson chi-square goodness of fit",
        "observed": dict(zip(names, observed)),
        "expected": dict(zip(names, gof["expected"])),
        "chi2": gof["statistic"],
        "statistic": gof["statistic"],
        "df": gof["df"],
        "p_value": gof["p_value"],
        "min_expected": gof["min_expected"],
        "exact_binomial_p": exact,
    }
    return _finalize_generation(result, args)


def _command_minimization(args: argparse.Namespace) -> int:
    arms = parse_ratio(args.arms)
    factors = parse_columns(args.factors)
    if not factors:
        raise ClinicalRandError("--factors requires at least one prognostic factor")
    if args.r_code:
        print(
            code_for(
                "minimization",
                arms=[name for name, _ in arms],
                factors=factors,
                seed=args.seed,
                metric=args.metric,
                p_bias=args.p_bias,
            )
        )
        return 0
    records, _ = load_records(args.input, required=[args.id_col, *factors])
    result = run_minimization(
        records,
        arms=arms,
        factors=factors,
        seed=args.seed,
        id_col=args.id_col,
        metric=args.metric,
        p_bias=args.p_bias,
    )
    return _finalize_generation(result, args, input_path=args.input)


def _balance_text(result: dict) -> None:
    print(f"arms: {', '.join(result['arms'])}")
    print(f"records: {result['n']}")
    print("")
    header = f"{'covariate':<24} {'kind':<12} {'max|SMD|':>9} {'flag':>6}  detail"
    print(header)
    print("-" * len(header))
    for item in [*result["continuous"], *result["categorical"]]:
        detail = ""
        if item["kind"] == "categorical" and item.get("chi2"):
            detail = f"chi2 p={_fmt(item['chi2']['p_value'])}"
        print(
            f"{item['name']:<24} {item['kind']:<12} {_fmt(item['max_abs_smd']):>9} "
            f"{'yes' if item['over_threshold'] else 'no':>6}  {detail}"
        )
    summary = result["summary"]
    print("")
    print(
        f"max |SMD| = {_fmt(summary['max_abs_smd'])}; "
        f"{summary['n_over_threshold']} covariate(s) exceed {summary['threshold']:g}"
    )


def _command_balance(args: argparse.Namespace) -> int:
    continuous = parse_columns(args.continuous)
    categorical = parse_columns(args.categorical)
    records, _ = load_records(args.input, required=[args.arm_col])
    if args.r_code:
        print(
            code_for(
                "balance-check",
                continuous=continuous,
                categorical=categorical,
                arm_col=args.arm_col,
                input_path=args.input,
            )
        )
        return 0
    result = balance_check(
        records,
        arm_col=args.arm_col,
        continuous=continuous,
        categorical=categorical,
        reference=args.reference,
        threshold=args.threshold,
    )
    if args.svg:
        write_love_plot(args.svg, result)
    if args.json:
        print(dumps(result, indent=2), end="")
    else:
        _balance_text(result)
        if args.svg:
            print(f"love plot: {args.svg}")
    return 0


def _command_verify(args: argparse.Namespace) -> int:
    report = verify_receipt(
        args.schedule,
        args.receipt,
        seed=args.seed,
        input_path=args.input,
    )
    if args.json:
        print(dumps(report, indent=2), end="")
    else:
        print(f"engine: {report['engine']}")
        print(f"schedule sha256: {report['schedule']['sha256']}")
        print(f"seed commitment: {report['receipt']['seed_commitment_sha256']}")
        print("checks:")
        for check in report["checks"]:
            status = "PASS" if check["ok"] else "FAIL"
            print(f"  [{status}] {check['name']}: {check['detail']}")
        print("")
        print("VERIFIED" if report["ok"] else "VERIFICATION FAILED")
    return 0 if report["ok"] else 1


def _command_consort(args: argparse.Namespace) -> int:
    receipt = load_receipt(args.receipt)
    summary = consort_summary(receipt, title=args.title)
    if args.format == "json":
        text = dumps(summary, indent=2)
    else:
        text = render_markdown(summary)
    if args.out:
        write_text(args.out, text)
        print(f"wrote {args.out}")
    else:
        print(text, end="" if text.endswith("\n") else "\n")
    return 0


def _command_engines(args: argparse.Namespace) -> int:
    from . import ENGINES

    if args.json:
        payload = {
            "schema": "clinical-rand-engines/1",
            "version": __version__,
            "engines": ENGINES,
        }
        print(dumps(payload, indent=2), end="")
        return 0
    print(f"clinical-rand {__version__}")
    for name, info in ENGINES.items():
        print("")
        print(f"{name}: {info['description']}")
        print(f"  parameters: {', '.join(info['parameters'])}")
        print(f"  reference:  {info['reference']}")
    return 0


def _command_r_code(args: argparse.Namespace) -> int:
    kwargs: dict[str, Any] = {"seed": args.seed}
    if args.engine == "permuted-block":
        arms = parse_ratio(args.arms)
        kwargs.update(
            arms=arms,
            n=args.n,
            block_sizes=parse_block_sizes(args.block_sizes) or default_block_sizes(arms),
            strata=parse_strata(args.strata),
        )
    elif args.engine == "simple":
        kwargs.update(arms=parse_ratio(args.arms), n=args.n)
    elif args.engine == "minimization":
        kwargs.update(
            arms=[name for name, _ in parse_ratio(args.arms)],
            factors=parse_columns(args.factors),
            metric=args.metric,
            p_bias=args.p_bias,
        )
        if not kwargs["factors"]:
            raise ClinicalRandError("--factors is required for minimization")
    else:
        kwargs.update(
            continuous=parse_columns(args.continuous),
            categorical=parse_columns(args.categorical),
            arm_col=args.arm_col,
            input_path=args.input or "baseline.csv",
        )
    print(code_for(args.engine, **kwargs))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="clinical-rand",
        description=(
            "Deterministic clinical trial randomization schedules, SHA-256 audit "
            "receipts, and covariate balance checks. Synthetic demonstration data only."
        ),
    )
    parser.add_argument("--version", action="version", version=f"clinical-rand {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    def add_common_output(sub: argparse.ArgumentParser, *, receipt: bool = True) -> None:
        sub.add_argument("--out", help="write the schedule/allocation log as CSV")
        sub.add_argument("--json", action="store_true", help="emit the result as JSON")
        if receipt:
            sub.add_argument("--receipt", help="receipt JSON path (default: alongside --out)")
            sub.add_argument(
                "--no-receipt", action="store_true", help="do not write a receipt"
            )

    block = subparsers.add_parser(
        "permuted-block",
        aliases=["block"],
        help="stratified permuted-block randomization",
    )
    block.add_argument("--arms", "--ratio", dest="arms", required=True,
                       help='allocation ratio, e.g. "Control:1,Treatment:2"')
    block.add_argument("--n", type=int, required=True,
                       help="allocations per stratum (total when --strata is absent)")
    block.add_argument("--block-sizes", help='fixed or varying sizes, e.g. "4,6,8"')
    block.add_argument("--strata", help='factors, e.g. "site=A,B;sex=F,M"')
    block.add_argument("--seed", required=True, help="deterministic seed")
    block.add_argument("--envelopes", help="write blinded envelope cards as Markdown")
    block.add_argument("--r-code", action="store_true", help="print equivalent R code")
    add_common_output(block)
    block.set_defaults(handler=_command_permuted_block)

    simple = subparsers.add_parser(
        "simple", help="complete randomization with chi-square balance check"
    )
    simple.add_argument("--arms", "--ratio", dest="arms", required=True)
    simple.add_argument("--n", type=int, required=True)
    simple.add_argument("--seed", required=True)
    simple.add_argument("--r-code", action="store_true")
    add_common_output(simple)
    simple.set_defaults(handler=_command_simple)

    minimization = subparsers.add_parser(
        "minimization",
        aliases=["minimize"],
        help="Pocock-Simon covariate-adaptive minimization",
    )
    minimization.add_argument("--input", required=True,
                              help="CSV/JSON enrolled participants with prognostic factors")
    minimization.add_argument("--factors", required=True,
                              help="comma-separated prognostic factor columns")
    minimization.add_argument("--arms", "--ratio", dest="arms", required=True,
                              help="equal allocation, e.g. A:1,B:1")
    minimization.add_argument("--metric", choices=["range", "variance"], default="range")
    minimization.add_argument("--p-bias", type=float, default=0.75,
                              help="biased-coin probability (0.5 to 1.0)")
    minimization.add_argument("--id-col", default="participant_id")
    minimization.add_argument("--seed", required=True)
    minimization.add_argument("--r-code", action="store_true")
    add_common_output(minimization)
    minimization.set_defaults(handler=_command_minimization)

    balance = subparsers.add_parser(
        "balance-check", help="standardized mean differences and Love plot"
    )
    balance.add_argument("--input", required=True)
    balance.add_argument("--arm-col", default="arm")
    balance.add_argument("--continuous", default="", help="comma-separated continuous covariates")
    balance.add_argument("--categorical", default="", help="comma-separated categorical covariates")
    balance.add_argument("--reference", help="compare every arm against this reference arm")
    balance.add_argument("--threshold", type=float, default=0.10)
    balance.add_argument("--svg", help="write a publication-ready Love plot SVG")
    balance.add_argument("--json", action="store_true")
    balance.add_argument("--r-code", action="store_true")
    balance.set_defaults(handler=_command_balance)

    verify = subparsers.add_parser(
        "verify-receipt", help="verify a schedule CSV against its audit receipt"
    )
    verify.add_argument("--schedule", required=True)
    verify.add_argument("--receipt", required=True)
    verify.add_argument("--seed", help="recompute the artifact exactly from this seed")
    verify.add_argument("--input", help="enrolled participants file for minimization receipts")
    verify.add_argument("--json", action="store_true")
    verify.set_defaults(handler=_command_verify)

    consort = subparsers.add_parser(
        "consort-summary", help="CONSORT randomization methods scaffold"
    )
    consort.add_argument("--receipt", required=True)
    consort.add_argument("--format", choices=["md", "json"], default="md")
    consort.add_argument("--title", default="Randomization and allocation concealment")
    consort.add_argument("--out")
    consort.set_defaults(handler=_command_consort)

    engines = subparsers.add_parser("engines", help="list available engines")
    engines.add_argument("--json", action="store_true")
    engines.set_defaults(handler=_command_engines)

    rcode = subparsers.add_parser("r-code", help="print reproducible R equivalents")
    rcode.add_argument(
        "--engine",
        required=True,
        choices=["permuted-block", "simple", "minimization", "balance-check"],
    )
    rcode.add_argument("--arms", "--ratio", dest="arms", default="Control:1,Treatment:1")
    rcode.add_argument("--n", type=int, default=40)
    rcode.add_argument("--block-sizes")
    rcode.add_argument("--strata")
    rcode.add_argument("--seed", default="20261212")
    rcode.add_argument("--factors", default="age_grp,stage,site")
    rcode.add_argument("--metric", choices=["range", "variance"], default="range")
    rcode.add_argument("--p-bias", type=float, default=0.75)
    rcode.add_argument("--input")
    rcode.add_argument("--arm-col", default="arm")
    rcode.add_argument("--continuous", default="")
    rcode.add_argument("--categorical", default="")
    rcode.set_defaults(handler=_command_r_code)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.handler(args))
    except ClinicalRandError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except OSError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
