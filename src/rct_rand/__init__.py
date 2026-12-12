"""Clinical trial randomization with reproducible SHA-256 audit manifests."""

from __future__ import annotations

__version__ = "1.0.0"

from .algorithms import (  # noqa: E402
    AllocationResult,
    Assignment,
    minimize,
    parse_ratio,
    parse_strata,
    permuted_block,
    simple,
    stratified_block,
)
from .audit import (  # noqa: E402
    build_manifest,
    manifest_json,
    render_allocation_csv,
    render_audit_markdown,
    verify_allocation,
)
from .svg_plots import render_balance_svg  # noqa: E402

__all__ = [
    "__version__",
    "AllocationResult",
    "Assignment",
    "simple",
    "permuted_block",
    "stratified_block",
    "minimize",
    "parse_ratio",
    "parse_strata",
    "build_manifest",
    "manifest_json",
    "render_allocation_csv",
    "render_audit_markdown",
    "verify_allocation",
    "render_balance_svg",
]
