"""Reproducible gallery outputs used by the README and CI determinism check."""

from __future__ import annotations

from pathlib import Path

from .algorithms import stratified_block
from .audit import build_manifest, manifest_json, render_allocation_csv, render_audit_markdown
from .svg_plots import render_balance_svg

__all__ = ["DEMO_SEED", "stratified_demo", "build_gallery"]

DEMO_SEED = 20260101
GALLERY_FILES = (
    "allocation_balance_demo.svg",
    "stratified_allocation_demo.csv",
    "audit_manifest_demo.json",
    "audit_certificate_demo.md",
)


def stratified_demo():
    """180 synthetic participants, 3 centres x 2 risk levels, 2:1 allocation."""
    return stratified_block(
        {"center": ["C1", "C2", "C3"], "risk": ["low", "high"]},
        n_per_stratum=30,
        arms=["A", "B"],
        ratio=[2, 1],
        block_sizes=[6, 9],
        seed=DEMO_SEED,
    )


def build_gallery(out_dir: Path | str) -> dict[str, str]:
    """Render the gallery deterministically; returns filename -> SHA-256."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    result = stratified_demo()
    allocation_name = "stratified_allocation_demo.csv"
    allocation_text = render_allocation_csv(result)
    manifest = build_manifest(result, allocation_text, allocation_name)

    svg = render_balance_svg(result, manifest)
    markdown = render_audit_markdown(
        result, manifest, allocation_name, "audit_manifest_demo.json"
    )

    (out / "allocation_balance_demo.svg").write_text(svg, encoding="utf-8", newline="")
    (out / allocation_name).write_text(allocation_text, encoding="utf-8", newline="")
    (out / "audit_manifest_demo.json").write_text(
        manifest_json(manifest), encoding="utf-8", newline=""
    )
    (out / "audit_certificate_demo.md").write_text(
        markdown, encoding="utf-8", newline=""
    )
    import hashlib

    return {
        name: hashlib.sha256((out / name).read_bytes()).hexdigest()
        for name in GALLERY_FILES
    }
