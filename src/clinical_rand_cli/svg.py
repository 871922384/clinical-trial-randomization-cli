"""Pure-Python SVG Love plot for covariate balance."""

from __future__ import annotations

import math
from typing import Any
from xml.sax.saxutils import escape

from .errors import ClinicalRandError

_FONT = "Helvetica, Arial, sans-serif"


def _fmt(value: float) -> str:
    return f"{value:.2f}"


def _points(balance: dict) -> list[dict[str, Any]]:
    points: list[dict[str, Any]] = []
    for item in [*balance.get("continuous", []), *balance.get("categorical", [])]:
        value = item.get("max_abs_smd")
        if value is None:
            value = 0.0
        if not math.isfinite(value):
            value = 0.0
        points.append(
            {
                "label": item["name"],
                "kind": item["kind"],
                "value": abs(float(value)),
                "flag": bool(item.get("over_threshold")),
            }
        )
    if not points:
        raise ClinicalRandError("cannot draw a Love plot without covariates")
    points.sort(key=lambda item: (-item["value"], item["label"]))
    return points


def love_plot(
    balance: dict,
    *,
    title: str = "Covariate balance (absolute standardized mean difference)",
    width: int = 760,
) -> str:
    points = _points(balance)
    left, right, top, bottom = 210, 64, 84, 56
    row_height = 30
    plot_width = width - left - right
    height = top + row_height * len(points) + bottom
    largest = max(point["value"] for point in points)
    axis_max = max(0.25, math.ceil((largest + 0.02) * 20.0) / 20.0)
    tick_step = 0.05 if axis_max <= 0.65 else 0.10
    threshold = float(balance.get("summary", {}).get("threshold", 0.10))

    def x_pos(value: float) -> float:
        return left + (value / axis_max) * plot_width

    parts: list[str] = []
    parts.append('<?xml version="1.0" encoding="UTF-8"?>')
    parts.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="love-title love-desc">'
    )
    parts.append(f'<title id="love-title">{escape(title)}</title>')
    parts.append(
        '<desc id="love-desc">Absolute standardized mean differences per baseline '
        "covariate. Dashed reference lines mark 0.10 and 0.20.</desc>"
    )
    parts.append(f'<rect x="0" y="0" width="{width}" height="{height}" fill="#ffffff"/>')
    parts.append(
        f'<text x="{left}" y="34" font-family="{_FONT}" font-size="16" '
        f'font-weight="600" fill="#111827">{escape(title)}</text>'
    )
    parts.append(
        f'<text x="{left}" y="56" font-family="{_FONT}" font-size="12" '
        f'fill="#4b5563">Austin (2009) SMD; |SMD| &gt; 0.10 is the imbalance flag</text>'
    )

    tick = 0.0
    while tick <= axis_max + 1e-12:
        x = x_pos(tick)
        parts.append(
            f'<line x1="{x:.2f}" y1="{top - 6}" x2="{x:.2f}" '
            f'y2="{height - bottom + 6}" stroke="#e5e7eb" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{x:.2f}" y="{height - bottom + 24}" text-anchor="middle" '
            f'font-family="{_FONT}" font-size="11" fill="#374151">{_fmt(tick)}</text>'
        )
        tick += tick_step

    axis_y = height - bottom + 6
    parts.append(
        f'<line x1="{left}" y1="{axis_y}" x2="{left + plot_width}" y2="{axis_y}" '
        f'stroke="#111827" stroke-width="1"/>'
    )
    parts.append(
        f'<text x="{left + plot_width / 2:.2f}" y="{height - 14}" text-anchor="middle" '
        f'font-family="{_FONT}" font-size="12" fill="#111827">Absolute standardized mean difference</text>'
    )

    for value, color, label in (
        (0.10, "#d97706", "0.10"),
        (0.20, "#dc2626", "0.20"),
    ):
        if value <= axis_max:
            x = x_pos(value)
            parts.append(
                f'<line x1="{x:.2f}" y1="{top - 6}" x2="{x:.2f}" '
                f'y2="{height - bottom + 6}" stroke="{color}" stroke-width="1.5" '
                f'stroke-dasharray="5 4"/>'
            )
            parts.append(
                f'<text x="{x + 4:.2f}" y="{top - 10}" font-family="{_FONT}" '
                f'font-size="10" fill="{color}">{label}</text>'
            )

    if threshold not in (0.10, 0.20) and threshold <= axis_max:
        x = x_pos(threshold)
        parts.append(
            f'<line x1="{x:.2f}" y1="{top - 6}" x2="{x:.2f}" '
            f'y2="{height - bottom + 6}" stroke="#6b7280" stroke-width="1" '
            f'stroke-dasharray="2 3"/>'
        )

    for index, point in enumerate(points):
        y = top + index * row_height + row_height / 2
        x = x_pos(point["value"])
        color = "#b91c1c" if point["flag"] else "#1d4ed8"
        parts.append(
            f'<text x="{left - 12}" y="{y + 4:.2f}" text-anchor="end" '
            f'font-family="{_FONT}" font-size="12" fill="#111827">{escape(point["label"])}</text>'
        )
        parts.append(
            f'<line x1="{left}" y1="{y:.2f}" x2="{x:.2f}" y2="{y:.2f}" '
            f'stroke="#cbd5e1" stroke-width="2"/>'
        )
        parts.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5" fill="{color}" '
            f'stroke="#ffffff" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{x + 9:.2f}" y="{y + 4:.2f}" font-family="{_FONT}" '
            f'font-size="11" fill="#374151">{point["value"]:.3f}</text>'
        )

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def write_love_plot(path: str, balance: dict, *, title: str | None = None) -> str:
    svg = love_plot(balance, **({"title": title} if title else {}))
    from .audit import write_text

    write_text(path, svg)
    return svg
