"""Publication-grade vector SVG for allocation balance, with zero dependencies.

Every coordinate is formatted from a rounded decimal string, so the SVG bytes
are identical across platforms. The left panel plots cumulative allocation
shares against the target ratio (variable blocks hug the target line); the
right panel shows per-stratum arm counts.
"""

from __future__ import annotations

from typing import Mapping, Sequence
from xml.sax.saxutils import escape

from .algorithms import AllocationResult

__all__ = ["render_balance_svg"]

_PALETTE = ["#1f5fa9", "#c0392b", "#2e8b57", "#8e44ad", "#d68910", "#16a085"]
_GRID = "#d7dde5"
_AXIS = "#4a5568"
_TEXT = "#1a202c"
_MUTED = "#5b6778"


def _n(value: float, digits: int = 2) -> str:
    text = f"{value:.{digits}f}"
    if text.startswith("-0.") and float(text) == 0:
        text = text[1:]
    return text


def _color(index: int) -> str:
    return _PALETTE[index % len(_PALETTE)]


def _arm_color(arms: Sequence[str], arm: str) -> str:
    return _color(list(arms).index(arm))


def _legend(
    x: float, y: float, arms: Sequence[str], targets: Mapping[str, float], stride: float = 20
) -> list[str]:
    parts: list[str] = []
    for index, arm in enumerate(arms):
        line_y = y + index * stride
        parts.append(
            f'<line x1="{_n(x)}" y1="{_n(line_y)}" x2="{_n(x + 22)}" y2="{_n(line_y)}" '
            f'stroke="{_arm_color(arms, arm)}" stroke-width="3"/>'
        )
        parts.append(
            f'<text x="{_n(x + 28)}" y="{_n(line_y + 4)}" font-size="12" fill="{_TEXT}">'
            f"{escape(arm)} (target {_n(targets[arm] * 100, 1)}%)</text>"
        )
    return parts


def render_balance_svg(
    result: AllocationResult, manifest: Mapping, width: int = 1120, height: int = 600
) -> str:
    """Render the two-panel allocation balance figure as an SVG string."""
    arms = list(result.arms)
    assignments = result.assignments
    total = len(assignments)
    targets = {
        arm: share / sum(result.ratio) for arm, share in zip(arms, result.ratio)
    }

    # Geometry -------------------------------------------------------------
    left, top, plot_w, plot_h = 72.0, 136.0, 520.0, 340.0
    right, right_w = 668.0, 384.0

    parts: list[str] = []
    parts.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" role="img" '
        f'aria-labelledby="title desc">'
    )
    parts.append('<title id="title">Clinical trial randomization balance</title>')
    parts.append(
        '<desc id="desc">Left: cumulative allocation share by enrollment order against '
        "the target ratio. Right: per-stratum arm counts. Synthetic demonstration data "
        "only.</desc>"
    )
    parts.append(f'<rect width="{width}" height="{height}" fill="#ffffff"/>')

    # Header ---------------------------------------------------------------
    parts.append(
        f'<text x="32" y="42" font-family="Helvetica, Arial, sans-serif" font-size="22" '
        f'font-weight="700" fill="{_TEXT}">Allocation balance under stratified '
        "permuted-block randomization</text>"
    )
    parts.append(
        f'<text x="32" y="68" font-family="Helvetica, Arial, sans-serif" font-size="13" '
        f'fill="{_MUTED}">Synthetic demo (synthetic_demo_only) · {escape(result.method_label)} · '
        f"n = {total} · ratio {':'.join(str(v) for v in result.ratio)} · seed "
        f"{result.seed}</text>"
    )
    parts.append(
        f'<text x="32" y="88" font-family="Helvetica, Arial, sans-serif" font-size="12" '
        f'fill="{_MUTED}">Vertical guides mark completed permuted blocks; dashed lines '
        "mark the target allocation share.</text>"
    )

    # Panel titles ---------------------------------------------------------
    parts.append(
        f'<text x="{_n(left)}" y="{_n(top - 18)}" font-family="Helvetica, Arial, sans-serif" '
        f'font-size="14" font-weight="600" fill="{_TEXT}">Cumulative allocation share</text>'
    )
    parts.append(
        f'<text x="{_n(right)}" y="{_n(top - 18)}" font-family="Helvetica, Arial, sans-serif" '
        f'font-size="14" font-weight="600" fill="{_TEXT}">Arm counts by stratum</text>'
    )

    # Left frame and grid --------------------------------------------------
    parts.append(
        f'<rect x="{_n(left)}" y="{_n(top)}" width="{_n(plot_w)}" height="{_n(plot_h)}" '
        f'fill="#fbfcfe" stroke="{_AXIS}" stroke-width="1"/>'
    )
    for step in range(0, 5):
        share = step / 4
        y = top + (1 - share) * plot_h
        parts.append(
            f'<line x1="{_n(left)}" y1="{_n(y)}" x2="{_n(left + plot_w)}" y2="{_n(y)}" '
            f'stroke="{_GRID}" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{_n(left - 10)}" y="{_n(y + 4)}" text-anchor="end" '
            f'font-family="Helvetica, Arial, sans-serif" font-size="11" fill="{_MUTED}">'
            f"{int(round(share * 100))}%</text>"
        )

    def x_at(order: int) -> float:
        if total <= 1:
            return left + plot_w / 2
        return left + (order - 1) / (total - 1) * plot_w

    def y_at(share: float) -> float:
        return top + (1 - share) * plot_h

    # Block guides ---------------------------------------------------------
    cumulative = 0
    for block in result.blocks:
        cumulative += int(block["allocated"])
        if cumulative >= total:
            continue
        x = x_at(cumulative)
        parts.append(
            f'<line x1="{_n(x)}" y1="{_n(top)}" x2="{_n(x)}" y2="{_n(top + plot_h)}" '
            f'stroke="#e2e8f0" stroke-width="1"/>'
        )

    # Target lines ---------------------------------------------------------
    for arm in arms:
        color = _arm_color(arms, arm)
        y = y_at(targets[arm])
        parts.append(
            f'<line x1="{_n(left)}" y1="{_n(y)}" x2="{_n(left + plot_w)}" y2="{_n(y)}" '
            f'stroke="{color}" stroke-width="1.4" stroke-dasharray="6 4" opacity="0.55"/>'
        )

    # Cumulative series ----------------------------------------------------
    running = {arm: 0 for arm in arms}
    points = {arm: [] for arm in arms}
    for index, item in enumerate(assignments, start=1):
        running[item.arm] += 1
        for arm in arms:
            points[arm].append((x_at(index), y_at(running[arm] / index)))

    for arm in arms:
        path = " ".join(f"{_n(x, 2)},{_n(y, 2)}" for x, y in points[arm])
        parts.append(
            f'<polyline points="{path}" fill="none" stroke="{_arm_color(arms, arm)}" '
            'stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>'
        )

    # X axis ---------------------------------------------------------------
    parts.append(
        f'<line x1="{_n(left)}" y1="{_n(top + plot_h)}" x2="{_n(left + plot_w)}" '
        f'y2="{_n(top + plot_h)}" stroke="{_AXIS}" stroke-width="1"/>'
    )
    ticks = sorted({1, max(1, total // 4), max(1, total // 2), max(1, (3 * total) // 4), max(1, total)})
    for tick in ticks:
        x = x_at(tick)
        parts.append(
            f'<text x="{_n(x)}" y="{_n(top + plot_h + 20)}" text-anchor="middle" '
            f'font-family="Helvetica, Arial, sans-serif" font-size="11" fill="{_MUTED}">'
            f"{tick}</text>"
        )
    parts.append(
        f'<text x="{_n(left + plot_w / 2)}" y="{_n(top + plot_h + 42)}" text-anchor="middle" '
        f'font-family="Helvetica, Arial, sans-serif" font-size="12" fill="{_MUTED}">'
        "Enrollment order</text>"
    )

    # Left legend ----------------------------------------------------------
    legend_x = left + 18
    legend_y = top + 24
    parts.append(
        f'<rect x="{_n(legend_x - 8)}" y="{_n(legend_y - 16)}" width="220" '
        f'height="{_n(22 + 20 * len(arms))}" fill="#ffffff" fill-opacity="0.88" '
        f'stroke="{_GRID}" stroke-width="1" rx="4"/>'
    )
    parts.extend(_legend(legend_x, legend_y, arms, targets))

    # Right panel ----------------------------------------------------------
    strata_labels: list[str] = []
    for item in assignments:
        if item.stratum not in strata_labels:
            strata_labels.append(item.stratum)
    if not strata_labels:
        strata_labels = ["all"]

    counts: dict[str, dict[str, int]] = {
        label: {arm: 0 for arm in arms} for label in strata_labels
    }
    for item in assignments:
        counts[item.stratum][item.arm] += 1

    max_count = max(
        (count for row in counts.values() for count in row.values()), default=1
    )
    max_count = max(max_count, 1)
    parts.append(
        f'<rect x="{_n(right)}" y="{_n(top)}" width="{_n(right_w)}" height="{_n(plot_h)}" '
        f'fill="#fbfcfe" stroke="{_AXIS}" stroke-width="1"/>'
    )
    for step in range(0, 5):
        value = max_count * step / 4
        y = top + plot_h - (value / max_count) * plot_h
        parts.append(
            f'<line x1="{_n(right)}" y1="{_n(y)}" x2="{_n(right + right_w)}" y2="{_n(y)}" '
            f'stroke="{_GRID}" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{_n(right - 8)}" y="{_n(y + 4)}" text-anchor="end" '
            f'font-family="Helvetica, Arial, sans-serif" font-size="11" fill="{_MUTED}">'
            f"{_n(value, 0)}</text>"
        )

    group_w = right_w / len(strata_labels)
    bar_gap = 3.0
    bar_w = max(6.0, (group_w * 0.68 - bar_gap * (len(arms) - 1)) / len(arms))
    for group_index, label in enumerate(strata_labels):
        center = right + group_w * (group_index + 0.5)
        total_bar_w = bar_w * len(arms) + bar_gap * (len(arms) - 1)
        start = center - total_bar_w / 2
        for arm_index, arm in enumerate(arms):
            value = counts[label][arm]
            bar_h = value / max_count * (plot_h - 24)
            x = start + arm_index * (bar_w + bar_gap)
            y = top + plot_h - bar_h
            parts.append(
                f'<rect x="{_n(x)}" y="{_n(y)}" width="{_n(bar_w)}" height="{_n(bar_h)}" '
                f'fill="{_arm_color(arms, arm)}" opacity="0.9"/>'
            )
            parts.append(
                f'<text x="{_n(x + bar_w / 2)}" y="{_n(y - 4)}" text-anchor="middle" '
                f'font-family="Helvetica, Arial, sans-serif" font-size="10" fill="{_TEXT}">'
                f"{value}</text>"
            )
        nice = label.replace("; ", " / ").replace("=", " ")
        parts.append(
            f'<text x="{_n(center)}" y="{_n(top + plot_h + 16)}" text-anchor="end" '
            f'font-family="Helvetica, Arial, sans-serif" font-size="10" fill="{_MUTED}" '
            f'transform="rotate(-28 {_n(center)} {_n(top + plot_h + 16)})">'
            f"{escape(nice)}</text>"
        )

    digest = str(manifest.get("allocation", {}).get("sha256", ""))
    parts.append(
        f'<text x="32" y="{_n(height - 18)}" font-family="Helvetica, Arial, sans-serif" '
        f'font-size="11" fill="{_MUTED}">Synthetic data only · allocation SHA-256 '
        f"{escape(digest[:24])}… · clinical-trial-randomization-cli v1.0.0</text>"
    )
    parts.append("</svg>")
    return "\n".join(parts) + "\n"
