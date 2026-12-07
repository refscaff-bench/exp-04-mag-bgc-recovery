#!/usr/bin/env python3
"""
Render a schematic of the 6 BGC-QUAST reference alignment states (Ground Truth +
5 assembly outcomes) and scaffolding upgrade pathways (Regime A: BGC Rescue;
Regime B: Defragmentation & Gap Bridging).
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


def draw_bar(
    ax,
    x0: float,
    x1: float,
    y: float,
    h: float,
    facecolor: str,
    edgecolor: str = "none",
    alpha: float = 1.0,
    linestyle: str = "-",
    linewidth: float = 1.0,
    zorder: int = 3,
) -> None:
    width = max(0.004, x1 - x0)
    patch = FancyBboxPatch(
        (x0, y - h / 2.0),
        width,
        h,
        boxstyle="round,pad=0.0,rounding_size=0.006",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linestyle=linestyle,
        linewidth=linewidth,
        alpha=alpha,
        zorder=zorder,
    )
    ax.add_patch(patch)


def render_schema(output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)

    plt.rcParams["font.family"] = "DejaVu Sans"
    fig, ax = plt.subplots(figsize=(15.5, 8.0), dpi=300)
    fig.patch.set_facecolor("#0f172a")
    ax.set_facecolor("#0f172a")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    # Title & Subtitle
    ax.text(
        0.50,
        0.965,
        "BGC-QUAST Reference States & Scaffolding Upgrade Pathways",
        ha="center",
        va="center",
        fontsize=15.5,
        fontweight="bold",
        color="#f8fafc",
    )
    ax.text(
        0.50,
        0.933,
        "Mapping ground-truth reference operons to assembly outcomes and Chapter 8 scaffolding objectives",
        ha="center",
        va="center",
        fontsize=9.8,
        color="#94a3b8",
    )

    # Coordinate mapping for the Reference BGC Span (0% -> 100%)
    rx0, rx1 = 0.295, 0.735
    rspan = rx1 - rx0

    def pct_to_x(pct: float) -> float:
        return rx0 + (pct / 100.0) * rspan

    # Top reference span header and tick ruler
    ax.text(
        (rx0 + rx1) / 2.0,
        0.896,
        "Reference BGC Span (0% to 100%)",
        ha="center",
        va="center",
        fontsize=9.2,
        fontweight="bold",
        color="#e2e8f0",
    )

    ry_top = 0.858
    ax.plot([rx0, rx1], [ry_top, ry_top], color="#cbd5e1", linewidth=1.4, zorder=4)
    for pct, lbl, col in [
        (0, "0%", "#cbd5e1"),
        (10, "10%", "#fca5a5"),
        (90, "90%", "#6ee7b7"),
        (100, "100%", "#cbd5e1"),
    ]:
        xp = pct_to_x(pct)
        tick_h = 0.010 if pct in (0, 100) else 0.007
        ax.plot([xp, xp], [ry_top - tick_h, ry_top + tick_h], color=col, linewidth=1.3, zorder=4)
        ax.text(
            xp,
            ry_top + 0.012,
            lbl,
            ha="center",
            va="bottom",
            fontsize=8.0,
            fontweight="bold",
            color=col,
        )

    # Vertical threshold guide lines across all 6 tracks
    y_bottom_track = 0.080
    y_top_track = 0.840
    for pct, col, ls in [
        (0, "#475569", ":"),
        (10, "#ef4444", "--"),
        (90, "#10b981", "--"),
        (100, "#475569", ":"),
    ]:
        xp = pct_to_x(pct)
        ax.plot([xp, xp], [y_bottom_track, y_top_track], color=col, linestyle=ls, linewidth=1.0, alpha=0.50, zorder=1)

    # Track Y positions (top to bottom)
    ys = [0.785, 0.655, 0.525, 0.395, 0.265, 0.135]
    card_h = 0.102
    bar_h = 0.032

    tracks = [
        {
            "y": ys[0],
            "title": "1. GROUND TRUTH (Reference)",
            "sub": "Complete uninterrupted operon (100% span)",
            "badge": "Reference Ruler",
            "border": "#10b981",
            "color": "#10b981",
            "segments": [(0.0, 100.0)],
            "ghost": None,
        },
        {
            "y": ys[1],
            "title": "2. FULL REF. BGC (Single-Contig)",
            "sub": "Assembly 1: ≥ 90% span intact on 1 contig",
            "badge": "F_single (Optimal)",
            "border": "#10b981",
            "color": "#059669",
            "segments": [(1.5, 97.5)],
            "ghost": (0.0, 100.0),
        },
        {
            "y": ys[2],
            "title": "3. FULL REF. BGC (Multi-Contig)",
            "sub": "Assembly 2: ≥ 90% span split across ≥ 2 contigs",
            "badge": "F_multi (Order / Orient)",
            "border": "#38bdf8",
            "color": "#0284c7",
            "segments": [(1.5, 32.5), (36.5, 67.5), (71.5, 97.5)],
            "ghost": (0.0, 100.0),
        },
        {
            "y": ys[3],
            "title": "4. PARTIAL BGC (Single-Contig)",
            "sub": "Assembly 3: 10% – 90% span on 1 large contig",
            "badge": "Partial (Truncated)",
            "border": "#f59e0b",
            "color": "#d97706",
            "segments": [(2.0, 58.0)],
            "ghost": (0.0, 100.0),
        },
        {
            "y": ys[4],
            "title": "5. PARTIAL BGC (Multi-Contig)",
            "sub": "Assembly 4: 10% – 90% span across fragments",
            "badge": "Partial (Fragmented)",
            "border": "#f59e0b",
            "color": "#f59e0b",
            "segments": [(4.0, 21.0), (28.5, 42.5), (53.0, 66.0)],
            "ghost": (0.0, 100.0),
        },
        {
            "y": ys[5],
            "title": "6. MISSED REF. BGC",
            "sub": "Assembly 5: < 10% span or domain collapse",
            "badge": "Missed (< 10%)",
            "border": "#ef4444",
            "color": "#dc2626",
            "segments": [(12.0, 15.5), (55.0, 58.0)],
            "ghost": (0.0, 100.0),
        },
    ]

    for t in tracks:
        y = t["y"]
        card = FancyBboxPatch(
            (0.015, y - card_h / 2.0),
            0.733,
            card_h,
            boxstyle="round,pad=0.0,rounding_size=0.012",
            facecolor="#1e293b",
            edgecolor=t["border"],
            linewidth=1.15,
            alpha=0.92,
            zorder=2,
        )
        ax.add_patch(card)

        # Left text labels
        ax.text(0.028, y + 0.022, t["title"], ha="left", va="center", fontsize=9.3, fontweight="bold", color="#f8fafc", zorder=4)
        ax.text(0.028, y - 0.007, t["sub"], ha="left", va="center", fontsize=7.8, color="#cbd5e1", zorder=4)
        ax.text(0.028, y - 0.032, f"State: {t['badge']}", ha="left", va="center", fontsize=7.5, fontweight="bold", color=t["border"], zorder=4)

        # Unrecovered reference background outline (ghost span)
        if t["ghost"] is not None:
            gx0, gx1 = pct_to_x(t["ghost"][0]), pct_to_x(t["ghost"][1])
            draw_bar(
                ax,
                gx0,
                gx1,
                y,
                bar_h,
                facecolor="#0f172a",
                edgecolor="#475569",
                alpha=0.65,
                linestyle="--",
                linewidth=0.9,
                zorder=3,
            )

        # Dotted bridge connectors between split fragments
        segs = t["segments"]
        if len(segs) > 1:
            for idx in range(len(segs) - 1):
                bx0 = pct_to_x(segs[idx][1])
                bx1 = pct_to_x(segs[idx + 1][0])
                ax.plot([bx0, bx1], [y, y], color=t["border"], linestyle=":", linewidth=1.3, alpha=0.85, zorder=3)

        # Recovered contig segments
        for s0, s1 in segs:
            sx0, sx1 = pct_to_x(s0), pct_to_x(s1)
            draw_bar(
                ax,
                sx0,
                sx1,
                y,
                bar_h,
                facecolor=t["color"],
                edgecolor="#f8fafc" if t["title"].startswith("1.") else "none",
                alpha=0.96,
                linewidth=0.8,
                zorder=4,
            )

    # Right panel: scaffolding upgrade pathways (3 arrows)
    panel = FancyBboxPatch(
        (0.760, y_bottom_track),
        0.225,
        y_top_track - y_bottom_track,
        boxstyle="round,pad=0.0,rounding_size=0.012",
        facecolor="#1e293b",
        edgecolor="#334155",
        linewidth=1.1,
        alpha=0.88,
        zorder=2,
    )
    ax.add_patch(panel)
    ax.text(
        0.8725,
        0.818,
        "Scaffolding Upgrade Targets",
        ha="center",
        va="center",
        fontsize=9.6,
        fontweight="bold",
        color="#f8fafc",
        zorder=4,
    )

    def draw_upgrade_arrow(x: float, y_start: float, y_end: float, color: str) -> None:
        arr = FancyArrowPatch(
            (x, y_start),
            (x, y_end),
            arrowstyle="Simple,tail_width=3.2,head_width=9.5,head_length=8.5",
            facecolor=color,
            edgecolor="#0f172a",
            linewidth=0.7,
            zorder=5,
        )
        ax.add_patch(arr)

    # Lane 1 (x = 0.780, Cyan): Assembly 2 (Track 3: Multi-Contig Full) -> Assembly 1 (Track 2: Single-Contig Full)
    x_p1 = 0.780
    draw_upgrade_arrow(x_p1, ys[2], ys[1], "#38bdf8")
    ax.text(
        x_p1 + 0.011,
        (ys[2] + ys[1]) / 2.0,
        "Gap Bridging\n(Multi to 1 Contig)",
        ha="left",
        va="center",
        fontsize=7.3,
        fontweight="bold",
        color="#7dd3fc",
        zorder=5,
    )

    # Lane 2 (x = 0.868, Single Unbroken Amber Arrow): Regime B Defragmentation (Tracks 5 & 4 Partial -> Track 2 Full 1-Contig)
    x_p2 = 0.868
    draw_upgrade_arrow(x_p2, ys[4], ys[1], "#f59e0b")
    # Small horizontal feed ticks from Track 5 and Track 4 into the Regime B arrow
    ax.plot([x_p2 - 0.012, x_p2], [ys[4], ys[4]], color="#f59e0b", linewidth=2.0, zorder=4)
    ax.plot([x_p2 - 0.012, x_p2], [ys[3], ys[3]], color="#f59e0b", linewidth=2.0, zorder=4)
    ax.text(
        x_p2 + 0.011,
        0.395,
        "Regime B:\nDefragmentation\n(Partial to 1 Contig)",
        ha="left",
        va="center",
        fontsize=7.3,
        fontweight="bold",
        color="#fbbf24",
        zorder=5,
    )

    # Lane 3 (x = 0.964, Single Unbroken Rose Arrow): Regime A BGC Rescue (Track 6 Missed -> Track 4 Partial)
    x_p3 = 0.964
    draw_upgrade_arrow(x_p3, ys[5], ys[3], "#f43f5e")
    ax.text(
        x_p3 - 0.011,
        0.215,
        "Regime A:\nBGC Rescue\n(Missed to Partial)",
        ha="right",
        va="center",
        fontsize=7.3,
        fontweight="bold",
        color="#fda4af",
        zorder=5,
    )

    # Bottom takeaway caption
    ax.text(
        0.50,
        0.042,
        "GSA Ceiling defines the maximum achievable tier given sequencing depth; Chapter 8 scaffolders aim to shift MEGAHIT assemblies upward from Tracks 3–6 into Track 2.",
        ha="center",
        va="center",
        fontsize=8.5,
        style="italic",
        color="#94a3b8",
    )

    fig.tight_layout(pad=0.3)
    fig.savefig(output_path, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"[OK] Saved BGC state schematic -> {output_path}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--output",
        default="results/bgc_reports/ref_state_improvement/all_ecosystems/figures/fig0_bgc_state_upgrade_schema.png",
    )
    args = ap.parse_args()
    render_schema(Path(args.output))


if __name__ == "__main__":
    main()
