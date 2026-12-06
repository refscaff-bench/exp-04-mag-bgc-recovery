#!/usr/bin/env python3
"""
Generate a standalone quantitative report and HTML dashboard for Chapter 7.6 -> Chapter 8
scaffolding target selection (improvement_priority_score >= 7.5 and genome_fraction_mag >= 30.0%).
"""

from __future__ import annotations

import argparse
import base64
import datetime
from pathlib import Path
from typing import Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


PALETTE = {
    "navy": "#0f172a",
    "slate": "#334155",
    "muted": "#64748b",
    "light_bg": "#f8fafc",
    "border": "#cbd5e1",
    "blue": "#2563eb",
    "cyan": "#0891b2",
    "teal": "#0d9488",
    "emerald": "#059669",
    "amber": "#d97706",
    "rose": "#e11d48",
    "purple": "#7c3aed",
}


def set_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 11.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 10.0,
            "axes.labelweight": "bold",
            "axes.edgecolor": "#cbd5e1",
            "axes.linewidth": 0.9,
            "xtick.labelsize": 8.8,
            "ytick.labelsize": 8.8,
            "legend.fontsize": 8.5,
            "figure.facecolor": "white",
            "axes.facecolor": "#f8fafc",
        }
    )


def _compact_name(name: str, max_len: int = 26) -> str:
    clean = str(name).replace("_genomic", "")
    return clean[: max_len - 1] + "…" if len(clean) > max_len else clean


def plot_fig1_funnel_and_stratification(
    df_all: pd.DataFrame, df_staged: pd.DataFrame, out_path: Path
) -> None:
    """Figure 1: Two-panel filtering funnel and staged cohort stratification."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.8, 6.2), dpi=300)
    fig.patch.set_facecolor("white")

    # --- Panel A: Cohort Filtering Funnel ---
    n_total = len(df_all)
    df_non_inv = df_all[df_all["norm_auNGA_mag"] <= df_all["norm_auNGA_gsa"]]
    n_non_inv = len(df_non_inv)
    df_score = df_non_inv[df_non_inv["improvement_priority_score"] >= 7.5]
    n_score = len(df_score)
    n_staged = len(df_staged)

    stages = [
        ("1. Total Evaluated Benchmark Trios\n(297 Marine + 13 Plant-Associated)", n_total, "#334155", "Baseline 3-way cohort"),
        ("2. Non-Inverted Contiguity Gate\n(norm_auNGA_mag ≤ norm_auNGA_gsa)", n_non_inv, "#0284c7", "-18 cross-strain consensus outliers"),
        ("3. BGC Priority Score Gate\n(improvement_priority_score ≥ 7.5)", n_score, "#0d9488", "-151 low-deficit organisms (< 7.5)"),
        ("4. Actionable MAG Substrate Gate\n(genome_fraction_mag ≥ 30.0%)", n_staged, "#059669", "-33 binning-limited bins (< 30% GF)"),
    ]

    y_pos = np.arange(len(stages))[::-1]
    ax1.set_xlim(0, n_total * 1.48)
    ax1.set_ylim(-0.6, len(stages) - 0.35)
    ax1.grid(axis="x", linestyle="--", alpha=0.45, color="#cbd5e1", zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    for idx, (label, val, col, note) in enumerate(stages):
        y = y_pos[idx]
        pct = 100.0 * val / n_total
        ax1.barh(y, val, height=0.54, color=col, edgecolor="none", alpha=0.92, zorder=3)
        ax1.text(
            val + 6,
            y + 0.09,
            f"n = {val} ({pct:.1f}%)",
            va="center",
            ha="left",
            fontsize=9.4,
            fontweight="bold",
            color="#0f172a",
            zorder=4,
        )
        ax1.text(
            val + 6,
            y - 0.14,
            note,
            va="center",
            ha="left",
            fontsize=7.9,
            style="italic",
            color="#475569",
            zorder=4,
        )

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([s[0] for s in stages], fontsize=8.6, fontweight="bold", color="#1e293b")
    ax1.set_xlabel("Number of Benchmark Organism Trios")
    ax1.set_title("A. Three-Gate Scaffolding Target Filtering Funnel", pad=12, loc="left")

    # --- Panel B: Staged Cohort Composition (100% Stacked Horizontal Bars) ---
    reg_order = [
        ("Regime_B_Defragmentation", "Regime B (ΔF1C ≥ 5)", "#2563eb"),
        ("Combined_Moderate", "Combined Moderate", "#64748b"),
        ("Dual_Regime_A_and_B", "Dual A+B", "#059669"),
        ("Regime_A_Rescue", "Regime A", "#e11d48"),
    ]
    comp_order = [
        ("High_Completeness (>=75%)", "High (≥75% MAG GF)", "#0d9488"),
        ("Moderate_Completeness (50-75%)", "Moderate\n(50-75%)", "#f59e0b"),
        ("Partial_Completeness (30-50%)", "Partial\n(30-50%)", "#f97316"),
    ]
    slice_order = [
        ("Core_High_Signal", "Core High-Signal (Score ≥ 15)", "#7c3aed"),
        ("Extended_Tier", "Extended Tier (7.5 to 14.9)", "#94a3b8"),
    ]
    eco_order = [
        ("marine", "CAMI2 Marine", "#0284c7"),
        ("plant_associated", "Plant-Assoc", "#16a34a"),
    ]

    groups = [
        ("Scaffolding\nRegime", "scaffolding_regime", reg_order),
        ("MAG Substrate\nCompleteness", "bin_completeness_band", comp_order),
        ("Benchmark\nSlice", "benchmark_slice", slice_order),
        ("Source\nEcosystem", "dataset", eco_order),
    ]

    gy = np.arange(len(groups))[::-1]
    ax2.set_xlim(0, 100)
    ax2.set_ylim(-0.6, len(groups) - 0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    for g_idx, (g_title, col_name, items) in enumerate(groups):
        y = gy[g_idx]
        left = 0.0
        counts = df_staged[col_name].value_counts().to_dict()
        for key, short_lbl, color in items:
            cnt = int(counts.get(key, 0))
            width = 100.0 * cnt / n_staged
            if width <= 0:
                continue
            ax2.barh(y, width, left=left, height=0.52, color=color, edgecolor="white", linewidth=1.2, zorder=3)
            if width >= 18.0:
                ax2.text(
                    left + width / 2.0,
                    y,
                    f"{short_lbl}\n({cnt} | {width:.1f}%)",
                    ha="center",
                    va="center",
                    fontsize=7.5,
                    fontweight="bold",
                    color="white",
                    zorder=4,
                )
            elif width >= 11.0:
                ax2.text(
                    left + width / 2.0,
                    y,
                    f"{short_lbl}\n{cnt} ({width:.1f}%)",
                    ha="center",
                    va="center",
                    fontsize=6.9,
                    fontweight="bold",
                    color="white",
                    zorder=4,
                )
            elif width >= 5.5:
                ax2.text(
                    left + width / 2.0,
                    y,
                    f"{cnt}",
                    ha="center",
                    va="center",
                    fontsize=7.6,
                    fontweight="bold",
                    color="white",
                    zorder=4,
                )
            left += width

    ax2.set_yticks(gy)
    ax2.set_yticklabels([g[0] for g in groups], fontsize=9.0, fontweight="bold", color="#1e293b")
    ax2.set_xlabel("Percentage of Staged Cohort (n = 108 Organisms)")
    ax2.set_title("B. Cohort stratification of staged Chapter 8 targets", pad=12, loc="left")

    fig.subplots_adjust(wspace=0.34)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig2_decision_space(df_all: pd.DataFrame, out_path: Path) -> None:
    """Figure 2: 2D Target Selection Decision Space (MAG Genome Fraction vs. Priority Score)."""
    fig, ax = plt.subplots(figsize=(13.6, 7.6), dpi=300)
    fig.patch.set_facecolor("white")

    is_inv = df_all["norm_auNGA_mag"] > df_all["norm_auNGA_gsa"]
    is_core = (~is_inv) & (df_all["improvement_priority_score"] >= 15.0) & (df_all["genome_fraction_mag"] >= 30.0)
    is_ext = (~is_inv) & (df_all["improvement_priority_score"] >= 7.5) & (df_all["improvement_priority_score"] < 15.0) & (df_all["genome_fraction_mag"] >= 30.0)
    is_trap = (~is_inv) & (df_all["improvement_priority_score"] >= 7.5) & (df_all["genome_fraction_mag"] < 30.0)
    is_low = (~is_inv) & (df_all["improvement_priority_score"] < 7.5)

    # Shaded decision zones
    ax.axvspan(30.0, 102.0, ymin=0.0, ymax=1.0, color="#ecfdf5", alpha=0.45, zorder=0)
    ax.axvspan(-2.0, 30.0, ymin=0.0, ymax=1.0, color="#fef2f2", alpha=0.45, zorder=0)

    # Gate lines
    ax.axvline(30.0, color="#dc2626", linestyle="--", linewidth=1.4, zorder=2)
    ax.axhline(7.5, color="#0f172a", linestyle="--", linewidth=1.3, zorder=2)
    ax.axhline(15.0, color="#7c3aed", linestyle=":", linewidth=1.2, zorder=2)

    # Scatter layers
    ax.scatter(
        df_all.loc[is_low, "genome_fraction_mag"],
        df_all.loc[is_low, "improvement_priority_score"],
        s=28,
        color="#94a3b8",
        alpha=0.55,
        label=f"Excluded: Low Priority Score < 7.5 (n = {is_low.sum()})",
        zorder=3,
    )
    ax.scatter(
        df_all.loc[is_inv, "genome_fraction_mag"],
        df_all.loc[is_inv, "improvement_priority_score"],
        s=42,
        marker="^",
        color="#7c3aed",
        alpha=0.75,
        label=f"Excluded: Cross-Strain Consensus Outliers (n = {is_inv.sum()})",
        zorder=3,
    )
    ax.scatter(
        df_all.loc[is_trap, "genome_fraction_mag"],
        df_all.loc[is_trap, "improvement_priority_score"],
        s=58,
        marker="X",
        color="#e11d48",
        edgecolor="white",
        linewidth=0.5,
        alpha=0.90,
        label=f"Excluded: Binning-limited bins [MAG GF < 30%] (n = {is_trap.sum()})",
        zorder=4,
    )
    ax.scatter(
        df_all.loc[is_ext, "genome_fraction_mag"],
        df_all.loc[is_ext, "improvement_priority_score"],
        s=54,
        color="#0284c7",
        edgecolor="white",
        linewidth=0.5,
        alpha=0.88,
        label=f"Staged: Extended Tier [7.5 ≤ Score < 15, GF ≥ 30%] (n = {is_ext.sum()})",
        zorder=5,
    )
    ax.scatter(
        df_all.loc[is_core, "genome_fraction_mag"],
        df_all.loc[is_core, "improvement_priority_score"],
        s=82,
        color="#059669",
        edgecolor="#0f172a",
        linewidth=0.65,
        alpha=0.95,
        label=f"Staged: Core High-Signal [Score ≥ 15, GF ≥ 30%] (n = {is_core.sum()})",
        zorder=6,
    )

    # Zone banners
    ax.text(
        14.0,
        93.5,
        "EXCLUDED ZONE\nBinning-limited bins\n(MAG GF < 30%)",
        ha="center",
        va="top",
        fontsize=8.6,
        fontweight="bold",
        color="#be123c",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#ffe4e6", edgecolor="#fda4af", alpha=0.92),
    )
    ax.text(
        66.0,
        93.5,
        "STAGED CHAPTER 8 BENCHMARK ZONE (n = 108)\nActionable Substrate (MAG GF ≥ 30%) & High BGC Gain (Score ≥ 7.5)",
        ha="center",
        va="top",
        fontsize=8.8,
        fontweight="bold",
        color="#065f46",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#d1fae5", edgecolor="#6ee7b7", alpha=0.92),
    )

    # Manual label coordinates to avoid point overlap
    callouts = [
        ("Moorea_producens_JHB_genomic", "Moorea producens JHB\n(Score=90.5, ΔM=40, GF=56.3%)", (56.34, 90.5), (36.5, 81.5), "#065f46"),
        ("Haliangium_ochraceum_DSM_14365_genomic", "Haliangium ochraceum\n(Score=75.0, ΔF1C=26, ΔM=18)", (83.81, 75.0), (39.5, 71.0), "#065f46"),
        ("1214242.PRJNA171216", "1214242.PRJNA171216\n(Score=62.5, ΔF1C=35, GF=89.1%)", (89.14, 62.5), (61.5, 53.5), "#065f46"),
        ("Hahella_chejuensis_KCTC_2396_genomic", "Hahella chejuensis (Score=35.5)", (97.40, 35.5), (68.0, 42.5), "#065f46"),
        ("Pseudoalteromonas_luteoviolacea_strain_S4054_genomic", "P. luteoviolacea S4054\n(Score=29.0, ΔM=13, GF=42.3%)", (42.26, 29.0), (32.5, 43.5), "#065f46"),
        ("446462.PRJNA19705", "446462.PRJNA19705 (TRAP)\nScore=56.0, MAG GF=13.5%", (13.52, 56.0), (2.0, 65.5), "#be123c"),
        ("700508.PRJNA177066", "700508.PRJNA177066 (TRAP)\nScore=28.0, MAG GF=8.4%", (8.41, 28.0), (1.5, 41.5), "#be123c"),
        ("Micromonospora_krabiensis_strain_DSM_45344_genomic", "M. krabiensis (TRAP)\nScore=24.0, MAG GF=5.9%", (5.95, 24.0), (12.8, 30.5), "#be123c"),
    ]

    for _, text, xy, xytext, col in callouts:
        ax.annotate(
            text,
            xy=xy,
            xytext=xytext,
            fontsize=7.6,
            fontweight="bold",
            color=col,
            arrowprops=dict(arrowstyle="->", color=col, lw=0.95, shrinkA=0, shrinkB=4),
            zorder=7,
        )

    ax.set_xlim(-2.0, 102.0)
    ax.set_ylim(-2.5, 98.5)
    ax.grid(True, linestyle="--", alpha=0.4, color="#cbd5e1", zorder=1)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlabel("MEGAHIT MAG Genome Fraction (% of Ground Truth Reference Recovered)")
    ax.set_ylabel("BGC Improvement Priority Score (2.0·ΔM + 1.5·ΔF_single + 1.0·ΔF_multi)")
    ax.set_title("Two-Dimensional Target Selection Space Across All 310 Hard Mode Trios", pad=12, loc="left")
    ax.legend(loc="upper right", bbox_to_anchor=(0.995, 0.83), framealpha=0.96, edgecolor="#cbd5e1")

    fig.tight_layout(pad=1.2)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig3_staged_cohort_landscape(df_staged: pd.DataFrame, out_path: Path) -> None:
    """Figure 3: Substrate Completeness (GSA vs. MAG) and Contig Fragmentation vs. BGC Gain."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.2, 6.4), dpi=300)
    fig.patch.set_facecolor("white")

    regimes = [
        ("Dual_Regime_A_and_B", "Dual A+B\n(n=17)", "#059669"),
        ("Regime_B_Defragmentation", "Regime B\n(n=43)", "#2563eb"),
        ("Regime_A_Rescue", "Regime A\n(n=15)", "#e11d48"),
        ("Combined_Moderate", "Combined\n(n=33)", "#64748b"),
    ]

    # --- Panel A: GSA vs. MAG Genome Fraction by Regime ---
    x_pos = np.arange(len(regimes))
    gsa_data = [df_staged[df_staged["scaffolding_regime"] == r[0]]["genome_fraction_gsa_pct"].values for r in regimes]
    mag_data = [df_staged[df_staged["scaffolding_regime"] == r[0]]["genome_fraction_mag_pct"].values for r in regimes]

    bp_gsa = ax1.boxplot(
        gsa_data,
        positions=x_pos - 0.17,
        widths=0.28,
        patch_artist=True,
        showfliers=False,
        zorder=3,
    )
    bp_mag = ax1.boxplot(
        mag_data,
        positions=x_pos + 0.17,
        widths=0.28,
        patch_artist=True,
        showfliers=False,
        zorder=3,
    )

    for patch in bp_gsa["boxes"]:
        patch.set_facecolor("#cbd5e1")
        patch.set_edgecolor("#334155")
        patch.set_alpha(0.85)
    for median in bp_gsa["medians"]:
        median.set_color("#0f172a")
        median.set_linewidth(1.8)

    for patch, (_, _, col) in zip(bp_mag["boxes"], regimes):
        patch.set_facecolor(col)
        patch.set_edgecolor("#0f172a")
        patch.set_alpha(0.85)
    for median in bp_mag["medians"]:
        median.set_color("white")
        median.set_linewidth(1.8)

    # Overlay individual MAG points with jitter
    rng = np.random.default_rng(42)
    for idx, (r_key, _, col) in enumerate(regimes):
        vals = df_staged[df_staged["scaffolding_regime"] == r_key]["genome_fraction_mag_pct"].values
        jitter = rng.uniform(-0.07, 0.07, size=len(vals))
        ax1.scatter(np.repeat(x_pos[idx] + 0.17, len(vals)) + jitter, vals, s=22, color="#0f172a", alpha=0.55, zorder=4)

    ax1.axhline(30.0, color="#dc2626", linestyle="--", linewidth=1.2, label="Minimum MAG GF Gate (30.0%)")
    ax1.scatter([], [], marker="s", s=80, color="#cbd5e1", edgecolor="#334155", label="GSA Ceiling Genome Fraction (%)")
    ax1.scatter([], [], marker="s", s=80, color="#2563eb", edgecolor="#0f172a", label="MEGAHIT MAG Genome Fraction (%)")

    ax1.set_xticks(x_pos)
    ax1.set_xticklabels([r[1] for r in regimes], fontweight="bold")
    ax1.set_ylim(22, 105)
    ax1.grid(axis="y", linestyle="--", alpha=0.45, color="#cbd5e1", zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.set_ylabel("Aligned Genome Fraction (% of Ground Truth)")
    ax1.set_title("A. Sequencing Ceiling (GSA) vs. Binned Substrate (MAG)", pad=12, loc="left")
    ax1.legend(loc="lower left", framealpha=0.95)

    # --- Panel B: MEGAHIT Contig Count vs. Total Recoverable BGC Gain ---
    df_staged = df_staged.copy()
    df_staged["total_recoverable_bgcs"] = df_staged["diff_missed_rescuable"] + df_staged["diff_full_single"]

    for r_key, r_lbl, col in regimes:
        sub = df_staged[df_staged["scaffolding_regime"] == r_key]
        ax2.scatter(
            sub["mag_contigs"],
            sub["total_recoverable_bgcs"],
            s=sub["gt_ref_bgcs"] * 5.2 + 24,
            color=col,
            edgecolor="white",
            linewidth=0.6,
            alpha=0.88,
            label=r_lbl.replace("\n", " "),
            zorder=4,
        )

    ax2.set_xscale("log")
    ax2.grid(True, which="both", linestyle="--", alpha=0.4, color="#cbd5e1", zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.set_xlabel("Input MEGAHIT MAG Contig Count (log10 scale, Scaffolding Fragmentation)")
    ax2.set_ylabel("Total Recoverable BGC Headroom (ΔM + ΔF_single)")
    ax2.set_title("B. Input Contig Fragmentation vs. Recoverable BGC Headroom", pad=12, loc="left")
    ax2.legend(loc="upper left", framealpha=0.95, title="Regime (Point size = GT BGCs)")

    fig.tight_layout(pad=1.6)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig4_top_staged_vs_excluded_traps(
    df_all: pd.DataFrame, df_staged: pd.DataFrame, out_path: Path
) -> None:
    """Figure 4: Top 20 Staged Candidates vs. Top 12 Excluded Binning-limited bins."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.8, 7.8), dpi=300)
    fig.patch.set_facecolor("white")

    # --- Panel A: Top 20 Staged Targets ---
    top20 = df_staged.head(20).iloc[::-1].reset_index(drop=True)
    y1 = np.arange(len(top20))

    ax1.barh(y1, top20["diff_missed_rescuable"], height=0.62, color="#e11d48", label="Regime A: Rescuable Missed (ΔM)", zorder=3)
    ax1.barh(
        y1,
        top20["diff_full_single"],
        left=top20["diff_missed_rescuable"],
        height=0.62,
        color="#2563eb",
        label="Regime B: Single-Contig Deficit (ΔF_single)",
        zorder=3,
    )

    max_x1 = (top20["diff_missed_rescuable"] + top20["diff_full_single"]).max()
    ax1.set_xlim(0, max_x1 * 1.46)
    for idx, r in top20.iterrows():
        tot = int(r["diff_missed_rescuable"] + r["diff_full_single"])
        ax1.text(
            tot + 0.7,
            idx,
            f"Score={r['improvement_priority_score']:.1f} | GF={r['genome_fraction_mag_pct']:.0f}%",
            va="center",
            ha="left",
            fontsize=7.3,
            fontweight="bold",
            color="#1e293b",
        )

    short_names1 = [_compact_name(n, 26) for n in top20["bin_id"]]
    ax1.set_yticks(y1)
    ax1.set_yticklabels(short_names1, fontsize=7.9, fontweight="bold")
    ax1.grid(axis="x", linestyle="--", alpha=0.45, color="#cbd5e1", zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.set_xlabel("Recoverable Reference BGCs (ΔM + ΔF_single)")
    ax1.set_title("A. Top 20 Staged Scaffolding Targets (MAG GF ≥ 30%)", pad=12, loc="left")
    ax1.legend(loc="lower right", framealpha=0.95)

    # --- Panel B: Top 12 Excluded Binning-limited bins ---
    df_non_inv = df_all[df_all["norm_auNGA_mag"] <= df_all["norm_auNGA_gsa"]]
    traps = (
        df_non_inv[(df_non_inv["improvement_priority_score"] >= 7.5) & (df_non_inv["genome_fraction_mag"] < 30.0)]
        .sort_values(by="improvement_priority_score", ascending=False)
        .head(12)
        .iloc[::-1]
        .reset_index(drop=True)
    )
    y2 = np.arange(len(traps))

    ax2.barh(y2 + 0.16, traps["genome_fraction_gsa"], height=0.30, color="#94a3b8", label="GSA Ceiling Genome Fraction (%)", zorder=3)
    ax2.barh(y2 - 0.16, traps["genome_fraction_mag"], height=0.30, color="#e11d48", label="MEGAHIT MAG Genome Fraction (%)", zorder=3)
    ax2.axvline(30.0, color="#0f172a", linestyle="--", linewidth=1.2, label="30% Minimum Substrate Cutoff", zorder=4)

    ax2.set_xlim(0, 148)
    for idx, r in traps.iterrows():
        ax2.text(
            max(r["genome_fraction_gsa"], r["genome_fraction_mag"]) + 1.8,
            idx,
            f"MAG={r['genome_fraction_mag']:.1f}% (ΔM={int(r['diff_missed_rescuable'])})",
            va="center",
            ha="left",
            fontsize=7.3,
            fontweight="bold",
            color="#be123c",
        )

    short_names2 = [_compact_name(n, 26) for n in traps["organism"]]
    ax2.set_yticks(y2)
    ax2.set_yticklabels(short_names2, fontsize=7.9, fontweight="bold")
    ax2.grid(axis="x", linestyle="--", alpha=0.45, color="#cbd5e1", zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.set_xlabel("Genome Fraction (% of Reference Chromosome)")
    ax2.set_title("B. Top 12 Excluded Binning-limited bins (MAG GF < 30%)", pad=12, loc="left")
    ax2.legend(loc="lower right", framealpha=0.95)

    fig.subplots_adjust(wspace=0.48)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def img_to_b64(img_path: Path) -> str:
    return base64.b64encode(img_path.read_bytes()).decode("ascii")


def build_html_report(
    out_html: Path,
    funnel_df: pd.DataFrame,
    strat_df: pd.DataFrame,
    core_df: pd.DataFrame,
    traps_df: pd.DataFrame,
    figures: Dict[str, Path],
) -> None:
    ts = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    fig_blocks = []
    captions = {
        "fig1": ("Figure 1: Three-gate target filtering funnel and cohort stratification",
                 "Attrition from 310 Hard Mode trios down to 108 coverage-validated scaffolding targets (left), and breakdown by regime, substrate completeness, benchmark slice, and ecosystem (right)."),
        "fig2": ("Figure 2: Two-dimensional target selection space (MAG genome fraction vs. priority score)",
                 "Joint distribution across all 310 trios separating the 108 staged Chapter 8 targets (46 Core + 62 Extended) from 33 binning-limited bins (<30% MAG GF), 151 low-deficit genomes, and 18 cross-strain outliers."),
        "fig3": ("Figure 3: Sequencing ceiling vs. binned substrate and contig fragmentation",
                 "Comparison of GSA vs. MEGAHIT genome fraction across regimes (left) and input MEGAHIT contig fragmentation versus total recoverable BGC headroom (right)."),
        "fig4": ("Figure 4: Top 20 staged scaffolding targets vs. top 12 excluded binning-limited bins",
                 "Decomposed Regime A (ΔM) and Regime B (ΔF_single) gains for top staged targets (left) contrasted against low MAG genome fractions (<30%) in excluded traps (right)."),
    }

    for key in ("fig1", "fig2", "fig3", "fig4"):
        title, desc = captions[key]
        b64 = img_to_b64(figures[key])
        fig_blocks.append(
            f"""
            <div class="card">
              <h3>{title}</h3>
              <p class="caption">{desc}</p>
              <img src="data:image/png;base64,{b64}" alt="{title}" />
            </div>
            """
        )

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <title>Chapter 7.7: Scaffolding target selection and dataset audit</title>
  <style>
    body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; background: #f1f5f9; color: #0f172a; margin: 0; padding: 24px; }}
    .container {{ max-width: 1380px; margin: 0 auto; }}
    .header {{ background: linear-gradient(135deg, #0f172a, #1e293b); color: #f8fafc; padding: 28px 32px; border-radius: 12px; margin-bottom: 24px; }}
    .header h1 {{ margin: 0 0 8px 0; font-size: 24px; }}
    .header p {{ margin: 0; color: #cbd5e1; font-size: 14px; }}
    .kpi-grid {{ display: grid; grid-template-columns: repeat(5, 1fr); gap: 14px; margin-bottom: 24px; }}
    .kpi {{ background: white; border-radius: 10px; padding: 16px 18px; border: 1px solid #cbd5e1; }}
    .kpi .val {{ font-size: 24px; font-weight: 800; color: #059669; }}
    .kpi .lbl {{ font-size: 12px; font-weight: 600; color: #475569; margin-top: 4px; }}
    .card {{ background: white; border-radius: 12px; padding: 22px 26px; border: 1px solid #cbd5e1; margin-bottom: 22px; }}
    .card h2, .card h3 {{ margin-top: 0; color: #0f172a; }}
    .caption {{ color: #475569; font-size: 13px; margin-bottom: 14px; }}
    img {{ width: 100%; height: auto; border-radius: 8px; border: 1px solid #e2e8f0; }}
    table {{ width: 100%; border-collapse: collapse; font-size: 12.5px; }}
    th, td {{ padding: 8px 10px; border-bottom: 1px solid #e2e8f0; text-align: left; }}
    th {{ background: #f8fafc; font-weight: 700; color: #1e293b; }}
    tr:hover {{ background: #f8fafc; }}
  </style>
</head>
<body>
  <div class="container">
    <div class="header">
      <h1>Chapter 7.7: Scaffolding target selection and dataset statistics</h1>
      <p>Generated {ts} | Source: <code>data/scaffolding_ready/scaffolding_targets_manifest.csv</code> | Rule: <code>Score ≥ 7.5 & MAG GF ≥ 30.0%</code></p>
    </div>

    <div class="kpi-grid">
      <div class="kpi"><div class="val">108 / 310</div><div class="lbl">Staged Trios (101 Marine, 7 Plant-Assoc)</div></div>
      <div class="kpi"><div class="val">46 / 62</div><div class="lbl">Core High-Signal (≥15) / Extended Tier</div></div>
      <div class="kpi"><div class="val">76.07%</div><div class="lbl">Median MEGAHIT MAG Genome Fraction</div></div>
      <div class="kpi"><div class="val">441 / 601</div><div class="lbl">Rescuable Missed (ΔM) / Single-Contig (ΔF1C)</div></div>
      <div class="kpi"><div class="val">33 Excluded</div><div class="lbl">Binning-limited bins Filtered (GF < 30%)</div></div>
    </div>

    {''.join(fig_blocks)}

    <div class="card">
      <h2>Table 1: Three-gate cohort filtering funnel</h2>
      {funnel_df.to_html(index=False, border=0)}
    </div>

    <div class="card">
      <h2>Table 2: Cohort stratification of staged targets (n = 108)</h2>
      {strat_df.to_html(index=False, border=0)}
    </div>

    <div class="card">
      <h2>Table 3: Core high-signal scaffolding targets (Score ≥ 15.0, n = 46)</h2>
      {core_df.to_html(index=False, border=0)}
    </div>

    <div class="card">
      <h2>Table 4: Audit of excluded binning-limited bins (Score ≥ 7.5, MAG GF < 30%, n = 33)</h2>
      {traps_df.to_html(index=False, border=0)}
    </div>
  </div>
</body>
</html>
"""
    out_html.write_text(html, encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate Chapter 7.7 scaffolding target selection report.")
    ap.add_argument(
        "--all-deltas-csv",
        default="results/bgc_reports/ref_state_improvement/all_ecosystems/summary_tables/all_organisms_ref_state_deltas.csv",
    )
    ap.add_argument(
        "--manifest-csv",
        default="data/scaffolding_ready/scaffolding_targets_manifest.csv",
    )
    ap.add_argument(
        "--output-dir",
        default="results/bgc_reports/scaffolding_target_selection",
    )
    args = ap.parse_args()

    set_style()
    out_dir = Path(args.output_dir)
    fig_dir = out_dir / "figures"
    tbl_dir = out_dir / "summary_tables"
    fig_dir.mkdir(parents=True, exist_ok=True)
    tbl_dir.mkdir(parents=True, exist_ok=True)

    df_all = pd.read_csv(args.all_deltas_csv)
    df_staged = pd.read_csv(args.manifest_csv)

    # Build summary tables
    df_non_inv = df_all[df_all["norm_auNGA_mag"] <= df_all["norm_auNGA_gsa"]]
    df_score = df_non_inv[df_non_inv["improvement_priority_score"] >= 7.5]
    df_traps = (
        df_score[df_score["genome_fraction_mag"] < 30.0]
        .sort_values(by="improvement_priority_score", ascending=False)
        .copy()
    )

    funnel_rows = [
        {"Stage": "1. Total Evaluated Hard Mode Trios", "Rule": "All matched Marine + Plant-Associated trios", "Remaining": len(df_all), "Excluded": 0, "Share_of_Cohort_Pct": 100.0},
        {"Stage": "2. Non-Inverted Contiguity Gate", "Rule": "norm_auNGA_mag <= norm_auNGA_gsa", "Remaining": len(df_non_inv), "Excluded": len(df_all) - len(df_non_inv), "Share_of_Cohort_Pct": round(100.0 * len(df_non_inv) / len(df_all), 2)},
        {"Stage": "3. BGC Priority Score Gate", "Rule": "improvement_priority_score >= 7.5", "Remaining": len(df_score), "Excluded": len(df_non_inv) - len(df_score), "Share_of_Cohort_Pct": round(100.0 * len(df_score) / len(df_all), 2)},
        {"Stage": "4. Actionable MAG Substrate Gate", "Rule": "genome_fraction_mag >= 30.0%", "Remaining": len(df_staged), "Excluded": len(df_score) - len(df_staged), "Share_of_Cohort_Pct": round(100.0 * len(df_staged) / len(df_all), 2)},
    ]
    funnel_df = pd.DataFrame(funnel_rows)
    funnel_df.to_csv(tbl_dir / "cohort_filtering_funnel.csv", index=False)

    strat_rows = []
    for axis_name, col in [
        ("Ecosystem", "dataset"),
        ("Benchmark Slice", "benchmark_slice"),
        ("Scaffolding Regime", "scaffolding_regime"),
        ("MAG Substrate Completeness", "bin_completeness_band"),
    ]:
        for val, grp in df_staged.groupby(col, sort=False):
            strat_rows.append(
                {
                    "Dimension": axis_name,
                    "Category": val,
                    "Organisms": len(grp),
                    "Share_Pct": round(100.0 * len(grp) / len(df_staged), 2),
                    "GT_Ref_BGCs": int(grp["gt_ref_bgcs"].sum()),
                    "Sum_Delta_Missed": int(grp["diff_missed_rescuable"].sum()),
                    "Sum_Delta_Full_1C": int(grp["diff_full_single"].sum()),
                    "Median_MAG_GF_Pct": round(float(grp["genome_fraction_mag_pct"].median()), 2),
                    "Median_MAG_Contigs": int(grp["mag_contigs"].median()),
                }
            )
    strat_df = pd.DataFrame(strat_rows)
    strat_df.to_csv(tbl_dir / "staged_cohort_stratification.csv", index=False)

    core_cols = [
        "priority_rank", "dataset", "bin_id", "scaffolding_regime",
        "improvement_priority_score", "gt_ref_bgcs", "diff_full_single",
        "diff_missed_rescuable", "genome_fraction_gsa_pct",
        "genome_fraction_mag_pct", "mag_contigs",
    ]
    core_df = df_staged[df_staged["benchmark_slice"] == "Core_High_Signal"][core_cols].copy()
    core_df.to_csv(tbl_dir / "staged_targets_top46_core.csv", index=False)

    trap_cols = [
        "dataset", "organism", "improvement_priority_score", "gt_ref_bgcs",
        "diff_full_single", "diff_missed_rescuable",
        "genome_fraction_gsa", "genome_fraction_mag",
    ]
    traps_out = df_traps[trap_cols].copy()
    traps_out.to_csv(tbl_dir / "excluded_binning_traps.csv", index=False)

    # Render figures
    figures = {
        "fig1": fig_dir / "fig1_selection_funnel_and_stratification.png",
        "fig2": fig_dir / "fig2_selection_decision_space.png",
        "fig3": fig_dir / "fig3_staged_cohort_landscape.png",
        "fig4": fig_dir / "fig4_top_staged_vs_excluded_traps.png",
    }
    plot_fig1_funnel_and_stratification(df_all, df_staged, figures["fig1"])
    plot_fig2_decision_space(df_all, figures["fig2"])
    plot_fig3_staged_cohort_landscape(df_staged, figures["fig3"])
    plot_fig4_top_staged_vs_excluded_traps(df_all, df_staged, figures["fig4"])

    html_path = out_dir / "scaffolding_target_selection_report.html"
    build_html_report(html_path, funnel_df, strat_df, core_df, traps_out, figures)

    print("=" * 84)
    print("SCAFFOLDING TARGET SELECTION & DATASET AUDIT REPORT COMPLETE")
    print("=" * 84)
    for k, p in figures.items():
        print(f"  [FIG]  {p}")
    for csv_f in sorted(tbl_dir.glob("*.csv")):
        print(f"  [CSV]  {csv_f}")
    print(f"  [HTML] {html_path}")
    print("=" * 84)


if __name__ == "__main__":
    main()
