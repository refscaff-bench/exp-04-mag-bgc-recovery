#!/usr/bin/env python3
"""Generate figures for BGC integrity and assembly fragmentation metrics."""

from __future__ import annotations

import os
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

BGC_TYPES: List[str] = ["PKS", "NRPS", "RiPP", "terpene", "hybrid", "other"]

plt.rcParams.update({
    "figure.facecolor": "#181a20",
    "axes.facecolor": "#23262f",
    "axes.edgecolor": "#3a3f4b",
    "axes.labelcolor": "#e0e0e0",
    "text.color": "#e0e0e0",
    "xtick.color": "#b0b0b0",
    "ytick.color": "#b0b0b0",
    "grid.color": "#2e323c",
    "grid.alpha": 0.6,
    "font.family": "sans-serif",
    "font.size": 11,
    "axes.titlesize": 14,
    "axes.labelsize": 12,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.facecolor": "#181a20",
})


def _clean_labels(series: pd.Series) -> pd.Series:
    return series.str.replace("_genomic", "", regex=False).str.replace("_", " ", regex=False)


def _save(fig: plt.Figure, name: str, figures_dir: str) -> str:
    path = os.path.join(figures_dir, name)
    fig.savefig(path)
    plt.close(fig)
    print(f"  Saved figure -> {path}")
    return path


def plot_bgc_count_distribution(df_ref: pd.DataFrame, figures_dir: str) -> str:
    fig, ax = plt.subplots(figsize=(10, 6))
    vals = df_ref["# BGCs"].dropna()
    ax.hist(vals, bins=30, color="#00d4aa", edgecolor="#181a20", linewidth=0.6)
    ax.set_title(f"Distribution of BGC Counts Across {len(df_ref)} Reference Genomes")
    ax.set_xlabel("# BGCs")
    ax.set_ylabel("Number of Organisms")
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    return _save(fig, "bgc_count_distribution_prefilter.png", figures_dir)


def plot_top20_bgc_count(df_ref: pd.DataFrame, figures_dir: str) -> str:
    top = df_ref.nlargest(20, "# BGCs")[["organism", "# BGCs"]].sort_values("# BGCs")
    if top.empty:
        return ""
    fig, ax = plt.subplots(figsize=(12, 8))
    norm = Normalize(vmin=top["# BGCs"].min(), vmax=top["# BGCs"].max())
    cmap = plt.cm.plasma
    ax.barh(_clean_labels(top["organism"]), top["# BGCs"], color=cmap(norm(top["# BGCs"].values)),
            edgecolor="#181a20", linewidth=0.4)
    ax.set_title("Top 20 Organisms by BGC Count (Ground Truth Reference)")
    ax.set_xlabel("# BGCs")
    sm = ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    fig.colorbar(sm, ax=ax, label="# BGCs")
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    return _save(fig, "top20_bgc_count_prefilter.png", figures_dir)


def plot_bgc_type_breakdown(df_ref: pd.DataFrame, figures_dir: str) -> str:
    top15 = df_ref.nlargest(15, "# BGCs").copy()
    if top15.empty:
        return ""
    type_cols = {t: f"# BGCs ({t})" for t in BGC_TYPES if f"# BGCs ({t})" in top15.columns}
    for col in type_cols.values():
        top15[col] = top15[col].fillna(0)

    top15 = top15.iloc[::-1]
    labels = _clean_labels(top15["organism"]).values

    fig, ax = plt.subplots(figsize=(14, 8))
    colours = ["#e74c3c", "#3498db", "#2ecc71", "#f39c12", "#9b59b6", "#95a5a6"]
    bottom = np.zeros(len(top15))
    for idx, (typ, col) in enumerate(type_cols.items()):
        vals = top15[col].values.astype(float)
        ax.barh(labels, vals, left=bottom, label=typ,
                color=colours[idx % len(colours)], edgecolor="#181a20", linewidth=0.3)
        bottom += vals

    ax.set_title("Biosynthetic class breakdown: top 15 reference organisms")
    ax.set_xlabel("# BGCs")
    ax.legend(title="BGC Class", loc="lower right", framealpha=0.3)
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    return _save(fig, "bgc_type_breakdown_prefilter.png", figures_dir)


def plot_ref_vs_mag_scatter(df: pd.DataFrame, figures_dir: str) -> str:
    df_ref = df[df["assembly_type"] == "reference"][["dataset", "organism", "# BGCs"]]
    df_mag = df[df["assembly_type"] == "megahit_mag"][["dataset", "organism", "# BGCs"]]
    merged = df_ref.merge(df_mag, on=["dataset", "organism"], suffixes=("_ref", "_mag")).dropna()
    if merged.empty:
        return ""

    deviation = np.abs(merged["# BGCs_ref"] - merged["# BGCs_mag"])
    fig, ax = plt.subplots(figsize=(9, 9))
    sc = ax.scatter(
        merged["# BGCs_ref"], merged["# BGCs_mag"],
        c=deviation, cmap="magma_r", s=40, alpha=0.85, edgecolors="#181a20", linewidths=0.3
    )
    max_val = max(merged["# BGCs_ref"].max(), merged["# BGCs_mag"].max()) + 1
    ax.plot([0, max_val], [0, max_val], "--", color="#ffffff", alpha=0.4, linewidth=1)
    ax.set_xlim(-0.5, max_val)
    ax.set_ylim(-0.5, max_val)
    ax.set_xlabel("Reference # BGCs")
    ax.set_ylabel("MEGAHIT MAG # BGCs")
    ax.set_title("Reference vs. MAG predicted BGC counts (fragmentation inflation)")
    fig.colorbar(sc, ax=ax, label="Absolute Count Deviation")
    ax.set_aspect("equal")
    ax.grid(True, linestyle="--", alpha=0.3)
    return _save(fig, "ref_vs_mag_bgc_scatter.png", figures_dir)


def plot_recovery_rate_distribution(df_mag: pd.DataFrame, figures_dir: str) -> str:
    col = "Ref. BGC recovery rate"
    if col not in df_mag.columns:
        return ""
    vals = df_mag[col].dropna()
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.hist(vals, bins=25, color="#ff6f61", edgecolor="#181a20", linewidth=0.6)
    ax.set_title("Reference BGC Recovery Rate Distribution (MEGAHIT MAGs)")
    ax.set_xlabel("Ref. BGC Recovery Rate")
    ax.set_ylabel("Number of Organisms")
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    return _save(fig, "recovery_rate_distribution.png", figures_dir)


def plot_missed_bgcs_distribution(df_mag: pd.DataFrame, figures_dir: str) -> str:
    vals = df_mag["# missed ref. BGCs"].dropna()
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.hist(vals, bins=25, color="#6c5ce7", edgecolor="#181a20", linewidth=0.6)
    ax.set_title("Distribution of Missed Reference BGCs (MEGAHIT MAGs)")
    ax.set_xlabel("# Missed Ref. BGCs")
    ax.set_ylabel("Number of Organisms")
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    return _save(fig, "missed_bgcs_distribution.png", figures_dir)


def plot_top30_missed_bgcs(df_mag: pd.DataFrame, figures_dir: str) -> str:
    col = "# missed ref. BGCs"
    top = df_mag.nlargest(30, col)[["organism", col]].sort_values(col)
    if top.empty:
        return ""
    fig, ax = plt.subplots(figsize=(12, 10))
    norm = Normalize(vmin=top[col].min(), vmax=top[col].max())
    cmap = plt.cm.Reds
    ax.barh(_clean_labels(top["organism"]), top[col], color=cmap(norm(top[col].values)),
            edgecolor="#181a20", linewidth=0.4)
    ax.set_title("Top 30 Organisms by Missed Reference BGCs (MEGAHIT MAG)")
    ax.set_xlabel("# Missed Ref. BGCs")
    sm = ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    fig.colorbar(sm, ax=ax, label="# Missed Ref. BGCs")
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    return _save(fig, "top30_missed_bgcs.png", figures_dir)


def plot_bgc_vs_missed_correlation(df: pd.DataFrame, figures_dir: str) -> str:
    df_ref = df[df["assembly_type"] == "reference"][["dataset", "organism", "# BGCs"]]
    df_mag = df[df["assembly_type"] == "megahit_mag"][["dataset", "organism", "# missed ref. BGCs"]]
    merged = df_ref.merge(df_mag, on=["dataset", "organism"]).dropna()
    if merged.empty:
        return ""

    x = merged["# BGCs"].values.astype(float)
    y = merged["# missed ref. BGCs"].values.astype(float)
    fig, ax = plt.subplots(figsize=(10, 7))
    ax.scatter(x, y, color="#00cec9", s=35, alpha=0.75, edgecolors="#181a20", linewidths=0.3)

    if len(x) > 1 and np.std(x) > 0:
        coeffs = np.polyfit(x, y, 1)
        xs = np.linspace(x.min(), x.max(), 200)
        ax.plot(xs, np.poly1d(coeffs)(xs), "--", color="#fdcb6e", linewidth=1.5,
                label=f"Linear Fit: y = {coeffs[0]:.2f}x + {coeffs[1]:.2f}")
        ax.legend(framealpha=0.3)

    ax.set_xlabel("Reference # BGCs")
    ax.set_ylabel("MAG # Missed Ref. BGCs")
    ax.set_title("Reference BGC Richness vs. Missed BGCs in Fragmented MAGs")
    ax.grid(True, linestyle="--", alpha=0.3)
    return _save(fig, "bgc_vs_missed_correlation.png", figures_dir)


def plot_fragmentation_vs_bgc_recovery(df_mag: pd.DataFrame, figures_dir: str) -> str:
    """Plot contig fragmentation and normalized auNGA against BGC recovery rate."""
    if "quast_contigs" not in df_mag.columns or "Ref. BGC recovery rate" not in df_mag.columns:
        return ""
    sub = df_mag[["quast_contigs", "Ref. BGC recovery rate", "norm_aunga"]].dropna()
    if sub.empty:
        return ""

    fig, ax = plt.subplots(figsize=(10, 7))
    sc = ax.scatter(
        sub["quast_contigs"],
        sub["Ref. BGC recovery rate"],
        c=np.log10(sub["norm_aunga"].clip(lower=1e-6)),
        cmap="viridis",
        s=42,
        alpha=0.85,
        edgecolors="#181a20",
        linewidths=0.3,
    )
    ax.set_xscale("log")
    ax.set_xlabel("MAG Contig Count (log10 scale)")
    ax.set_ylabel("Ref. BGC Recovery Rate")
    ax.set_title("Structural Fragmentation vs. Biosynthetic Recovery Rate")
    fig.colorbar(sc, ax=ax, label="log10(Normalized auNGA)")
    ax.grid(True, linestyle="--", alpha=0.3)
    return _save(fig, "fragmentation_vs_bgc_recovery.png", figures_dir)


def generate_prefilter_plots(df: pd.DataFrame, figures_dir: str) -> Dict[str, str]:
    print("[STEP 2] Generating cohort-wide pre-filter visualizations ...")
    df_ref = df[df["assembly_type"] == "reference"].copy()
    df_mag = df[df["assembly_type"] == "megahit_mag"].copy()

    return {
        "bgc_count_dist": plot_bgc_count_distribution(df_ref, figures_dir),
        "top20_bgc": plot_top20_bgc_count(df_ref, figures_dir),
        "bgc_type": plot_bgc_type_breakdown(df_ref, figures_dir),
        "ref_vs_mag": plot_ref_vs_mag_scatter(df, figures_dir),
        "recovery_rate": plot_recovery_rate_distribution(df_mag, figures_dir),
        "missed_dist": plot_missed_bgcs_distribution(df_mag, figures_dir),
        "top30_missed": plot_top30_missed_bgcs(df_mag, figures_dir),
        "bgc_vs_missed": plot_bgc_vs_missed_correlation(df, figures_dir),
        "frag_vs_recovery": plot_fragmentation_vs_bgc_recovery(df_mag, figures_dir),
    }


def plot_interesting_missed_bgcs(df_filtered: pd.DataFrame, figures_dir: str, threshold: int) -> str:
    df_mag = df_filtered[df_filtered["assembly_type"] == "megahit_mag"].copy()
    col = "# missed ref. BGCs"
    if df_mag.empty:
        return ""
    df_mag = df_mag.sort_values(col, ascending=True)

    fig, ax = plt.subplots(figsize=(12, max(5, len(df_mag) * 0.42)))
    vmin, vmax = df_mag[col].min(), df_mag[col].max()
    norm = Normalize(vmin=vmin, vmax=vmax if vmax > vmin else vmin + 1)
    ax.barh(_clean_labels(df_mag["organism"]), df_mag[col], color=plt.cm.inferno(norm(df_mag[col].values)),
            edgecolor="#181a20", linewidth=0.4)
    ax.set_title(f"Candidate organisms: missed ref. BGCs (≥ {threshold})")
    ax.set_xlabel("# Missed Ref. BGCs")
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    return _save(fig, "interesting_pairs_missed_bgcs.png", figures_dir)


def plot_interesting_recovery_rate(df_filtered: pd.DataFrame, figures_dir: str) -> str:
    df_mag = df_filtered[df_filtered["assembly_type"] == "megahit_mag"].copy()
    col = "Ref. BGC recovery rate"
    if df_mag.empty or col not in df_mag.columns:
        return ""
    df_mag = df_mag.sort_values(col, ascending=True)

    fig, ax = plt.subplots(figsize=(12, max(5, len(df_mag) * 0.42)))
    norm = Normalize(vmin=0.0, vmax=1.0)
    ax.barh(_clean_labels(df_mag["organism"]), df_mag[col],
            color=plt.cm.RdYlGn(norm(df_mag[col].fillna(0).values)),
            edgecolor="#181a20", linewidth=0.4)
    ax.set_title("Candidate organisms: BGC recovery rate")
    ax.set_xlabel("Ref. BGC Recovery Rate")
    ax.set_xlim(0, 1.05)
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    return _save(fig, "interesting_pairs_recovery_rate.png", figures_dir)


def plot_summary_statistics_table(
    df: pd.DataFrame, df_filtered: pd.DataFrame, figures_dir: str, threshold: int
) -> str:
    df_ref = df[df["assembly_type"] == "reference"]
    df_mag_filt = df_filtered[df_filtered["assembly_type"] == "megahit_mag"]
    df_ref_filt = df_filtered[df_filtered["assembly_type"] == "reference"]

    total_organisms = df_ref["organism"].nunique()
    total_bgcs = int(df_ref["# BGCs"].sum()) if not df_ref.empty else 0
    avg_bgcs = df_ref["# BGCs"].mean() if not df_ref.empty else 0.0
    median_bgcs = df_ref["# BGCs"].median() if not df_ref.empty else 0.0
    n_pass = df_mag_filt["organism"].nunique()
    total_missed = int(df_mag_filt["# missed ref. BGCs"].sum()) if not df_mag_filt.empty else 0
    cand_ref = int(df_ref_filt["# BGCs"].sum()) if not df_ref_filt.empty else 0

    stats: List[Tuple[str, str]] = [
        ("Total organism pairs evaluated", f"{total_organisms:,}"),
        ("Total ground truth BGCs detected", f"{total_bgcs:,}"),
        ("Average BGCs per reference genome", f"{avg_bgcs:.2f}"),
        ("Median BGCs per reference genome", f"{median_bgcs:.2f}"),
        (f"Candidate organisms (Missed BGCs ≥ {threshold})", f"{n_pass:,}"),
        ("Missed BGCs across candidates", f"{total_missed:,} / {cand_ref:,}"),
    ]

    fig, ax = plt.subplots(figsize=(8.5, 3.6))
    ax.axis("off")
    table = ax.table(
        cellText=[[s[0], s[1]] for s in stats],
        colLabels=["Benchmark Metric", "Value"],
        loc="center",
        cellLoc="left",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(11)
    table.scale(1.2, 1.6)

    for j in range(2):
        cell = table[0, j]
        cell.set_facecolor("#6c5ce7")
        cell.set_text_props(color="white", fontweight="bold")

    for i in range(1, len(stats) + 1):
        for j in range(2):
            cell = table[i, j]
            cell.set_facecolor("#23262f" if i % 2 == 0 else "#2d3040")
            cell.set_text_props(color="#e0e0e0")
            cell.set_edgecolor("#3a3f4b")

    ax.set_title("Global BGC Benchmark Summary", fontsize=14, pad=20, color="#e0e0e0")
    return _save(fig, "summary_statistics_table.png", figures_dir)


def generate_postfilter_plots(
    df: pd.DataFrame, df_filtered: pd.DataFrame, figures_dir: str, threshold: int
) -> Dict[str, str]:
    print("[STEP 4] Generating post-filter candidate visualizations ...")
    return {
        "int_missed": plot_interesting_missed_bgcs(df_filtered, figures_dir, threshold),
        "int_recovery": plot_interesting_recovery_rate(df_filtered, figures_dir),
        "summary_table": plot_summary_statistics_table(df, df_filtered, figures_dir, threshold),
    }
