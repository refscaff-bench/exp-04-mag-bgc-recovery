#!/usr/bin/env python3
"""Generate critical-point regime and physical length-scale plots for BGC recovery."""

from __future__ import annotations

import argparse
import os
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

try:
    from scipy.optimize import curve_fit
    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False

BGC_TYPES: List[str] = ["hybrid", "PKS", "NRPS", "terpene", "RiPP", "other"]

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
    "axes.titlesize": 13,
    "axes.labelsize": 11.5,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.facecolor": "#181a20",
})


def _logistic(x: np.ndarray, upper: float, k: float, x0: float) -> np.ndarray:
    """3-parameter logistic curve on log10(norm_auNGA)."""
    z = np.clip(-k * (x - x0), -60.0, 60.0)
    return upper / (1.0 + np.exp(z))


def fit_sigmoid_thresholds(
    log_x: np.ndarray, y: np.ndarray
) -> Tuple[float, float, float, Optional[float], Optional[float]]:
    """Fit logistic response curve and return (upper, k, x0, ec50_norm_aunga, ec80_norm_aunga)."""
    if HAS_SCIPY and len(log_x) >= 6:
        popt, _ = curve_fit(
            _logistic,
            log_x,
            y,
            p0=[0.95, 2.2, -3.0],
            bounds=([0.50, 0.2, -6.0], [1.00, 15.0, 0.0]),
            maxfev=10000,
        )
        upper, k, x0 = float(popt[0]), float(popt[1]), float(popt[2])
    else:
        # Pure-NumPy grid search fallback
        best_err = float("inf")
        upper, k, x0 = 0.95, 2.0, -3.0
        for u_cand in np.linspace(0.75, 1.0, 6):
            for k_cand in np.linspace(0.8, 6.0, 27):
                for x0_cand in np.linspace(-4.5, -1.5, 61):
                    pred = _logistic(log_x, u_cand, k_cand, x0_cand)
                    err = float(np.mean((y - pred) ** 2))
                    if err < best_err:
                        best_err = err
                        upper, k, x0 = float(u_cand), float(k_cand), float(x0_cand)

    def _inv_target(target: float) -> Optional[float]:
        if target >= upper or k <= 0:
            return None
        x_val = x0 - (1.0 / k) * np.log((upper / target) - 1.0)
        return float(10.0 ** x_val)

    return upper, k, x0, _inv_target(0.50), _inv_target(0.80)


def plot_contiguity_regime(paired_df: pd.DataFrame, out_path: str) -> Dict[str, float]:
    """Generate the contiguity inflection (EC50/EC80) regime plot."""
    df = paired_df[
        (paired_df["ref_bgcs"] > 0)
        & paired_df["norm_aunga"].notna()
        & paired_df["recovery_rate"].notna()
    ].copy()

    df["norm_aunga_clipped"] = df["norm_aunga"].clip(lower=1e-6)
    df["log_aunga"] = np.log10(df["norm_aunga_clipped"])

    upper, k, x0, ec50, ec80 = fit_sigmoid_thresholds(
        df["log_aunga"].values, df["recovery_rate"].values
    )

    fig, ax = plt.subplots(figsize=(11.5, 6.8))

    # Shaded operating regimes
    collapsed_bound = 5e-4
    preserved_bound = 3e-3
    ax.axvspan(5e-7, collapsed_bound, color="#ff7675", alpha=0.10, label="Collapsed Regime (< 5e-4)")
    ax.axvspan(collapsed_bound, preserved_bound, color="#fdcb6e", alpha=0.10, label="Critical Transition Zone")
    ax.axvspan(preserved_bound, 1.0, color="#00cec9", alpha=0.10, label="Preserved Regime (≥ 3e-3)")

    # Scatter by ecosystem
    palette = {"marine": "#38bdf8", "plant_associated": "#f59e0b"}
    labels_map = {"marine": "CAMI2 Marine", "plant_associated": "CAMI2 Plant-Associated"}
    for ds, sub in df.groupby("dataset"):
        ax.scatter(
            sub["norm_aunga_clipped"],
            sub["recovery_rate"],
            s=28 + sub["ref_bgcs"] * 3.2,
            color=palette.get(ds, "#a29bfe"),
            alpha=0.82,
            edgecolors="#181a20",
            linewidths=0.45,
            label=f"{labels_map.get(ds, ds)} (n={len(sub)})",
            zorder=4,
        )

    # Log-binned median + IQR ribbon
    bins = np.logspace(-6, -0.5, 13)
    df["bin"] = pd.cut(df["norm_aunga_clipped"], bins=bins)
    binned = (
        df.groupby("bin", observed=True)
        .agg(
            x_med=("norm_aunga_clipped", "median"),
            y_med=("recovery_rate", "median"),
            y_q25=("recovery_rate", lambda s: np.percentile(s, 25)),
            y_q75=("recovery_rate", lambda s: np.percentile(s, 75)),
            n=("recovery_rate", "count"),
        )
        .reset_index()
    )
    binned = binned[binned["n"] >= 3]
    if not binned.empty:
        ax.fill_between(
            binned["x_med"], binned["y_q25"], binned["y_q75"],
            color="#a29bfe", alpha=0.22, zorder=3, label="Binned IQR (25th–75th pct)"
        )
        ax.plot(
            binned["x_med"], binned["y_med"],
            "o-", color="#a29bfe", linewidth=1.8, markersize=4.5, zorder=5, label="Binned Median Trend"
        )

    # Fitted sigmoid curve
    xs_log = np.linspace(-6.0, -0.3, 300)
    ys_fit = _logistic(xs_log, upper, k, x0)
    ax.plot(
        10.0 ** xs_log, ys_fit, "--", color="#ffffff", linewidth=2.0, zorder=6,
        label=f"Logistic Fit (Upper={upper:.2f}, Slope={k:.2f})"
    )

    # Critical threshold vertical markers
    if ec50 is not None:
        ax.axvline(ec50, color="#fdcb6e", linestyle=":", linewidth=1.6, zorder=6)
        ax.text(
            ec50 * 1.15, 0.52, f"50% Inflection (EC50)\nauNGA_norm = {ec50:.2e}",
            color="#fdcb6e", fontsize=9.5, fontweight="bold"
        )
    if ec80 is not None:
        ax.axvline(ec80, color="#00cec9", linestyle=":", linewidth=1.6, zorder=6)
        ax.text(
            ec80 * 1.15, 0.82, f"80% Optimal Target (EC80)\nauNGA_norm = {ec80:.2e}",
            color="#00cec9", fontsize=9.5, fontweight="bold"
        )

    # Annotate reference example organisms
    anchors = {
        "Moorea_producens_JHB_genomic": ("M. producens JHB\n(45 BGCs, 7% rec.)", (12, 10)),
        "446462.PRJNA19705": ("446462.PRJNA19705\n(30 BGCs, 0% rec.)", (-110, 14)),
        "Haliangium_ochraceum_DSM_14365_genomic": ("H. ochraceum\n(28 BGCs, 36% rec.)", (10, -18)),
        "1214242.PRJNA171216": ("1214242.PRJNA171216\n(40 BGCs, 88% rec.)", (-125, -18)),
    }
    for org_id, (label_txt, offset) in anchors.items():
        match = df[df["organism"] == org_id]
        if not match.empty:
            r = match.iloc[0]
            ax.annotate(
                label_txt,
                xy=(r["norm_aunga_clipped"], r["recovery_rate"]),
                xytext=offset,
                textcoords="offset points",
                fontsize=8.5,
                color="#f1f5f9",
                arrowprops=dict(arrowstyle="->", color="#94a3b8", lw=0.9),
                zorder=7,
            )

    ax.set_xscale("log")
    ax.set_xlim(5e-7, 1.0)
    ax.set_ylim(-0.04, 1.06)
    ax.set_xlabel("Normalized Contiguity: auNGA_norm = auNGA(MAG) / auNGA(Ref)  [log10 scale]")
    ax.set_ylabel("Reference BGC Recovery Rate (Full + Partial)")
    ax.set_title(
        f"Assembly contiguity thresholds for reference BGC recovery (n = {len(df)} BGC-bearing genomes)"
    )
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(loc="upper left", fontsize=8.5, framealpha=0.35, ncol=2)

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved figure -> {out_path}")

    # Compute regime statistics for console summary
    c_sub = df[df["norm_aunga"] < collapsed_bound]
    t_sub = df[(df["norm_aunga"] >= collapsed_bound) & (df["norm_aunga"] < preserved_bound)]
    p_sub = df[df["norm_aunga"] >= preserved_bound]

    return {
        "n_bgc_bearing": float(len(df)),
        "ec50": ec50 if ec50 is not None else float("nan"),
        "ec80": ec80 if ec80 is not None else float("nan"),
        "collapsed_n": float(len(c_sub)),
        "collapsed_med_rec": float(c_sub["recovery_rate"].median()) if not c_sub.empty else float("nan"),
        "transition_n": float(len(t_sub)),
        "transition_med_rec": float(t_sub["recovery_rate"].median()) if not t_sub.empty else float("nan"),
        "preserved_n": float(len(p_sub)),
        "preserved_med_rec": float(p_sub["recovery_rate"].median()) if not p_sub.empty else float("nan"),
    }


def plot_physical_scale_and_class_attrition(
    merged_df: pd.DataFrame, paired_df: pd.DataFrame, out_path: str
) -> None:
    """Two-panel mechanistic figure: BGC class vulnerability + NGA50-to-BGC-length ratio."""
    df_ref = merged_df[merged_df["assembly_type"] == "reference"].copy()
    df_mag = merged_df[merged_df["assembly_type"] == "megahit_mag"].copy()

    class_rows = []
    for cls in BGC_TYPES:
        ref_col = f"# BGCs ({cls})"
        full_col = f"# full ref. BGCs ({cls})"
        part_col = f"# partial ref. BGCs ({cls})"
        miss_col = f"# missed ref. BGCs ({cls})"
        len_col = f"Mean BGC length in bp ({cls})"

        if ref_col not in df_ref.columns or miss_col not in df_mag.columns:
            continue

        total_ref = float(df_ref[ref_col].fillna(0).sum())
        if total_ref <= 0:
            continue

        total_full = float(df_mag[full_col].fillna(0).sum()) if full_col in df_mag.columns else 0.0
        total_part = float(df_mag[part_col].fillna(0).sum()) if part_col in df_mag.columns else 0.0
        total_miss = float(df_mag[miss_col].fillna(0).sum())

        valid_lens = df_ref.loc[df_ref[ref_col] > 0, len_col].dropna() if len_col in df_ref.columns else pd.Series(dtype=float)
        mean_kb = float(valid_lens.mean() / 1000.0) if not valid_lens.empty else 0.0

        class_rows.append({
            "cls": cls.upper() if cls not in ("terpene", "hybrid", "other") else cls.capitalize(),
            "total": int(total_ref),
            "full_pct": 100.0 * total_full / total_ref,
            "part_pct": 100.0 * total_part / total_ref,
            "miss_pct": 100.0 * total_miss / total_ref,
            "mean_kb": mean_kb,
        })

    cls_df = pd.DataFrame(class_rows).sort_values("mean_kb", ascending=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.0))

    # Panel A: BGC fate by biosynthetic class ordered by mean cluster length
    y_labels = [f"{r['cls']}\n(n={r['total']}, ~{r['mean_kb']:.1f} kb)" for _, r in cls_df.iterrows()]
    ax1.barh(y_labels, cls_df["full_pct"], color="#00cec9", edgecolor="#181a20", label="Full Recovery")
    ax1.barh(
        y_labels, cls_df["part_pct"], left=cls_df["full_pct"],
        color="#fdcb6e", edgecolor="#181a20", label="Partial (Fragmented)"
    )
    ax1.barh(
        y_labels, cls_df["miss_pct"], left=cls_df["full_pct"] + cls_df["part_pct"],
        color="#ff7675", edgecolor="#181a20", label="Missed BGC"
    )
    ax1.set_xlim(0, 100)
    ax1.set_xlabel("Percentage of Reference BGCs (%)")
    ax1.set_title("A. BGC Class Attrition Ordered by Mean Cluster Span")
    ax1.legend(loc="lower right", fontsize=9, framealpha=0.35)
    ax1.grid(axis="x", linestyle="--", alpha=0.35)

    # Panel B: Physical Ratio (NGA50 / Mean Reference BGC Length) vs Recovery Rate
    phys = paired_df[
        (paired_df["ref_bgcs"] > 0)
        & paired_df["quast_nga50"].notna()
        & paired_df["ref_mean_bgc_len"].notna()
        & (paired_df["ref_mean_bgc_len"] > 0)
        & paired_df["recovery_rate"].notna()
    ].copy()

    phys["nga50_to_bgc_ratio"] = (phys["quast_nga50"] / phys["ref_mean_bgc_len"]).clip(lower=1e-3)

    for ds, sub in phys.groupby("dataset"):
        color = "#38bdf8" if ds == "marine" else "#f59e0b"
        lbl = "Marine" if ds == "marine" else "Plant-Associated"
        ax2.scatter(
            sub["nga50_to_bgc_ratio"],
            sub["recovery_rate"],
            s=36,
            color=color,
            alpha=0.80,
            edgecolors="#181a20",
            linewidths=0.4,
            label=lbl,
        )

    ax2.axvline(0.5, color="#fdcb6e", linestyle="--", linewidth=1.4, label="NGA50 = 0.5× Mean BGC Span")
    ax2.axvline(1.0, color="#00cec9", linestyle=":", linewidth=1.5, label="NGA50 = 1.0× Mean BGC Span")
    ax2.set_xscale("log")
    ax2.set_xlabel("Physical Scale Ratio: MAG NGA50 / Mean Ref. BGC Span  [log10]")
    ax2.set_ylabel("Reference BGC Recovery Rate")
    ax2.set_title("B. Physical Contig-to-Cluster Length Bottleneck")
    ax2.legend(loc="upper left", fontsize=9, framealpha=0.35)
    ax2.grid(True, linestyle="--", alpha=0.35)

    plt.tight_layout()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved figure -> {out_path}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate critical regime and length-scale BGC plots.")
    parser.add_argument(
        "--report-dir", default="results/bgc_reports/all_ecosystems",
        help="Report directory containing summary_tables/ (default: results/bgc_reports/all_ecosystems)",
    )
    args = parser.parse_args()

    summary_dir = os.path.join(args.report_dir, "summary_tables")
    figures_dir = os.path.join(args.report_dir, "figures")

    paired_csv = os.path.join(summary_dir, "paired_structural_and_bgc_metrics.csv")
    merged_csv = os.path.join(summary_dir, "merged_bgc_quast_reports.csv")

    paired_df = pd.read_csv(paired_csv)
    merged_df = pd.read_csv(merged_csv)

    regime_plot = os.path.join(figures_dir, "aunga_recovery_regime.png")
    mech_plot = os.path.join(figures_dir, "physical_scale_and_class_attrition.png")

    stats = plot_contiguity_regime(paired_df, regime_plot)
    plot_physical_scale_and_class_attrition(merged_df, paired_df, mech_plot)

    print("\n" + "=" * 78)
    print("CONTIGUITY REGIME & OPTIMAL RECOVERY THRESHOLD SUMMARY")
    print("=" * 78)
    print(f"BGC-Bearing Hard Mode Genomes (Ref BGCs > 0) : {int(stats['n_bgc_bearing'])}")
    print(f"50% Recovery Inflection Target (EC50)        : auNGA_norm = {stats['ec50']:.2e}")
    print(f"80% Optimal Recovery Target (EC80)           : auNGA_norm = {stats['ec80']:.2e}")
    print("-" * 78)
    print(f"Collapsed Regime  (auNGA_norm < 5.0e-4)      : n={int(stats['collapsed_n']):>3} | Median Recovery = {stats['collapsed_med_rec']:.2f}")
    print(f"Transition Zone   (5.0e-4 <= norm < 3.0e-3)  : n={int(stats['transition_n']):>3} | Median Recovery = {stats['transition_med_rec']:.2f}")
    print(f"Preserved Regime  (auNGA_norm >= 3.0e-3)     : n={int(stats['preserved_n']):>3} | Median Recovery = {stats['preserved_med_rec']:.2f}")
    print("=" * 78)


if __name__ == "__main__":
    main()

