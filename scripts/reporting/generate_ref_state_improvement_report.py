#!/usr/bin/env python3
"""
Isolated Reference-State Improvement Opportunity Report Generator.

Ignores raw '# BGCs' counts and analyzes the exact Ground-Truth-projected
BGC-QUAST reference states between GSA (sequencing ceiling) and MEGAHIT:
  1. # full ref. BGCs, single-contig
  2. # full ref. BGCs, multi-contig
  3. # partial ref. BGCs
  4. # missed ref. BGCs
Also extracts per-BGC-class deltas (NRPS, PKS, Terpene, RiPP, Other, etc.)
and ranks organisms by actionable recovery and contiguity-upgrade potential.
"""

from __future__ import annotations

import argparse
import base64
import glob
import html
import os
import re
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


EXCLUDED_CLASS_TAGS = {"complete", "incomplete"}
CLASS_PATTERNS = {
    "full_single": re.compile(r"^# full ref\. BGCs, single-contig \(([^,()]+)\)$"),
    "full_multi": re.compile(r"^# full ref\. BGCs, multi-contig \(([^,()]+)\)$"),
    "partial": re.compile(r"^# partial ref\. BGCs \(([^,()]+)\)$"),
    "missed": re.compile(r"^# missed ref\. BGCs \(([^,()]+)\)$"),
}


def safe_int(val: Any) -> int:
    try:
        f = float(val)
        return 0 if np.isnan(f) else int(round(f))
    except (ValueError, TypeError):
        return 0


def safe_float(val: Any) -> float:
    try:
        return float(val)
    except (ValueError, TypeError):
        return float("nan")


def discover_reports(root_dir: str) -> List[Tuple[str, str]]:
    direct = sorted(glob.glob(os.path.join(root_dir, "*", "report.tsv")))
    if direct:
        ds = os.path.basename(os.path.normpath(root_dir))
        return [(ds, p) for p in direct]
    nested = sorted(glob.glob(os.path.join(root_dir, "*", "*", "report.tsv")))
    if nested:
        return [(os.path.basename(os.path.dirname(os.path.dirname(p))), p) for p in nested]
    raise FileNotFoundError(f"No report.tsv files found under '{root_dir}'")


def parse_quast_contiguity(quast_tsv: str) -> Dict[str, float]:
    out = {
        "auNGA_gt": np.nan,
        "auNGA_gsa": np.nan,
        "auNGA_mag": np.nan,
        "norm_auNGA_gsa": np.nan,
        "norm_auNGA_mag": np.nan,
        "NGA50_gsa": np.nan,
        "NGA50_mag": np.nan,
        "genome_fraction_gsa": np.nan,
        "genome_fraction_mag": np.nan,
    }
    if not os.path.isfile(quast_tsv):
        return out

    with open(quast_tsv, "r", encoding="utf-8") as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip()]
    if len(lines) < 2:
        return out

    hdr = lines[0].split("\t")
    idx_gt = idx_gsa = idx_mag = None
    for idx in range(1, len(hdr)):
        if hdr[idx].endswith("_gsa"):
            idx_gsa = idx
        elif hdr[idx].endswith("_megahit_mag"):
            idx_mag = idx
        else:
            idx_gt = idx

    qmap = {l.split("\t")[0]: l.split("\t") for l in lines[1:]}
    if "auNGA" in qmap:
        au_gt = safe_float(qmap["auNGA"][idx_gt]) if idx_gt else np.nan
        au_gsa = safe_float(qmap["auNGA"][idx_gsa]) if idx_gsa else np.nan
        au_mag = safe_float(qmap["auNGA"][idx_mag]) if idx_mag else np.nan
        out["auNGA_gt"] = au_gt
        out["auNGA_gsa"] = au_gsa
        out["auNGA_mag"] = au_mag
        if au_gt and au_gt > 0:
            out["norm_auNGA_gsa"] = au_gsa / au_gt
            out["norm_auNGA_mag"] = au_mag / au_gt

    if "NGA50" in qmap:
        out["NGA50_gsa"] = safe_float(qmap["NGA50"][idx_gsa]) if idx_gsa else np.nan
        out["NGA50_mag"] = safe_float(qmap["NGA50"][idx_mag]) if idx_mag else np.nan

    if "Genome fraction (%)" in qmap:
        out["genome_fraction_gsa"] = safe_float(qmap["Genome fraction (%)"][idx_gsa]) if idx_gsa else np.nan
        out["genome_fraction_mag"] = safe_float(qmap["Genome fraction (%)"][idx_mag]) if idx_mag else np.nan

    return out


def parse_trio_ref_states(
    bgc_tsv: str, quast_tsv: str, dataset: str
) -> Tuple[Dict[str, Any], List[Dict[str, Any]]]:
    org = os.path.basename(os.path.dirname(bgc_tsv))
    with open(bgc_tsv, "r", encoding="utf-8") as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip()]

    headers = lines[0].split("\t")
    cols: List[Dict[str, str]] = [{} for _ in range(len(headers) - 1)]
    for line in lines:
        parts = line.split("\t")
        metric = parts[0]
        for i in range(len(cols)):
            cols[i][metric] = parts[i + 1] if i + 1 < len(parts) else ""

    gt_col = gsa_col = mag_col = None
    for c in cols:
        lbl = c.get("file_label", "")
        if lbl.endswith("_gsa"):
            gsa_col = c
        elif lbl.endswith("_megahit_mag"):
            mag_col = c
        else:
            gt_col = c

    assert gt_col and gsa_col and mag_col, f"Unexpected labels in {bgc_tsv}: {headers}"

    # Overall 4-state reference breakdown (strictly ignoring raw '# BGCs')
    gt_ref_total = (
        safe_int(gt_col.get("# full ref. BGCs", 0))
        + safe_int(gt_col.get("# partial ref. BGCs", 0))
        + safe_int(gt_col.get("# missed ref. BGCs", 0))
    )

    gsa_full_single = safe_int(gsa_col.get("# full ref. BGCs, single-contig", 0))
    gsa_full_multi = safe_int(gsa_col.get("# full ref. BGCs, multi-contig", 0))
    gsa_full_total = safe_int(gsa_col.get("# full ref. BGCs", 0))
    gsa_partial = safe_int(gsa_col.get("# partial ref. BGCs", 0))
    gsa_missed = safe_int(gsa_col.get("# missed ref. BGCs", 0))

    mag_full_single = safe_int(mag_col.get("# full ref. BGCs, single-contig", 0))
    mag_full_multi = safe_int(mag_col.get("# full ref. BGCs, multi-contig", 0))
    mag_full_total = safe_int(mag_col.get("# full ref. BGCs", 0))
    mag_partial = safe_int(mag_col.get("# partial ref. BGCs", 0))
    mag_missed = safe_int(mag_col.get("# missed ref. BGCs", 0))

    # Signed deltas (GSA minus MEGAHIT for recovered states; MEGAHIT minus GSA for missed)
    diff_full_single = gsa_full_single - mag_full_single
    diff_full_multi = gsa_full_multi - mag_full_multi
    diff_full_total = gsa_full_total - mag_full_total
    diff_partial = gsa_partial - mag_partial
    diff_missed_rescuable = mag_missed - gsa_missed

    # Actionable positive improvement potentials
    gain_full_single_potential = max(0, diff_full_single)
    gain_full_multi_potential = max(0, diff_full_multi)
    stitchable_mag_multi = max(0, mag_full_multi)
    rescue_from_missed_potential = max(0, diff_missed_rescuable)

    # Exact conservation identity check: diff_full_single + diff_full_multi + diff_partial == diff_missed_rescuable
    conservation_ok = (diff_full_single + diff_full_multi + diff_partial) == diff_missed_rescuable

    has_improvement_room = (
        (diff_full_single > 0)
        or (diff_full_multi > 0)
        or (diff_missed_rescuable > 0)
        or (mag_full_multi > 0)
    )

    priority_score = (
        2.0 * rescue_from_missed_potential
        + 1.5 * gain_full_single_potential
        + 1.0 * gain_full_multi_potential
        + 0.5 * stitchable_mag_multi
    )

    if rescue_from_missed_potential >= 5 or gain_full_single_potential >= 5:
        tier = "Tier 1: High Improvement Target"
    elif has_improvement_room:
        tier = "Tier 2: Moderate Improvement Target"
    else:
        tier = "Tier 0: At GSA Ceiling"

    q_metrics = parse_quast_contiguity(quast_tsv)

    org_row: Dict[str, Any] = {
        "dataset": dataset,
        "organism": org,
        "gt_ref_bgcs": gt_ref_total,
        "gsa_full_single": gsa_full_single,
        "mag_full_single": mag_full_single,
        "diff_full_single": diff_full_single,
        "gsa_full_multi": gsa_full_multi,
        "mag_full_multi": mag_full_multi,
        "diff_full_multi": diff_full_multi,
        "gsa_full_total": gsa_full_total,
        "mag_full_total": mag_full_total,
        "diff_full_total": diff_full_total,
        "gsa_partial": gsa_partial,
        "mag_partial": mag_partial,
        "diff_partial": diff_partial,
        "gsa_missed": gsa_missed,
        "mag_missed": mag_missed,
        "diff_missed_rescuable": diff_missed_rescuable,
        "gain_full_single_potential": gain_full_single_potential,
        "gain_full_multi_potential": gain_full_multi_potential,
        "stitchable_mag_multi": stitchable_mag_multi,
        "rescue_from_missed_potential": rescue_from_missed_potential,
        "has_improvement_room": has_improvement_room,
        "improvement_priority_score": round(priority_score, 2),
        "improvement_tier": tier,
        "conservation_ok": conservation_ok,
        **q_metrics,
    }

    # Extract per-BGC-class reference state breakdown
    class_data: Dict[str, Dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for metric_key in gt_col.keys():
        for state_key, pat in CLASS_PATTERNS.items():
            m = pat.match(metric_key)
            if m:
                cls_name = m.group(1).strip()
                if cls_name.lower() in EXCLUDED_CLASS_TAGS:
                    continue
                class_data[cls_name][f"gsa_{state_key}"] = safe_int(gsa_col.get(metric_key, 0))
                class_data[cls_name][f"mag_{state_key}"] = safe_int(mag_col.get(metric_key, 0))
                class_data[cls_name][f"gt_{state_key}"] = safe_int(gt_col.get(metric_key, 0))

    class_rows: List[Dict[str, Any]] = []
    for cls_name, vals in sorted(class_data.items()):
        gt_cls_tot = (
            vals["gt_full_single"] + vals["gt_full_multi"] + vals["gt_partial"] + vals["gt_missed"]
        )
        if gt_cls_tot == 0:
            continue
        class_rows.append(
            {
                "dataset": dataset,
                "organism": org,
                "bgc_class": cls_name,
                "gt_ref_bgcs": gt_cls_tot,
                "gsa_full_single": vals["gsa_full_single"],
                "mag_full_single": vals["mag_full_single"],
                "diff_full_single": vals["gsa_full_single"] - vals["mag_full_single"],
                "gsa_full_multi": vals["gsa_full_multi"],
                "mag_full_multi": vals["mag_full_multi"],
                "diff_full_multi": vals["gsa_full_multi"] - vals["mag_full_multi"],
                "gsa_partial": vals["gsa_partial"],
                "mag_partial": vals["mag_partial"],
                "diff_partial": vals["gsa_partial"] - vals["mag_partial"],
                "gsa_missed": vals["gsa_missed"],
                "mag_missed": vals["mag_missed"],
                "diff_missed_rescuable": vals["mag_missed"] - vals["gsa_missed"],
            }
        )

    return org_row, class_rows


def make_figures(
    df: pd.DataFrame, cls_summary: pd.DataFrame, fig_dir: Path
) -> List[Path]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    plt.style.use("dark_background")
    saved: List[Path] = []

    # Figure 1: 4-State Reference BGC Architecture (GT vs GSA vs MEGAHIT)
    f1 = fig_dir / "fig1_four_state_transition_cohort.png"
    tot_gt = int(df["gt_ref_bgcs"].sum())
    vals_gt = [tot_gt, 0, 0, 0]
    vals_gsa = [
        int(df["gsa_full_single"].sum()),
        int(df["gsa_full_multi"].sum()),
        int(df["gsa_partial"].sum()),
        int(df["gsa_missed"].sum()),
    ]
    vals_mag = [
        int(df["mag_full_single"].sum()),
        int(df["mag_full_multi"].sum()),
        int(df["mag_partial"].sum()),
        int(df["mag_missed"].sum()),
    ]

    fig, ax = plt.subplots(figsize=(9.5, 5.2), dpi=150)
    x = np.arange(3)
    labels = [
        "Ground Truth\n(Reference Denominator)",
        "GSA Ceiling\n(Sequencing Depth Limit)",
        "MEGAHIT MAG\n(Short-Read Baseline)",
    ]
    state_names = [
        "Full Ref. BGCs (Single-Contig)",
        "Full Ref. BGCs (Multi-Contig)",
        "Partial Ref. BGCs",
        "Missed Ref. BGCs",
    ]
    colors = ["#10b981", "#38bdf8", "#f59e0b", "#ef4444"]

    bottoms = np.zeros(3)
    matrix = np.array([vals_gt, vals_gsa, vals_mag], dtype=float)
    for s_idx in range(4):
        heights = matrix[:, s_idx]
        bars = ax.bar(x, heights, width=0.48, bottom=bottoms, color=colors[s_idx], label=state_names[s_idx])
        for b_idx, h in enumerate(heights):
            if h >= max(15, tot_gt * 0.03):
                ax.text(
                    x[b_idx],
                    bottoms[b_idx] + h / 2.0,
                    f"{int(h):,} ({h / max(1, tot_gt) * 100:.1f}%)",
                    ha="center",
                    va="center",
                    fontsize=8.5,
                    fontweight="bold",
                    color="#0f172a" if s_idx in (0, 1, 2) else "#ffffff",
                )
        bottoms += heights

    d_fs = vals_gsa[0] - vals_mag[0]
    d_fm = vals_gsa[1] - vals_mag[1]
    d_ms = vals_mag[3] - vals_gsa[3]
    ax.annotate(
        f"Improvement Headroom (GSA vs. MEGAHIT):\n"
        f"• Δ Full Single-Contig = +{d_fs:,} ({vals_mag[0]:,} vs {vals_gsa[0]:,})\n"
        f"• Δ Full Multi-Contig  = {d_fm:+,} ({vals_mag[1]:,} vs {vals_gsa[1]:,})\n"
        f"• Rescuable Missed     = +{d_ms:,} ({vals_mag[3]:,} vs {vals_gsa[3]:,})",
        xy=(1.5, tot_gt * 0.62),
        xytext=(1.12, tot_gt * 1.03),
        fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#1e293b", edgecolor="#38bdf8", lw=1.2),
    )

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=10)
    ax.set_ylabel("Ground Truth Reference BGC Count", fontsize=10.5)
    ax.set_ylim(0, tot_gt * 1.26)
    ax.set_title("Reference BGC 4-state distribution (Ground Truth, GSA, MEGAHIT)", fontsize=12.5, fontweight="bold", pad=12)
    ax.legend(frameon=True, facecolor="#1e293b", edgecolor="#334155", loc="upper left", fontsize=8.5)
    ax.grid(axis="y", alpha=0.18)
    fig.tight_layout()
    fig.savefig(f1)
    plt.close(fig)
    saved.append(f1)

    # Figure 2: 2D Improvement Opportunity Quadrant (Δ Missed vs Δ Full Single)
    f2 = fig_dir / "fig2_improvement_quadrant.png"
    fig, ax = plt.subplots(figsize=(9.2, 5.8), dpi=150)

    tier_styles = [
        ("Tier 0: At GSA Ceiling", "#64748b", 28, 0.55),
        ("Tier 2: Moderate Improvement Target", "#38bdf8", 44, 0.80),
        ("Tier 1: High Improvement Target", "#f43f5e", 72, 0.92),
    ]
    rng = np.random.default_rng(42)
    for t_name, col, sz, al in tier_styles:
        sub = df[df["improvement_tier"] == t_name]
        if sub.empty:
            continue
        jx = sub["diff_missed_rescuable"] + rng.uniform(-0.18, 0.18, size=len(sub))
        jy = sub["diff_full_single"] + rng.uniform(-0.18, 0.18, size=len(sub))
        ax.scatter(jx, jy, s=sz, c=col, alpha=al, edgecolors="#0f172a", linewidths=0.5, label=f"{t_name} (n={len(sub)})")

    ax.axvline(4.5, color="#fbbf24", linestyle="--", linewidth=1.1, alpha=0.75)
    ax.axhline(4.5, color="#fbbf24", linestyle="--", linewidth=1.1, alpha=0.75)
    ax.axvline(0.5, color="#475569", linestyle=":", linewidth=1.0)
    ax.axhline(0.5, color="#475569", linestyle=":", linewidth=1.0)

    top_lbl = df.sort_values("improvement_priority_score", ascending=False).head(12)
    for _, r in top_lbl.iterrows():
        short_name = r["organism"].replace("_genomic", "").replace("_strain_", "_")
        if len(short_name) > 26:
            short_name = short_name[:24] + ".."
        ax.annotate(
            short_name,
            (r["diff_missed_rescuable"], r["diff_full_single"]),
            xytext=(5, 4),
            textcoords="offset points",
            fontsize=7.5,
            color="#e2e8f0",
        )

    ax.set_xlabel("Rescuable Missed Ref. BGCs:  M(MEGAHIT) − M(GSA)   [Missed vs Partial / Full]", fontsize=10)
    ax.set_ylabel("Lost Single-Contig Intact BGCs:  F_single(GSA) − F_single(MEGAHIT)", fontsize=10)
    ax.set_title("Rescuable missed BGCs vs. single-contig intactness deficit", fontsize=12, fontweight="bold")
    ax.legend(frameon=True, facecolor="#1e293b", edgecolor="#334155", loc="upper left", fontsize=8.5)
    ax.grid(True, alpha=0.18)
    fig.tight_layout()
    fig.savefig(f2)
    plt.close(fig)
    saved.append(f2)

    # Figure 3: Top 25 Improvement Targets Multi-Metric Comparison
    improvable = df[df["has_improvement_room"]].sort_values("improvement_priority_score", ascending=False)
    if not improvable.empty:
        f3 = fig_dir / "fig3_top_improvement_targets_breakdown.png"
        top = improvable.head(25).iloc[::-1]
        y = np.arange(len(top))
        labels_y = [o.replace("_genomic", "") for o in top["organism"]]

        fig, axes = plt.subplots(1, 3, figsize=(14.5, max(5.8, len(top) * 0.34)), dpi=150, sharey=True)

        # Panel A: Full Single-Contig (GSA vs MEGAHIT)
        axes[0].barh(y + 0.18, top["gsa_full_single"], height=0.35, color="#10b981", label="GSA Full Single-Contig")
        axes[0].barh(y - 0.18, top["mag_full_single"], height=0.35, color="#065f46", label="MAG Full Single-Contig")
        axes[0].set_xlabel("# Full Ref. BGCs (Single-Contig)", fontsize=9.5)
        axes[0].set_title("A. Single-Contig Intact Gap", fontsize=10.5, fontweight="bold")
        axes[0].legend(fontsize=7.5, loc="lower right", frameon=True, facecolor="#1e293b")
        axes[0].grid(axis="x", alpha=0.2)

        # Panel B: Full Multi-Contig (GSA vs MEGAHIT)
        axes[1].barh(y + 0.18, top["gsa_full_multi"], height=0.35, color="#38bdf8", label="GSA Full Multi-Contig")
        axes[1].barh(y - 0.18, top["mag_full_multi"], height=0.35, color="#1d4ed8", label="MAG Full Multi-Contig")
        axes[1].set_xlabel("# Full Ref. BGCs (Multi-Contig)", fontsize=9.5)
        axes[1].set_title("B. Multi-Contig Full Shift", fontsize=10.5, fontweight="bold")
        axes[1].legend(fontsize=7.5, loc="lower right", frameon=True, facecolor="#1e293b")
        axes[1].grid(axis="x", alpha=0.2)

        # Panel C: Missed Ref. BGCs (MEGAHIT vs GSA)
        axes[2].barh(y + 0.18, top["mag_missed"], height=0.35, color="#ef4444", label="MAG Missed Ref. BGCs")
        axes[2].barh(y - 0.18, top["gsa_missed"], height=0.35, color="#7f1d1d", label="GSA Missed (Coverage Dropout)")
        axes[2].set_xlabel("# Missed Ref. BGCs", fontsize=9.5)
        axes[2].set_title("C. Missed BGC Rescue Gap", fontsize=10.5, fontweight="bold")
        axes[2].legend(fontsize=7.5, loc="lower right", frameon=True, facecolor="#1e293b")
        axes[2].grid(axis="x", alpha=0.2)

        axes[0].set_yticks(y)
        axes[0].set_yticklabels(labels_y, fontsize=8)
        fig.suptitle("Top 25 improvement targets across reference BGC states", fontsize=12.5, fontweight="bold", y=1.01)
        fig.tight_layout()
        fig.savefig(f3, bbox_inches="tight")
        plt.close(fig)
        saved.append(f3)

    # Figure 4: Per-BGC-Class State Deltas (Which Chemical Classes Lose Most?)
    if not cls_summary.empty:
        f4 = fig_dir / "fig4_bgc_class_state_deltas.png"
        top_cls = cls_summary.sort_values("gt_ref_bgcs", ascending=True).tail(10)
        y = np.arange(len(top_cls))

        fig, ax = plt.subplots(figsize=(9.5, max(4.6, len(top_cls) * 0.45)), dpi=150)
        ax.barh(y + 0.22, top_cls["diff_full_single"], height=0.26, color="#10b981", label="Δ Full Single-Contig (GSA − MAG)")
        ax.barh(y, top_cls["diff_full_multi"], height=0.26, color="#38bdf8", label="Δ Full Multi-Contig (GSA − MAG)")
        ax.barh(y - 0.22, top_cls["diff_missed_rescuable"], height=0.26, color="#ef4444", label="Rescuable Missed BGCs (MAG − GSA)")
        ax.axvline(0, color="#94a3b8", linewidth=1.0)

        ax.set_yticks(y)
        ax.set_yticklabels([f"{r['bgc_class']} (n={int(r['gt_ref_bgcs'])})" for _, r in top_cls.iterrows()], fontsize=9)
        ax.set_xlabel("Reference BGC Count Delta", fontsize=10)
        ax.set_title("Per-class reference BGC state deltas (GSA vs. MEGAHIT)", fontsize=12, fontweight="bold")
        ax.legend(frameon=True, facecolor="#1e293b", edgecolor="#334155", loc="lower right", fontsize=8.5)
        ax.grid(axis="x", alpha=0.2)
        fig.tight_layout()
        fig.savefig(f4)
        plt.close(fig)
        saved.append(f4)

    return saved


def build_html_report(
    df: pd.DataFrame,
    improvable: pd.DataFrame,
    tier1: pd.DataFrame,
    cls_summary: pd.DataFrame,
    figs: List[Path],
    out_html: Path,
    title: str,
) -> None:
    tot_gt = int(df["gt_ref_bgcs"].sum())
    gsa_fs = int(df["gsa_full_single"].sum())
    mag_fs = int(df["mag_full_single"].sum())
    diff_fs = gsa_fs - mag_fs

    gsa_fm = int(df["gsa_full_multi"].sum())
    mag_fm = int(df["mag_full_multi"].sum())
    diff_fm = gsa_fm - mag_fm

    gsa_ms = int(df["gsa_missed"].sum())
    mag_ms = int(df["mag_missed"].sum())
    diff_ms = mag_ms - gsa_ms

    img_blocks = []
    for p in figs:
        b64 = base64.b64encode(p.read_bytes()).decode("ascii")
        img_blocks.append(
            f'<div class="card"><img src="data:image/png;base64,{b64}" style="width:100%;border-radius:8px;"></div>'
        )

    cls_rows_html = []
    for _, r in cls_summary.iterrows():
        cls_rows_html.append(
            f"<tr><td><b>{html.escape(str(r['bgc_class']))}</b></td>"
            f"<td>{int(r['gt_ref_bgcs'])}</td>"
            f"<td>{int(r['gsa_full_single'])} vs {int(r['mag_full_single'])} (<b>{int(r['diff_full_single']):+d}</b>)</td>"
            f"<td>{int(r['gsa_full_multi'])} vs {int(r['mag_full_multi'])} (<b>{int(r['diff_full_multi']):+d}</b>)</td>"
            f"<td>{int(r['gsa_partial'])} vs {int(r['mag_partial'])} ({int(r['diff_partial']):+d})</td>"
            f"<td>{int(r['gsa_missed'])} vs {int(r['mag_missed'])} (<b>{int(r['diff_missed_rescuable']):+d}</b>)</td></tr>"
        )

    org_rows_html = []
    for _, r in improvable.iterrows():
        badge_cls = "t1" if r["improvement_tier"].startswith("Tier 1") else "t2"
        au_gsa = f"{r['norm_auNGA_gsa']:.2e}" if not np.isnan(r["norm_auNGA_gsa"]) else "-"
        au_mag = f"{r['norm_auNGA_mag']:.2e}" if not np.isnan(r["norm_auNGA_mag"]) else "-"
        org_rows_html.append(
            f"<tr>"
            f"<td><span class='badge {badge_cls}'>{html.escape(r['improvement_tier'].split(':')[0])}</span></td>"
            f"<td>{html.escape(str(r['dataset']))}</td>"
            f"<td><code>{html.escape(str(r['organism']))}</code></td>"
            f"<td>{int(r['gt_ref_bgcs'])}</td>"
            f"<td>{int(r['gsa_full_single'])} vs {int(r['mag_full_single'])} (<b>{int(r['diff_full_single']):+d}</b>)</td>"
            f"<td>{int(r['gsa_full_multi'])} vs {int(r['mag_full_multi'])} (<b>{int(r['diff_full_multi']):+d}</b>)</td>"
            f"<td>{int(r['gsa_partial'])} vs {int(r['mag_partial'])}</td>"
            f"<td>{int(r['gsa_missed'])} vs {int(r['mag_missed'])} (<b>{int(r['diff_missed_rescuable']):+d}</b>)</td>"
            f"<td><b>{r['improvement_priority_score']:.1f}</b></td>"
            f"<td>{au_gsa} / {au_mag}</td>"
            f"</tr>"
        )

    doc = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>{html.escape(title)}</title>
<style>
body {{ font-family: system-ui, -apple-system, sans-serif; background: #0f172a; color: #e2e8f0; margin: 24px; line-height: 1.45; }}
h1, h2 {{ color: #f8fafc; }}
.subtitle {{ color: #94a3b8; margin-top: -10px; margin-bottom: 20px; }}
.grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(220px, 1fr)); gap: 14px; margin-bottom: 20px; }}
.card {{ background: #1e293b; border: 1px solid #334155; border-radius: 10px; padding: 16px; margin-bottom: 18px; }}
.kpi-lbl {{ font-size: 0.84rem; color: #94a3b8; }}
.kpi {{ font-size: 1.45rem; font-weight: 700; color: #38bdf8; margin-top: 4px; }}
.kpi-sub {{ font-size: 0.8rem; color: #cbd5e1; margin-top: 4px; }}
table {{ width: 100%; border-collapse: collapse; font-size: 0.85rem; }}
th, td {{ border-bottom: 1px solid #334155; padding: 8px 10px; text-align: left; }}
th {{ background: #0f172a; color: #94a3b8; position: sticky; top: 0; }}
tr:hover {{ background: rgba(56, 189, 248, 0.06); }}
.badge {{ padding: 2px 7px; border-radius: 5px; font-weight: 700; font-size: 0.78rem; }}
.t1 {{ background: rgba(244, 63, 94, 0.2); color: #fda4af; border: 1px solid #f43f5e; }}
.t2 {{ background: rgba(56, 189, 248, 0.2); color: #7dd3fc; border: 1px solid #38bdf8; }}
.scroll-box {{ max-height: 680px; overflow-y: auto; border: 1px solid #334155; border-radius: 8px; }}
</style></head><body>
<h1>{html.escape(title)}</h1>
<p class="subtitle">Reference-projected 4-state BGC analysis comparing GSA ceilings and MEGAHIT MAGs (excluding raw region counts)</p>

<div class="grid">
  <div class="card">
    <div class="kpi-lbl">Evaluated Trios / Improvable</div>
    <div class="kpi">{len(improvable)} / {len(df)}</div>
    <div class="kpi-sub">Tier 1 High-Priority Targets: <b>{len(tier1)}</b></div>
  </div>
  <div class="card">
    <div class="kpi-lbl">Full Single-Contig Deficit (ΔF_single)</div>
    <div class="kpi">+{diff_fs:,} BGCs</div>
    <div class="kpi-sub">GSA: {gsa_fs:,} vs. MEGAHIT: {mag_fs:,} (of {tot_gt:,} GT)</div>
  </div>
  <div class="card">
    <div class="kpi-lbl">Full Multi-Contig Shift (ΔF_multi)</div>
    <div class="kpi">{diff_fm:+,} BGCs</div>
    <div class="kpi-sub">GSA: {gsa_fm:,} vs. MEGAHIT: {mag_fm:,} (stitchable)</div>
  </div>
  <div class="card">
    <div class="kpi-lbl">Rescuable Missed BGCs (ΔM)</div>
    <div class="kpi">+{diff_ms:,} BGCs</div>
    <div class="kpi-sub">MAG Missed: {mag_ms:,} vs. GSA Dropout: {gsa_ms:,}</div>
  </div>
</div>

{''.join(img_blocks)}

<div class="card">
  <h2>1. Biosynthetic class state deltas (GSA ceiling vs. MEGAHIT)</h2>
  <table>
    <thead>
      <tr>
        <th>BGC Product Class</th>
        <th>GT Ref. BGCs</th>
        <th>Full Single-Contig (GSA vs MAG | Δ)</th>
        <th>Full Multi-Contig (GSA vs MAG | Δ)</th>
        <th>Partial Ref. BGCs (GSA vs MAG | Δ)</th>
        <th>Missed Ref. BGCs (GSA vs MAG | Rescuable ΔM)</th>
      </tr>
    </thead>
    <tbody>{''.join(cls_rows_html)}</tbody>
  </table>
</div>

<div class="card">
  <h2>2. Organisms with improvement headroom (n = {len(improvable)}, ranked by priority score)</h2>
  <p style="color:#94a3b8;font-size:0.86rem;">
    Values compare GSA against MEGAHIT (delta in parentheses). Positive Δ Full Single-Contig marks intact clusters lost to fragmentation;
    positive Rescuable ΔM marks clusters recovered in GSA but classified as missed in MEGAHIT.
  </p>
  <div class="scroll-box">
    <table>
      <thead>
        <tr>
          <th>Tier</th>
          <th>Dataset</th>
          <th>Organism (BINID)</th>
          <th>GT Ref</th>
          <th>Full Single-Contig (GSA vs MAG | Δ)</th>
          <th>Full Multi-Contig (GSA vs MAG | Δ)</th>
          <th>Partial (GSA vs MAG)</th>
          <th>Missed (GSA vs MAG | Rescuable ΔM)</th>
          <th>Priority Score</th>
          <th>norm_auNGA (GSA / MAG)</th>
        </tr>
      </thead>
      <tbody>{''.join(org_rows_html)}</tbody>
    </table>
  </div>
</div>
</body></html>"""
    out_html.write_text(doc, encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bgc-quast-dir", required=True)
    ap.add_argument("--standard-quast-dir", required=True)
    ap.add_argument("--output-dir", required=True)
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    tbl_dir = out_dir / "summary_tables"
    tbl_dir.mkdir(parents=True, exist_ok=True)

    pairs = discover_reports(args.bgc_quast_dir)
    org_rows: List[Dict[str, Any]] = []
    all_class_rows: List[Dict[str, Any]] = []

    for ds, bgc_p in pairs:
        org = os.path.basename(os.path.dirname(bgc_p))
        q_p = os.path.join(args.standard_quast_dir, ds, org, "report.tsv")
        if not os.path.isfile(q_p):
            q_p = os.path.join(args.standard_quast_dir, org, "report.tsv")
        o_row, c_rows = parse_trio_ref_states(bgc_p, q_p, ds)
        org_rows.append(o_row)
        all_class_rows.extend(c_rows)

    df = pd.DataFrame(org_rows).sort_values(
        ["improvement_priority_score", "diff_missed_rescuable", "diff_full_single"],
        ascending=[False, False, False],
    )
    assert df["conservation_ok"].all(), "State conservation identity failed on one or more rows!"

    improvable = df[df["has_improvement_room"]].copy()
    tier1 = df[df["improvement_tier"].str.startswith("Tier 1")].copy()

    cls_df = pd.DataFrame(all_class_rows)
    if not cls_df.empty:
        cls_summary = (
            cls_df.groupby("bgc_class", as_index=False)[
                [
                    "gt_ref_bgcs",
                    "gsa_full_single",
                    "mag_full_single",
                    "diff_full_single",
                    "gsa_full_multi",
                    "mag_full_multi",
                    "diff_full_multi",
                    "gsa_partial",
                    "mag_partial",
                    "diff_partial",
                    "gsa_missed",
                    "mag_missed",
                    "diff_missed_rescuable",
                ]
            ]
            .sum()
            .sort_values("gt_ref_bgcs", ascending=False)
        )
    else:
        cls_summary = pd.DataFrame()

    # Save isolated summary CSVs and target BINID manifests
    df.to_csv(tbl_dir / "all_organisms_ref_state_deltas.csv", index=False)
    improvable.to_csv(tbl_dir / "improvable_organisms_all.csv", index=False)
    tier1.to_csv(tbl_dir / "tier1_high_priority_targets.csv", index=False)
    cls_summary.to_csv(tbl_dir / "bgc_class_state_deltas.csv", index=False)
    (tbl_dir / "tier1_target_binids.txt").write_text(
        "\n".join(tier1["organism"].tolist()) + ("\n" if not tier1.empty else "")
    )
    (tbl_dir / "all_improvable_binids.txt").write_text(
        "\n".join(improvable["organism"].tolist()) + ("\n" if not improvable.empty else "")
    )

    figs = make_figures(df, cls_summary, out_dir / "figures")
    build_html_report(
        df,
        improvable,
        tier1,
        cls_summary,
        figs,
        out_dir / "report.html",
        f"Reference-State BGC Improvement Analysis ({out_dir.name})",
    )

    tot_gt = int(df["gt_ref_bgcs"].sum())
    gsa_fs, mag_fs = int(df["gsa_full_single"].sum()), int(df["mag_full_single"].sum())
    gsa_fm, mag_fm = int(df["gsa_full_multi"].sum()), int(df["mag_full_multi"].sum())
    gsa_p, mag_p = int(df["gsa_partial"].sum()), int(df["mag_partial"].sum())
    gsa_m, mag_m = int(df["gsa_missed"].sum()), int(df["mag_missed"].sum())

    print("=" * 92)
    print(f"REFERENCE-STATE BGC IMPROVEMENT SUMMARY ({out_dir.name.upper()} - {len(df)} TRIOS)")
    print("=" * 92)
    print(f"Total Ground Truth Reference BGCs          : {tot_gt:,} (State Conservation Verified: 100%)")
    print(f"1. Full Ref. BGCs (Single-Contig)          : GSA={gsa_fs:,} | MEGAHIT={mag_fs:,} | Delta={gsa_fs - mag_fs:+,}")
    print(f"2. Full Ref. BGCs (Multi-Contig)           : GSA={gsa_fm:,} | MEGAHIT={mag_fm:,} | Delta={gsa_fm - mag_fm:+,}")
    print(f"3. Partial Ref. BGCs                       : GSA={gsa_p:,} | MEGAHIT={mag_p:,} | Delta={gsa_p - mag_p:+,}")
    print(f"4. Missed Ref. BGCs                        : GSA={gsa_m:,} | MEGAHIT={mag_m:,} | Rescuable Delta={mag_m - gsa_m:+,}")
    print("-" * 92)
    print(f"Organisms With Any Improvement Room (>0)   : {len(improvable)} / {len(df)}")
    print(f"  - Tier 1 High-Priority Targets (>=5 gap) : {len(tier1)}")
    print(f"  - Tier 2 Moderate Targets (1..4 gap)     : {len(improvable) - len(tier1)}")
    print(f"  - Tier 0 At GSA Ceiling (0 gap)          : {len(df) - len(improvable)}")
    print("-" * 92)
    print("Top 15 Improvement Targets (GSA vs. MEGAHIT):")
    print(f"{'Dataset':<17} {'Organism':<44} {'GT':>3} {'Full1C(G/M/Δ)':>13} {'FullMC(G/M/Δ)':>13} {'Miss(G/M/ΔM)':>13} {'Score':>6}")
    for _, r in improvable.head(15).iterrows():
        f1_str = f"{int(r['gsa_full_single'])}/{int(r['mag_full_single'])}/{int(r['diff_full_single']):+d}"
        fm_str = f"{int(r['gsa_full_multi'])}/{int(r['mag_full_multi'])}/{int(r['diff_full_multi']):+d}"
        ms_str = f"{int(r['gsa_missed'])}/{int(r['mag_missed'])}/{int(r['diff_missed_rescuable']):+d}"
        print(
            f"{r['dataset']:<17} {r['organism']:<44} {int(r['gt_ref_bgcs']):>3} "
            f"{f1_str:>13} {fm_str:>13} {ms_str:>13} {r['improvement_priority_score']:>6.1f}"
        )
    print("=" * 92)


if __name__ == "__main__":
    main()


