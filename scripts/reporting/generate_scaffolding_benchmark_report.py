#!/usr/bin/env python3
"""
Chapter 8 Isolated Benchmark Reporting Suite (17 Organisms x 5 Assemblies)
Generates figures, summary CSV tables, and a self-contained HTML report
matching the architecture of results/bgc_reports/scaffolding_target_selection/.
"""
import argparse
import base64
from datetime import datetime
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

# Matplotlib figure defaults
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

PALETTE = {
    "Reference": "#1b4332",
    "GSA": "#2d6a4f",
    "Target": "#6c757d",
    "Medusa": "#d97706",
    "Multi-CSAR": "#2563eb",
    "Ragout": "#dc2626",
}
METHODS = ["Reference", "Target", "Medusa", "Multi-CSAR", "Ragout"]
SCAFFOLDERS = ["Medusa", "Multi-CSAR", "Ragout"]


def get_row_val(df: pd.DataFrame, labels: list[str], col: str) -> float:
    for lbl in labels:
        hit = df.loc[df["file_label"] == lbl, col]
        if len(hit) > 0:
            val = pd.to_numeric(hit.iloc[0], errors="coerce")
            if pd.notna(val):
                return float(val)
    return np.nan


def parse_pyani_metrics(pyani_dir: Path, org: str) -> dict:
    id_file = pyani_dir / "ANIm_identity.tsv"
    cov_file = pyani_dir / "ANIm_query_cov.tsv"
    res = {
        "n_guide_genomes": 0,
        "ani_mean": np.nan,
        "ani_min": np.nan,
        "ani_max": np.nan,
        "cov_mean": np.nan,
        "comparison_mode": "missing",
    }
    if not id_file.is_file():
        return res

    id_mat = pd.read_csv(id_file, sep="\t", index_col=0)
    cov_mat = pd.read_csv(cov_file, sep="\t", index_col=0) if cov_file.is_file() else None

    # Identify Reference row/col if present in pyANI matrix
    ref_candidates = [
        c for c in id_mat.columns
        if str(c).lower().startswith("reference") or str(c) == org or f"{org}_gt" in str(c)
    ]
    if ref_candidates:
        ref_key = ref_candidates[0]
        other_keys = [c for c in id_mat.columns if c != ref_key]
        ani_vals = pd.to_numeric(id_mat.loc[ref_key, other_keys], errors="coerce").dropna()
        if len(ani_vals) > 0 and ani_vals.max() <= 1.0:
            ani_vals = ani_vals * 100.0
        res["n_guide_genomes"] = len(ani_vals)
        res["comparison_mode"] = "reference_vs_guides"
        if len(ani_vals) > 0:
            res["ani_mean"] = float(ani_vals.mean())
            res["ani_min"] = float(ani_vals.min())
            res["ani_max"] = float(ani_vals.max())
        if cov_mat is not None and ref_key in cov_mat.index:
            cov_vals = pd.to_numeric(cov_mat.loc[ref_key, other_keys], errors="coerce").dropna()
            if len(cov_vals) > 0 and cov_vals.max() <= 1.0:
                cov_vals = cov_vals * 100.0
            if len(cov_vals) > 0:
                res["cov_mean"] = float(cov_vals.mean())
    else:
        # Fallback: off-diagonal pairwise ANI among guide references
        n = id_mat.shape[0]
        res["n_guide_genomes"] = n
        res["comparison_mode"] = "guide_panel_pairwise"
        if n > 1:
            mask = ~np.eye(n, dtype=bool)
            vals = pd.to_numeric(pd.Series(id_mat.values[mask]), errors="coerce").dropna()
            if len(vals) > 0 and vals.max() <= 1.0:
                vals = vals * 100.0
            if len(vals) > 0:
                res["ani_mean"] = float(vals.mean())
                res["ani_min"] = float(vals.min())
                res["ani_max"] = float(vals.max())
            if cov_mat is not None and cov_mat.shape == id_mat.shape:
                cvals = pd.to_numeric(pd.Series(cov_mat.values[mask]), errors="coerce").dropna()
                if len(cvals) > 0 and cvals.max() <= 1.0:
                    cvals = cvals * 100.0
                if len(cvals) > 0:
                    res["cov_mean"] = float(cvals.mean())
    return res


def img_to_base64(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("ascii")


def main():
    parser = argparse.ArgumentParser(description="Generate Chapter 8 Scaffolding Benchmark Report (17 MAGs)")
    parser.add_argument("--manifest", required=True, help="Path to cohort_17mags_manifest.tsv")
    parser.add_argument("--output-dir", required=True, help="Output directory for figures, tables, and HTML")
    args = parser.parse_args()

    repo = Path("/scratch/sigo00004/MAG_Study")
    manifest_path = repo / args.manifest if not Path(args.manifest).is_absolute() else Path(args.manifest)
    out_dir = repo / args.output_dir if not Path(args.output_dir).is_absolute() else Path(args.output_dir)
    fig_dir = out_dir / "figures"
    tbl_dir = out_dir / "summary_tables"
    fig_dir.mkdir(parents=True, exist_ok=True)
    tbl_dir.mkdir(parents=True, exist_ok=True)

    manifest = pd.read_csv(manifest_path, sep="\t")
    selection_manifest_path = repo / "data/scaffolding_ready/scaffolding_targets_manifest.csv"
    sel_df = pd.read_csv(selection_manifest_path) if selection_manifest_path.is_file() else pd.DataFrame()

    # 1. Parse QUAST per organism (5 assemblies) + Chapter 7 GSA QUAST ceiling
    quast_rows = []
    for _, mrow in manifest.iterrows():
        org = mrow["organism"]
        eco = mrow["ecosystem"]
        q_path = repo / mrow["quast_report"]
        q_raw = pd.read_csv(q_path, sep="\t").set_index("Assembly")

        # GSA ceiling QUAST
        gsa_q_path = repo / f"results/quast_ceiling/{eco}/{org}/report.tsv"
        gsa_aunga, gsa_gf, gsa_contigs = np.nan, np.nan, np.nan
        if gsa_q_path.is_file():
            gq = pd.read_csv(gsa_q_path, sep="\t").set_index("Assembly")
            gsa_cols = [c for c in gq.columns if "gsa" in c.lower()]
            if gsa_cols:
                gc = gsa_cols[0]
                gsa_aunga = pd.to_numeric(gq.loc["auNGA", gc], errors="coerce") if "auNGA" in gq.index else np.nan
                gsa_gf = pd.to_numeric(gq.loc["Genome fraction (%)", gc], errors="coerce") if "Genome fraction (%)" in gq.index else np.nan
                gsa_contigs = pd.to_numeric(gq.loc["# contigs", gc], errors="coerce") if "# contigs" in gq.index else np.nan

        ref_aunga = pd.to_numeric(q_raw.loc["auNGA", "Reference"], errors="coerce") if "Reference" in q_raw.columns else np.nan
        ref_len = pd.to_numeric(q_raw.loc["Reference length", "Reference"], errors="coerce") if "Reference length" in q_raw.index else np.nan

        for asm in METHODS:
            if asm not in q_raw.columns:
                continue
            def qv(metric: str) -> float:
                return float(pd.to_numeric(q_raw.loc[metric, asm], errors="coerce")) if metric in q_raw.index else np.nan

            aunga = qv("auNGA")
            quast_rows.append({
                "organism": org,
                "ecosystem": eco,
                "Assembly": asm,
                "Reference_length": ref_len,
                "contigs": qv("# contigs"),
                "Total_length": qv("Total length"),
                "N50": qv("N50"),
                "NGA50": qv("NGA50"),
                "auNGA": aunga,
                "auNGA_norm": (aunga / ref_aunga) if pd.notna(aunga) and pd.notna(ref_aunga) and ref_aunga > 0 else np.nan,
                "Genome_fraction_pct": qv("Genome fraction (%)"),
                "Misassemblies": qv("# misassemblies"),
                "Scaffold_gap_ext_mis": qv("# scaffold gap ext. mis."),
                "Scaffold_gap_loc_mis": qv("# scaffold gap loc. mis."),
                "Ns_per_100kbp": qv("# N's per 100 kbp"),
                "GSA_auNGA_norm": (gsa_aunga / ref_aunga) if pd.notna(gsa_aunga) and pd.notna(ref_aunga) and ref_aunga > 0 else np.nan,
                "GSA_Genome_fraction_pct": gsa_gf,
                "GSA_contigs": gsa_contigs,
            })

    quast_df = pd.DataFrame(quast_rows)
    quast_df.to_csv(tbl_dir / "quast_per_organism_all_assemblies.csv", index=False)

    q_med_cols = [
        "contigs", "N50", "NGA50", "auNGA", "auNGA_norm",
        "Genome_fraction_pct", "Misassemblies", "Scaffold_gap_ext_mis",
        "Scaffold_gap_loc_mis", "Ns_per_100kbp"
    ]
    quast_medians = quast_df.groupby("Assembly")[q_med_cols].median().reindex(METHODS).reset_index()
    quast_medians.to_csv(tbl_dir / "quast_cohort_medians.csv", index=False)

    # 2. Parse merged BGC-QUAST reports and Chapter 7 GSA ceiling counts
    bgc_rows = []
    for _, mrow in manifest.iterrows():
        org = mrow["organism"]
        eco = mrow["ecosystem"]
        comp_path = repo / mrow["bgc_quast_merged"]
        cdf = pd.read_csv(comp_path, sep="\t")

        # Pull GSA ceiling counts for antiSMASH (and GECCO/DeepBGC if present)
        gsa_bq_path = repo / f"results/bgc_quast_ceiling/{eco}/{org}/report.tsv"
        gsa_as = {"F_single": np.nan, "F_multi": np.nan, "Partial": np.nan, "Missed": np.nan, "Raw_BGCs": np.nan}
        if gsa_bq_path.is_file():
            gdf = pd.read_csv(gsa_bq_path, sep="\t")
            gsa_cols = [c for c in gdf.columns if c.endswith("_gsa")]
            if gsa_cols:
                gc = gsa_cols[0]
                gsa_as["F_single"] = get_row_val(gdf, ["# full ref. BGCs, single-contig", "Full reference BGCs (single-contig)"], gc)
                gsa_as["F_multi"] = get_row_val(gdf, ["# full ref. BGCs, multi-contig", "Full reference BGCs (multi-contig)"], gc)
                gsa_as["Partial"] = get_row_val(gdf, ["# partial ref. BGCs", "Partial reference BGCs"], gc)
                gsa_as["Missed"] = get_row_val(gdf, ["# missed ref. BGCs", "Missed reference BGCs"], gc)
                gsa_as["Raw_BGCs"] = get_row_val(gdf, ["# BGCs"], gc)

        for prefix, tool_name in [("Antismash", "antiSMASH"), ("Gecco", "GECCO"), ("Deepbgc", "DeepBGC")]:
            for asm in METHODS:
                col = f"{prefix}_{asm}"
                if col not in cdf.columns:
                    continue
                f_s = get_row_val(cdf, ["# full ref. BGCs, single-contig"], col)
                f_m = get_row_val(cdf, ["# full ref. BGCs, multi-contig"], col)
                part = get_row_val(cdf, ["# partial ref. BGCs"], col)
                miss = get_row_val(cdf, ["# missed ref. BGCs"], col)
                raw_n = get_row_val(cdf, ["# BGCs"], col)
                rec_rate = get_row_val(cdf, ["Ref. BGC recovery rate"], col)
                mismatch = get_row_val(cdf, ["# product type mismatches to ref."], col)
                unmapped = get_row_val(cdf, ["# unmapped BGCs to ref."], col)
                mean_len = get_row_val(cdf, ["Mean BGC length in bp"], col)

                # Note: if DeepBGC produced 0 predictions on a collapsed assembly, f_s may be NaN while Ref has >0
                ref_f_s = get_row_val(cdf, ["# full ref. BGCs, single-contig"], f"{prefix}_Reference")
                if pd.isna(f_s) and (pd.isna(raw_n) or raw_n == 0) and pd.notna(ref_f_s):
                    f_s, f_m, part, miss = 0.0, 0.0, 0.0, float(ref_f_s)
                    raw_n, rec_rate = 0.0, 0.0

                rec_tot = (f_s + f_m + part) if pd.notna(f_s) and pd.notna(part) else np.nan
                bgc_rows.append({
                    "organism": org,
                    "ecosystem": eco,
                    "mining_tool": tool_name,
                    "Assembly": asm,
                    "F_single": f_s,
                    "F_multi": f_m,
                    "Partial": part,
                    "Missed": miss,
                    "Recovered_Total": rec_tot,
                    "Raw_BGCs": raw_n,
                    "Recovery_Rate": rec_rate,
                    "Type_Mismatches": mismatch,
                    "Unmapped_BGCs": unmapped,
                    "Mean_BGC_Length_bp": mean_len,
                    "GSA_F_single": gsa_as["F_single"] if tool_name == "antiSMASH" else np.nan,
                    "GSA_Recovered": (
                        gsa_as["F_single"] + (gsa_as["F_multi"] if pd.notna(gsa_as["F_multi"]) else 0.0) + gsa_as["Partial"]
                    ) if tool_name == "antiSMASH" and pd.notna(gsa_as["F_single"]) and pd.notna(gsa_as["Partial"]) else np.nan,
                })

    bgc_df = pd.DataFrame(bgc_rows)
    bgc_df.to_csv(tbl_dir / "bgc_4state_per_organism_all_tools.csv", index=False)

    # 3. Compute Ceiling Closure Fraction (CCF) for antiSMASH
    as_df = bgc_df[bgc_df["mining_tool"] == "antiSMASH"].copy()
    piv = as_df.pivot(
        index=["organism", "ecosystem", "GSA_F_single", "GSA_Recovered"],
        columns="Assembly",
        values=["F_single", "Partial", "Missed", "Recovered_Total", "Raw_BGCs"],
    ).reset_index()

    ccf_rows = []
    for _, r in piv.iterrows():
        org = r[("organism", "")]
        eco = r[("ecosystem", "")]
        ref_fs = r[("F_single", "Reference")]
        tgt_fs = r[("F_single", "Target")]
        gsa_fs = r[("GSA_F_single", "")]
        tgt_rec = r[("Recovered_Total", "Target")]
        gsa_rec = r[("GSA_Recovered", "")]
        tgt_miss = r[("Missed", "Target")]

        for scaf in SCAFFOLDERS:
            sc_fs = r[("F_single", scaf)]
            sc_rec = r[("Recovered_Total", scaf)]
            sc_miss = r[("Missed", scaf)]

            denom_fs = gsa_fs - tgt_fs
            ccf_fs = ((sc_fs - tgt_fs) / denom_fs) if pd.notna(denom_fs) and denom_fs > 0 else np.nan
            denom_rec = gsa_rec - tgt_rec
            ccf_rec = ((sc_rec - tgt_rec) / denom_rec) if pd.notna(denom_rec) and denom_rec > 0 else np.nan

            ccf_rows.append({
                "organism": org,
                "ecosystem": eco,
                "Scaffolder": scaf,
                "Ref_F_single": ref_fs,
                "Target_F_single": tgt_fs,
                "Scaffolder_F_single": sc_fs,
                "GSA_F_single": gsa_fs,
                "Delta_F_single_vs_Target": sc_fs - tgt_fs,
                "CCF_F_single": round(ccf_fs, 4) if pd.notna(ccf_fs) else np.nan,
                "Target_Recovered": tgt_rec,
                "Scaffolder_Recovered": sc_rec,
                "GSA_Recovered": gsa_rec,
                "Delta_Recovered_vs_Target": sc_rec - tgt_rec,
                "CCF_Recovered": round(ccf_rec, 4) if pd.notna(ccf_rec) else np.nan,
                "Target_Missed": tgt_miss,
                "Scaffolder_Missed": sc_miss,
                "Delta_Missed_vs_Target": sc_miss - tgt_miss,
            })

    ccf_df = pd.DataFrame(ccf_rows)
    ccf_df.to_csv(tbl_dir / "antismash_ceiling_closure_fraction.csv", index=False)

    # 4. Parse pyANI guide divergence per organism
    ani_rows = []
    for _, mrow in manifest.iterrows():
        org = mrow["organism"]
        eco = mrow["ecosystem"]
        ani_info = parse_pyani_metrics(repo / mrow["pyani_dir"], org)
        ani_info["organism"] = org
        ani_info["ecosystem"] = eco
        ani_rows.append(ani_info)
    ani_df = pd.DataFrame(ani_rows)
    ani_df.to_csv(tbl_dir / "guide_reference_ani_divergence.csv", index=False)

    # 5. Master Cohort Overview Table (17 organisms)
    q_ref = quast_df[quast_df["Assembly"] == "Reference"].set_index("organism")
    q_tgt = quast_df[quast_df["Assembly"] == "Target"].set_index("organism")
    q_mcs = quast_df[quast_df["Assembly"] == "Multi-CSAR"].set_index("organism")
    q_med = quast_df[quast_df["Assembly"] == "Medusa"].set_index("organism")
    q_rag = quast_df[quast_df["Assembly"] == "Ragout"].set_index("organism")
    as_piv_org = piv.copy()
    as_piv_org.columns = [f"{a}_{b}" if b else a for a, b in as_piv_org.columns]
    as_piv_org = as_piv_org.set_index("organism")

    overview_rows = []
    for org in manifest["organism"]:
        eco = manifest.loc[manifest["organism"] == org, "ecosystem"].iloc[0]
        a_row = ani_df.set_index("organism").loc[org]
        overview_rows.append({
            "organism": org,
            "ecosystem": eco,
            "Ref_Length_Mb": round(q_ref.loc[org, "Reference_length"] / 1e6, 2),
            "Target_Contigs": int(q_tgt.loc[org, "contigs"]),
            "Target_auNGA_norm": round(q_tgt.loc[org, "auNGA_norm"], 5),
            "MultiCSAR_auNGA_norm": round(q_mcs.loc[org, "auNGA_norm"], 5),
            "Target_GF_pct": round(q_tgt.loc[org, "Genome_fraction_pct"], 2),
            "MultiCSAR_GF_pct": round(q_mcs.loc[org, "Genome_fraction_pct"], 2),
            "Ragout_GF_pct": round(q_rag.loc[org, "Genome_fraction_pct"], 2),
            "Medusa_Misasm": int(q_med.loc[org, "Misassemblies"]),
            "MultiCSAR_Misasm": int(q_mcs.loc[org, "Misassemblies"]),
            "Ragout_Misasm": int(q_rag.loc[org, "Misassemblies"]),
            "Guide_Refs_N": int(a_row["n_guide_genomes"]),
            "Guide_ANI_Mean_pct": round(a_row["ani_mean"], 2) if pd.notna(a_row["ani_mean"]) else np.nan,
            "AS_Ref_F_single": int(as_piv_org.loc[org, "F_single_Reference"]),
            "AS_Target_F_single": int(as_piv_org.loc[org, "F_single_Target"]),
            "AS_Medusa_F_single": int(as_piv_org.loc[org, "F_single_Medusa"]),
            "AS_MultiCSAR_F_single": int(as_piv_org.loc[org, "F_single_Multi-CSAR"]),
            "AS_Ragout_F_single": int(as_piv_org.loc[org, "F_single_Ragout"]),
            "AS_GSA_F_single": int(as_piv_org.loc[org, "GSA_F_single"]) if pd.notna(as_piv_org.loc[org, "GSA_F_single"]) else np.nan,
        })
    overview_df = pd.DataFrame(overview_rows)
    overview_df.to_csv(tbl_dir / "cohort_17mags_master_overview.csv", index=False)

    # FIGURE 1: Cohort Refinement Funnel (108 -> 17) & Guide-Reference ANI Space
    fig = plt.figure(figsize=(13.5, 5.4))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.05, 1.25], wspace=0.28)

    ax1 = fig.add_subplot(gs[0])
    stages = [
        "Ch. 6–7 Total\nCAMI2 MAGs",
        "Sec. 8.1 Coverage-\nValidated Trios",
        "Sec. 8.1 Core\nHigh-Signal Tier",
        "Sec. 8.2 Non-Self Guide\nCurated Benchmark",
    ]
    counts = [165, 108, 46, 17]
    colors_f1 = ["#94a3b8", "#3b82f6", "#0284c7", "#1b4332"]
    bars = ax1.barh(stages[::-1], counts[::-1], color=colors_f1[::-1], height=0.56, edgecolor="#1e293b", linewidth=0.8)
    for bar, cnt in zip(bars, counts[::-1]):
        ax1.text(cnt + 3.0, bar.get_y() + bar.get_height() / 2, f"n = {cnt}", va="center", fontweight="bold", fontsize=10)
    ax1.set_xlim(0, 192)
    ax1.set_xlabel("Number of Organisms")
    ax1.set_title("A. Cohort Refinement Funnel (Anti-Leakage & Guide Curation)")
    ax1.grid(axis="x", linestyle="--", alpha=0.35)

    ax2 = fig.add_subplot(gs[1])
    valid_ani = overview_df.dropna(subset=["Guide_ANI_Mean_pct"]).sort_values("Guide_ANI_Mean_pct", ascending=True)
    y_pos = np.arange(len(valid_ani))
    eco_colors = ["#0f766e" if e == "marine" else "#b45309" for e in valid_ani["ecosystem"]]
    ax2.barh(y_pos, valid_ani["Guide_ANI_Mean_pct"], color=eco_colors, height=0.62, alpha=0.9)
    ax2.axvline(95.0, color="#dc2626", linestyle="--", linewidth=1.2, label="Species Boundary (~95% ANI)")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([o.replace("_genomic", "") for o in valid_ani["organism"]], fontsize=8.5)
    ax2.set_xlim(75, 101.5)
    ax2.set_xlabel("Mean Guide-Panel ANIm Identity (%)")
    ax2.set_title("B. Evolutionary Divergence of Non-Self Guide Panels (n = 17)")
    for i, (_, r) in enumerate(valid_ani.iterrows()):
        ax2.text(r["Guide_ANI_Mean_pct"] + 0.3, i, f"{r['Guide_ANI_Mean_pct']:.1f}% (k={int(r['Guide_Refs_N'])})", va="center", fontsize=7.8)
    from matplotlib.patches import Patch
    legend_handles = [
        Patch(facecolor="#0f766e", label="Marine (n=15)"),
        Patch(facecolor="#b45309", label="Plant-Associated (n=2)"),
        plt.Line2D([0], [0], color="#dc2626", linestyle="--", label="~95% Species ANI"),
    ]
    ax2.legend(handles=legend_handles, loc="lower right", fontsize=8.5, frameon=True)
    ax2.grid(axis="x", linestyle="--", alpha=0.35)

    fig.savefig(fig_dir / "fig1_cohort_refinement_and_guide_ani.png")
    plt.close(fig)

    # FIGURE 2: Structural Contiguity vs. Misassembly & Gap Trade-Offs (QUAST)
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8))
    fig.subplots_adjust(wspace=0.30)

    # Panel A: Normalized auNGA (log scale)
    plot_methods = ["Target", "Medusa", "Multi-CSAR", "Ragout"]
    data_aunga = [quast_df.loc[quast_df["Assembly"] == m, "auNGA_norm"].dropna().values for m in plot_methods]
    bp1 = axes[0].boxplot(data_aunga, tick_labels=plot_methods, patch_artist=True, widths=0.52, showfliers=True)
    for patch, m in zip(bp1["boxes"], plot_methods):
        patch.set_facecolor(PALETTE[m])
        patch.set_alpha(0.82)
    for median in bp1["medians"]:
        median.set_color("white")
        median.set_linewidth(1.8)
    axes[0].axhline(1.12e-3, color="#dc2626", linestyle="--", linewidth=1.2, label="Ch. 6 EC50 (1.12e-3)")
    axes[0].set_yscale("log")
    axes[0].set_ylabel("Normalized auNGA (auNGA_asm / auNGA_ref)")
    axes[0].set_title("A. Alignment-Verified Contiguity (auNGA_norm)")
    axes[0].legend(loc="lower right", fontsize=8.5)
    axes[0].grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Misassemblies vs. Genome Fraction Retention
    for m in plot_methods:
        sub = quast_df[quast_df["Assembly"] == m]
        axes[1].scatter(
            sub["Genome_fraction_pct"],
            sub["Misassemblies"] + 1,
            color=PALETTE[m],
            label=f"{m} (med={sub['Misassemblies'].median():.0f})",
            s=52,
            alpha=0.85,
            edgecolors="white",
            linewidth=0.5,
        )
    axes[1].set_yscale("log")
    axes[1].set_xlabel("QUAST Genome Fraction (%)")
    axes[1].set_ylabel("Total Misassemblies + 1 (log scale)")
    axes[1].set_title("B. Sequence Retention vs. Structural Misassemblies")
    axes[1].legend(loc="upper left", fontsize=8.2)
    axes[1].grid(True, linestyle="--", alpha=0.35)

    # Panel C: N-gap padding rate (N's per 100 kbp)
    data_ns = [quast_df.loc[quast_df["Assembly"] == m, "Ns_per_100kbp"].dropna().values + 0.1 for m in plot_methods]
    bp3 = axes[2].boxplot(data_ns, tick_labels=plot_methods, patch_artist=True, widths=0.52)
    for patch, m in zip(bp3["boxes"], plot_methods):
        patch.set_facecolor(PALETTE[m])
        patch.set_alpha(0.82)
    for median in bp3["medians"]:
        median.set_color("white")
        median.set_linewidth(1.8)
    axes[2].set_yscale("log")
    axes[2].set_ylabel("Scaffold Gap Padding (N's per 100 kbp + 0.1)")
    axes[2].set_title("C. Artificial N-Gap Insertion Burden")
    axes[2].grid(axis="y", linestyle="--", alpha=0.35)

    fig.savefig(fig_dir / "fig2_structural_contiguity_vs_misassembly.png")
    plt.close(fig)

    # FIGURE 3: Reference-Projected BGC 4-State Recovery & Ceiling Closure (CCF)
    fig = plt.figure(figsize=(15.0, 5.2))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.45, 1.0], wspace=0.26)

    # Panel A: Stacked bar across 3 mining tools x 5 assembly states
    ax_a = fig.add_subplot(gs[0])
    tools = ["antiSMASH", "GECCO", "DeepBGC"]
    x_positions = []
    x_labels = []
    f_single_vals, f_multi_vals, partial_vals, missed_vals = [], [], [], []
    pos = 0.0
    for t in tools:
        t_sub = bgc_df[bgc_df["mining_tool"] == t]
        for asm in METHODS:
            a_sub = t_sub[t_sub["Assembly"] == asm]
            x_positions.append(pos)
            x_labels.append(f"{asm}\n({t})" if asm == "Multi-CSAR" else asm)
            f_single_vals.append(a_sub["F_single"].sum())
            f_multi_vals.append(a_sub["F_multi"].sum())
            partial_vals.append(a_sub["Partial"].sum())
            missed_vals.append(a_sub["Missed"].sum())
            pos += 1.0
        pos += 0.8

    x_arr = np.array(x_positions)
    ax_a.bar(x_arr, f_single_vals, width=0.68, color="#15803d", label="Full Single-Contig (F_single)")
    ax_a.bar(x_arr, f_multi_vals, width=0.68, bottom=f_single_vals, color="#0284c7", label="Full Multi-Contig (F_multi)")
    bot_part = np.array(f_single_vals) + np.array(f_multi_vals)
    ax_a.bar(x_arr, partial_vals, width=0.68, bottom=bot_part, color="#f59e0b", label="Partial Reference BGC (P)")
    bot_miss = bot_part + np.array(partial_vals)
    ax_a.bar(x_arr, missed_vals, width=0.68, bottom=bot_miss, color="#cbd5e1", label="Missed Reference BGC (M)")

    for xp, fs in zip(x_arr, f_single_vals):
        ax_a.text(xp, fs / 2 if fs > 25 else fs + 4, f"{int(fs)}", ha="center", va="center", fontsize=7.8, fontweight="bold", color="white" if fs > 25 else "#1e293b")

    ax_a.set_xticks(x_arr)
    ax_a.set_xticklabels(x_labels, rotation=45, ha="right", fontsize=8.3)
    ax_a.set_ylabel("Total Reference BGCs Across 17 Genomes")
    ax_a.set_title("A. Reference-Projected BGC-QUAST 4-State Recovery Across Miners")
    ax_a.legend(loc="upper left", fontsize=8.0, frameon=True)
    ax_a.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: antiSMASH Ceiling Closure Fraction (CCF_F_single)
    ax_b = fig.add_subplot(gs[1])
    ccf_data = [ccf_df.loc[ccf_df["Scaffolder"] == s, "CCF_F_single"].dropna().values for s in SCAFFOLDERS]
    bp_ccf = ax_b.boxplot(ccf_data, tick_labels=SCAFFOLDERS, patch_artist=True, widths=0.48)
    for patch, s in zip(bp_ccf["boxes"], SCAFFOLDERS):
        patch.set_facecolor(PALETTE[s])
        patch.set_alpha(0.85)
    for median in bp_ccf["medians"]:
        median.set_color("white")
        median.set_linewidth(1.8)
    for idx, vals in enumerate(ccf_data, start=1):
        jitter = np.random.default_rng(42 + idx).normal(0, 0.05, size=len(vals))
        ax_b.scatter(np.full(len(vals), idx) + jitter, vals, color="#0f172a", s=26, alpha=0.75, zorder=4)
    ax_b.axhline(0.0, color="#64748b", linestyle=":", linewidth=1.1, label="Target Baseline (CCF = 0)")
    ax_b.axhline(1.0, color="#15803d", linestyle="--", linewidth=1.2, label="Ch. 7 GSA Ceiling (CCF = 1)")
    ax_b.set_ylabel("Ceiling Closure Fraction, CCF(F_single)")
    ax_b.set_title("B. antiSMASH Single-Contig BGC Ceiling Closure (n = 17)")
    ax_b.legend(loc="lower right", fontsize=8.2)
    ax_b.grid(axis="y", linestyle="--", alpha=0.35)

    fig.savefig(fig_dir / "fig3_bgc_4state_recovery_and_ccf.png")
    plt.close(fig)

    # FIGURE 4: Per-Organism antiSMASH F_single Trajectory & Misassembly Matrix
    fig, axes = plt.subplots(1, 2, figsize=(15.2, 6.2), gridspec_kw={"width_ratios": [1.35, 1.0], "wspace": 0.25})

    ov_sorted = overview_df.sort_values("AS_Ref_F_single", ascending=True)
    orgs_sorted = ov_sorted["organism"].tolist()
    y_idx = np.arange(len(orgs_sorted))

    # Heatmap of fraction of Reference single-contig BGCs recovered (antiSMASH)
    mat_cols = ["AS_Target_F_single", "AS_Medusa_F_single", "AS_MultiCSAR_F_single", "AS_Ragout_F_single", "AS_GSA_F_single"]
    col_labels = ["Target\n(MEGAHIT)", "Medusa", "Multi-CSAR", "Ragout", "Ch. 7 GSA\n(Ceiling)"]
    frac_mat = np.zeros((len(orgs_sorted), len(mat_cols)))
    raw_mat = np.zeros((len(orgs_sorted), len(mat_cols)))
    for i, (_, r) in enumerate(ov_sorted.iterrows()):
        ref_n = max(r["AS_Ref_F_single"], 1)
        for j, c in enumerate(mat_cols):
            val = r[c]
            raw_mat[i, j] = val if pd.notna(val) else np.nan
            frac_mat[i, j] = (val / ref_n) * 100.0 if pd.notna(val) else np.nan

    im = axes[0].imshow(frac_mat, aspect="auto", cmap="YlGnBu", vmin=0, vmax=100)
    axes[0].set_xticks(np.arange(len(col_labels)))
    axes[0].set_xticklabels(col_labels, fontsize=9, fontweight="bold")
    axes[0].set_yticks(y_idx)
    axes[0].set_yticklabels([f"{o.replace('_genomic', '')} (Ref={int(r)})" for o, r in zip(orgs_sorted, ov_sorted["AS_Ref_F_single"])], fontsize=8.5)
    axes[0].set_title("A. antiSMASH Intact Single-Contig BGC Recovery (% of Reference)")
    for i in range(frac_mat.shape[0]):
        for j in range(frac_mat.shape[1]):
            if pd.notna(raw_mat[i, j]):
                txt_color = "white" if frac_mat[i, j] > 58 else "#0f172a"
                axes[0].text(j, i, f"{int(raw_mat[i, j])}\n({frac_mat[i, j]:.0f}%)", ha="center", va="center", fontsize=7.5, color=txt_color, fontweight="bold")
    cbar = fig.colorbar(im, ax=axes[0], fraction=0.032, pad=0.03)
    cbar.set_label("% Reference F_single Recovered", fontsize=8.5)

    # Panel B: Net Delta F_single (Multi-CSAR - Target) vs Guide ANI
    mcs_ccf = ccf_df[ccf_df["Scaffolder"] == "Multi-CSAR"].set_index("organism")
    ani_idx = ani_df.set_index("organism")
    x_ani = [ani_idx.loc[o, "ani_mean"] for o in orgs_sorted]
    y_delta = [mcs_ccf.loc[o, "Delta_F_single_vs_Target"] for o in orgs_sorted]
    sizes = [max(ov_sorted.loc[ov_sorted["organism"] == o, "AS_Ref_F_single"].iloc[0] * 8, 35) for o in orgs_sorted]
    sc = axes[1].scatter(x_ani, y_delta, s=sizes, c=[q_mcs.loc[o, "Misassemblies"] for o in orgs_sorted], cmap="plasma_r", edgecolors="#0f172a", linewidth=0.8, alpha=0.9)
    axes[1].axhline(0, color="#64748b", linestyle="--", linewidth=1.1)
    axes[1].axvline(95.0, color="#dc2626", linestyle=":", linewidth=1.1)
    for o, xa, yd in zip(orgs_sorted, x_ani, y_delta):
        if pd.notna(xa) and (abs(yd) >= 2 or xa < 86):
            axes[1].annotate(o.split("_")[0].split(".")[0], (xa, yd), xytext=(4, 4), textcoords="offset points", fontsize=7.8)
    axes[1].set_xlabel("Mean Guide-Panel ANIm Identity (%)")
    axes[1].set_ylabel("Net Intact BGC Gain: ΔF_single (Multi-CSAR − Target)")
    axes[1].set_title("B. Guide Divergence vs. Net BGC Defragmentation")
    cbar2 = fig.colorbar(sc, ax=axes[1], fraction=0.035, pad=0.03)
    cbar2.set_label("Multi-CSAR Misassemblies", fontsize=8.5)
    axes[1].grid(True, linestyle="--", alpha=0.35)

    fig.savefig(fig_dir / "fig4_organism_heatmap_and_tradeoffs.png")
    plt.close(fig)

    # STANDALONE HTML REPORT (matching scaffolding_target_selection_report.html)
    tot_by_tool = (
        bgc_df.groupby(["mining_tool", "Assembly"])[["F_single", "F_multi", "Partial", "Missed", "Recovered_Total", "Raw_BGCs"]]
        .sum()
        .reindex(pd.MultiIndex.from_product([["antiSMASH", "GECCO", "DeepBGC"], METHODS], names=["mining_tool", "Assembly"]))
        .reset_index()
    )
    tot_by_tool.to_csv(tbl_dir / "bgc_cohort_totals_by_tool.csv", index=False)

    med_ccf = ccf_df.groupby("Scaffolder")[["Delta_F_single_vs_Target", "CCF_F_single", "Delta_Recovered_vs_Target", "CCF_Recovered"]].median().reindex(SCAFFOLDERS).reset_index()

    fig1_b64 = img_to_base64(fig_dir / "fig1_cohort_refinement_and_guide_ani.png")
    fig2_b64 = img_to_base64(fig_dir / "fig2_structural_contiguity_vs_misassembly.png")
    fig3_b64 = img_to_base64(fig_dir / "fig3_bgc_4state_recovery_and_ccf.png")
    fig4_b64 = img_to_base64(fig_dir / "fig4_organism_heatmap_and_tradeoffs.png")

    mc_aunga = float(quast_medians.loc[quast_medians["Assembly"] == "Multi-CSAR", "auNGA_norm"].iloc[0])
    tg_aunga = float(quast_medians.loc[quast_medians["Assembly"] == "Target", "auNGA_norm"].iloc[0])
    aunga_fold = mc_aunga / tg_aunga if tg_aunga > 0 else float("nan")

    tbl_dir = out_dir / "summary_tables"
    extra_sections = []

    fig5_p = fig_dir / "fig5_bgc_class_recovery_breakdown.png"
    fig6_p = fig_dir / "fig6_ccf_stratified_and_correlations.png"
    ccf_strat_p = tbl_dir / "sec8_3_ccf_stratified_summary.csv"
    if fig5_p.exists() and fig6_p.exists() and ccf_strat_p.exists():
        f5_b64 = img_to_base64(fig5_p)
        f6_b64 = img_to_base64(fig6_p)
        ccf_strat_df = pd.read_csv(ccf_strat_p)
        extra_sections.append(f"""
<h2>5. Biosynthetic class stratification and GSA ceiling closure (Section 8.3)</h2>
<div class="fig-box">
  <img src="data:image/png;base64,{f5_b64}" alt="Figure 5">
  <div class="fig-cap"><strong>Figure 5.</strong> Biosynthetic class-stratified intact single-contig BGC recovery (F_single) across antiSMASH and GECCO for Reference, Target, Medusa, Multi-CSAR, and Ragout.</div>
</div>
<div class="fig-box">
  <img src="data:image/png;base64,{f6_b64}" alt="Figure 6">
  <div class="fig-cap"><strong>Figure 6.</strong> (A) Ceiling Closure Fraction (CCF) trajectories across the 14 genomes with GSA headroom (GSA > Target). (B) Scaffold N-gap density versus net change in missed antiSMASH reference BGCs.</div>
</div>
{ccf_strat_df.to_html(index=False, float_format=lambda x: f"{x:.4f}")}
""")

    fig7_p = fig_dir / "fig7_completeness_and_chimera_audit.png"
    fig8_p = fig_dir / "fig8_operational_decision_matrix.png"
    tiers_p = tbl_dir / "sec8_4_completeness_gated_tiers.csv"
    cases_p = tbl_dir / "sec8_4_representative_case_studies.csv"
    if fig7_p.exists() and fig8_p.exists() and tiers_p.exists() and cases_p.exists():
        f7_b64 = img_to_base64(fig7_p)
        f8_b64 = img_to_base64(fig8_p)
        tiers_df = pd.read_csv(tiers_p)
        cases_df = pd.read_csv(cases_p)
        extra_sections.append(f"""
<h2>6. Contig-edge completeness audit and completeness-gated performance (Section 8.4)</h2>
<div class="fig-box">
  <img src="data:image/png;base64,{f7_b64}" alt="Figure 7">
  <div class="fig-cap"><strong>Figure 7.</strong> (A) Contig-edge truncation rates across antiSMASH assemblies (84.0% in Target reduced to 4.5%-6.9% in Multi-CSAR and Medusa). (B) Unmapped and product-mismatched DeepBGC calls across assembly states.</div>
</div>
<div class="fig-box">
  <img src="data:image/png;base64,{f8_b64}" alt="Figure 8">
  <div class="fig-cap"><strong>Figure 8.</strong> (A) Scaffolding gain by input MAG completeness (Target GF ≥ 80% vs. < 80%) and contiguity. (B) Tier-aggregate GSA Ceiling Closure Fraction across completeness tiers.</div>
</div>
{tiers_df.to_html(index=False, float_format=lambda x: f"{x:.4f}" if abs(x) < 1 else f"{x:.2f}")}
{cases_df.to_html(index=False)}
""")
    extra_html = "".join(extra_sections)

    html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>Chapter 8: Reference-Guided Scaffolding Benchmark Report (17 MAGs)</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 0; padding: 28px 42px; background: #f8fafc; color: #0f172a; line-height: 1.55; }}
  h1 {{ color: #1b4332; border-bottom: 3px solid #1b4332; padding-bottom: 10px; margin-bottom: 6px; }}
  h2 {{ color: #1e3a8a; margin-top: 34px; border-bottom: 1px solid #cbd5e1; padding-bottom: 6px; }}
  .subtitle {{ color: #475569; font-size: 0.96rem; margin-bottom: 24px; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 16px; margin: 20px 0 28px 0; }}
  .kpi-card {{ background: white; border: 1px solid #e2e8f0; border-left: 5px solid #1b4332; border-radius: 8px; padding: 14px 16px; box-shadow: 0 1px 3px rgba(0,0,0,0.05); }}
  .kpi-val {{ font-size: 1.55rem; font-weight: 700; color: #0f172a; }}
  .kpi-lbl {{ font-size: 0.82rem; color: #64748b; text-transform: uppercase; letter-spacing: 0.04em; }}
  .fig-box {{ background: white; border: 1px solid #e2e8f0; border-radius: 8px; padding: 16px; margin: 18px 0; box-shadow: 0 1px 3px rgba(0,0,0,0.05); }}
  .fig-box img {{ width: 100%; height: auto; display: block; }}
  .fig-cap {{ font-size: 0.88rem; color: #475569; margin-top: 10px; }}
  table {{ border-collapse: collapse; width: 100%; background: white; margin: 14px 0 24px 0; font-size: 0.85rem; box-shadow: 0 1px 3px rgba(0,0,0,0.05); }}
  th, td {{ border: 1px solid #e2e8f0; padding: 7px 10px; text-align: right; }}
  th {{ background: #1e293b; color: white; font-weight: 600; }}
  td:first-child, th:first-child {{ text-align: left; font-weight: 600; }}
  tr:nth-child(even) {{ background: #f8fafc; }}
</style>
</head>
<body>
<h1>Chapter 8: Reference-Guided Scaffolding Benchmark (17 MAGs)</h1>
<div class="subtitle">Generated {datetime.now().strftime('%Y-%m-%d %H:%M')} | 17 organisms, 5 assembly states (85 assemblies), 3 BGC miners</div>

<div class="kpi-grid">
  <div class="kpi-card"><div class="kpi-lbl">Benchmark Panel</div><div class="kpi-val">17 MAGs (85 Asm)</div><div>108 staged to 17 non-self guide curated</div></div>
  <div class="kpi-card" style="border-left-color:#2563eb;"><div class="kpi-lbl">Multi-CSAR auNGA_norm</div><div class="kpi-val">{mc_aunga:.4f} ({aunga_fold:.1f}×)</div><div>Target median: {tg_aunga:.4f} (EC50: 0.00112)</div></div>
  <div class="kpi-card" style="border-left-color:#15803d;"><div class="kpi-lbl">antiSMASH F_single Gain</div><div class="kpi-val">{int(tot_by_tool[(tot_by_tool['mining_tool']=='antiSMASH') & (tot_by_tool['Assembly']=='Target')]['F_single'].iloc[0])} to {int(tot_by_tool[(tot_by_tool['mining_tool']=='antiSMASH') & (tot_by_tool['Assembly']=='Multi-CSAR')]['F_single'].iloc[0])}</div><div>Multi-CSAR single-contig intact BGCs</div></div>
  <div class="kpi-card" style="border-left-color:#d97706;"><div class="kpi-lbl">Median Guide ANI</div><div class="kpi-val">{ani_df['ani_mean'].median():.2f}%</div><div>Non-self homologous reference panels</div></div>
</div>

<h2>1. Cohort filtering (108 to 17 genomes) and guide divergence (Section 8.2)</h2>
<div class="fig-box">
  <img src="data:image/png;base64,{fig1_b64}" alt="Figure 1">
  <div class="fig-cap"><strong>Figure 1.</strong> (A) Refinement from 165 CAMI2 benchmark bins to 108 coverage-validated trios (Section 8.1) and the 17-organism non-self guide-curated panel (Section 8.2). (B) Mean pairwise ANIm identity between each target ground-truth genome and its recruited non-self guide reference panel.</div>
</div>

<h2>2. Structural contiguity, misassemblies, and gap padding (QUAST v5.3)</h2>
<div class="fig-box">
  <img src="data:image/png;base64,{fig2_b64}" alt="Figure 2">
  <div class="fig-cap"><strong>Figure 2.</strong> (A) Alignment-verified normalized contiguity (auNGA_norm) relative to the Chapter 6 EC50 inflection threshold. (B) Genome fraction retention versus total misassemblies. (C) Artificial N-gap padding density per 100 kbp.</div>
</div>
{quast_medians.to_html(index=False, float_format=lambda x: f"{x:,.4f}" if abs(x) < 10 else f"{x:,.1f}")}

<h2>3. Reference-projected BGC recovery and ceiling closure (BGC-QUAST v1.1.0)</h2>
<div class="fig-box">
  <img src="data:image/png;base64,{fig3_b64}" alt="Figure 3">
  <div class="fig-cap"><strong>Figure 3.</strong> (A) Cohort-wide 4-state reference-projected BGC counts (F_single, F_multi, Partial, Missed) across antiSMASH, GECCO, and DeepBGC. (B) Ceiling Closure Fraction CCF(F_single) benchmarking Medusa, Multi-CSAR, and Ragout between Target and Chapter 7 GSA ceilings.</div>
</div>
{tot_by_tool.to_html(index=False, float_format=lambda x: f"{x:.1f}")}
{med_ccf.to_html(index=False, float_format=lambda x: f"{x:.4f}")}

<h2>4. Per-organism recovery matrix and guide-divergence trade-offs</h2>
<div class="fig-box">
  <img src="data:image/png;base64,{fig4_b64}" alt="Figure 4">
  <div class="fig-cap"><strong>Figure 4.</strong> (A) Per-organism antiSMASH intact single-contig BGC recovery across Target, Medusa, Multi-CSAR, Ragout, and Chapter 7 GSA ceilings. (B) Net intact BGC gain (ΔF_single) versus mean guide-panel ANIm identity and structural misassembly count.</div>
</div>
{overview_df.to_html(index=False)}
{extra_html}
</body>
</html>
"""
    html_path = out_dir / "scaffolding_benchmark_17mags_report.html"
    html_path.write_text(html_content)

    # Print summary tables to stdout
    print("=== [1] QUAST COHORT MEDIANS (17 ORGANISMS) ===")
    print(quast_medians.to_string(index=False))
    print("\n=== [2] BGC-QUAST COHORT TOTALS BY TOOL & ASSEMBLY ===")
    print(tot_by_tool.to_string(index=False))
    print("\n=== [3] MEDIAN CEILING CLOSURE FRACTION (antiSMASH vs. Ch. 7 GSA) ===")
    print(med_ccf.to_string(index=False))
    print("\n=== [4] GUIDE-REFERENCE ANI SUMMARY ===")
    print(ani_df[["organism", "ecosystem", "n_guide_genomes", "ani_mean", "ani_min", "ani_max", "cov_mean"]].to_string(index=False))
    print(f"\nReport successfully generated at: {html_path}")


if __name__ == "__main__":
    main()
