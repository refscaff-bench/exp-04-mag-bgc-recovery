#!/usr/bin/env python3
"""
Section 8.3 BGC recovery analysis:
- Per-organism BGC trajectories & GSA Ceiling Closure Fraction (CCF)
- Paired statistical comparisons (Target vs. Medusa, Multi-CSAR, Ragout)
- Biosynthetic class-stratified recovery (NRPS, PKS, Hybrid, RiPP, Terpene, Other)
- Structural misassembly, N-gap padding, and guide-ANI correlation analysis
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

try:
    from scipy import stats as sp_stats
    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False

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

REPO = Path("/scratch/sigo00004/MAG_Study")
MANIFEST = REPO / "data/scaffolding_benchmark_17mags/cohort_17mags_manifest.tsv"
REP_DIR = REPO / "results/bgc_reports/scaffolding_benchmark_17mags"
TBL_DIR = REP_DIR / "summary_tables"
FIG_DIR = REP_DIR / "figures"

METHODS = ["Reference", "Target", "Medusa", "Multi-CSAR", "Ragout"]
SCAFFOLDERS = ["Medusa", "Multi-CSAR", "Ragout"]
PALETTE = {
    "Reference": "#1b4332",
    "Target": "#6c757d",
    "Medusa": "#d97706",
    "Multi-CSAR": "#2563eb",
    "Ragout": "#dc2626",
}

manifest = pd.read_csv(MANIFEST, sep="\t")
overview = pd.read_csv(TBL_DIR / "cohort_17mags_master_overview.csv")
bgc_long = pd.read_csv(TBL_DIR / "bgc_4state_per_organism_all_tools.csv")
ccf_df = pd.read_csv(TBL_DIR / "antismash_ceiling_closure_fraction.csv")
quast_df = pd.read_csv(TBL_DIR / "quast_per_organism_all_assemblies.csv")
ani_df = pd.read_csv(TBL_DIR / "guide_reference_ani_divergence.csv")

# 1. Print full 17-organism master overview table
print("=== [1] PER-ORGANISM MASTER OVERVIEW (17 GENOMES) ===")
print(overview.to_string(index=False))

# 2. Paired statistical comparisons (Target vs. Scaffolders across 3 miners)
stat_rows = []
for tool in ["antiSMASH", "GECCO", "DeepBGC"]:
    t_sub = bgc_long[bgc_long["mining_tool"] == tool]
    piv = t_sub.pivot(index="organism", columns="Assembly", values=["F_single", "Partial", "Missed", "Recovered_Total", "Raw_BGCs", "Mean_BGC_Length_bp"])
    for metric in ["F_single", "Partial", "Missed", "Recovered_Total", "Raw_BGCs", "Mean_BGC_Length_bp"]:
        tgt_vals = piv[(metric, "Target")]
        for scaf in SCAFFOLDERS:
            sc_vals = piv[(metric, scaf)]
            valid = pd.DataFrame({"tgt": tgt_vals, "sc": sc_vals}).dropna()
            diff = valid["sc"] - valid["tgt"]
            n_improved = int((diff > 0).sum())
            n_worsened = int((diff < 0).sum())
            n_tied = int((diff == 0).sum())
            pval = np.nan
            if HAS_SCIPY and len(valid) >= 5 and (diff != 0).any():
                try:
                    _, pval = sp_stats.wilcoxon(valid["sc"], valid["tgt"])
                except Exception:
                    pval = np.nan
            stat_rows.append({
                "mining_tool": tool,
                "metric": metric,
                "Scaffolder": scaf,
                "Target_sum_or_med": round(valid["tgt"].median() if "Length" in metric else valid["tgt"].sum(), 2),
                "Scaf_sum_or_med": round(valid["sc"].median() if "Length" in metric else valid["sc"].sum(), 2),
                "Delta_sum_or_med": round((valid["sc"].median() - valid["tgt"].median()) if "Length" in metric else (valid["sc"].sum() - valid["tgt"].sum()), 2),
                "Median_per_org_delta": round(diff.median(), 3),
                "Mean_per_org_delta": round(diff.mean(), 3),
                "Improved_orgs": n_improved,
                "Tied_orgs": n_tied,
                "Worsened_orgs": n_worsened,
                "Wilcoxon_p": round(pval, 5) if pd.notna(pval) else np.nan,
            })

stats_df = pd.DataFrame(stat_rows)
stats_df.to_csv(TBL_DIR / "sec8_3_paired_miner_stats.csv", index=False)
print("\n=== [2] PAIRED BGC RECOVERY & MEAN LENGTH STATS (TARGET vs. SCAFFOLDERS) ===")
print(stats_df.to_string(index=False))

# 3. Positive-Gap GSA Ceiling Closure Fraction (CCF) Decomposition
as_piv = overview.copy()
as_piv["GSA_Headroom_F_single"] = as_piv["AS_GSA_F_single"] - as_piv["AS_Target_F_single"]
headroom_orgs = as_piv[as_piv["GSA_Headroom_F_single"] > 0]["organism"].tolist()
saturated_orgs = as_piv[as_piv["GSA_Headroom_F_single"] <= 0]["organism"].tolist()

print(f"\n=== [3] GSA CEILING HEADROOM STRATIFICATION (antiSMASH F_single) ===")
print(f"Organisms with positive GSA headroom (GSA > Target): {len(headroom_orgs)} / 17 -> {headroom_orgs}")
print(f"Organisms already at/above GSA ceiling in Target   : {len(saturated_orgs)} / 17 -> {saturated_orgs}")

ccf_pos = ccf_df[ccf_df["organism"].isin(headroom_orgs)]
ccf_summary_rows = []
for scaf in SCAFFOLDERS:
    sub_all = ccf_df[ccf_df["Scaffolder"] == scaf]
    sub_pos = ccf_pos[ccf_pos["Scaffolder"] == scaf]
    tot_tgt = sub_all["Target_F_single"].sum()
    tot_sc = sub_all["Scaffolder_F_single"].sum()
    tot_gsa = sub_all["GSA_F_single"].sum()
    cohort_ccf = (tot_sc - tot_tgt) / (tot_gsa - tot_tgt) if (tot_gsa - tot_tgt) > 0 else np.nan
    ccf_summary_rows.append({
        "Scaffolder": scaf,
        "Cohort_Sum_Target_F_single": int(tot_tgt),
        "Cohort_Sum_Scaffolder_F_single": int(tot_sc),
        "Cohort_Sum_GSA_F_single": int(tot_gsa),
        "Cohort_Aggregate_CCF_F_single": round(cohort_ccf, 4),
        "Headroom_Cohort_Mean_CCF": round(sub_pos["CCF_F_single"].mean(), 4),
        "Headroom_Cohort_Median_CCF": round(sub_pos["CCF_F_single"].median(), 4),
        "All17_Mean_CCF": round(sub_all["CCF_F_single"].mean(), 4),
    })
ccf_sum_df = pd.DataFrame(ccf_summary_rows)
ccf_sum_df.to_csv(TBL_DIR / "sec8_3_ccf_stratified_summary.csv", index=False)
print(ccf_sum_df.to_string(index=False))

# 4. Biosynthetic Class-Stratified Recovery (antiSMASH & GECCO)
BGC_CLASSES = ["NRPS", "PKS", "hybrid", "RiPP", "terpene", "other"]
class_rows = []
for _, mrow in manifest.iterrows():
    org = mrow["organism"]
    cdf = pd.read_csv(REPO / mrow["bgc_quast_merged"], sep="\t")
    for prefix, tool in [("Antismash", "antiSMASH"), ("Gecco", "GECCO")]:
        for bcls in BGC_CLASSES:
            for asm in METHODS:
                col = f"{prefix}_{asm}"
                if col not in cdf.columns:
                    continue
                def gv(lbl):
                    h = cdf.loc[cdf["file_label"] == lbl, col]
                    return float(pd.to_numeric(h.iloc[0], errors="coerce")) if len(h) and pd.notna(pd.to_numeric(h.iloc[0], errors="coerce")) else 0.0
                fs = gv(f"# full ref. BGCs, single-contig ({bcls})")
                pt = gv(f"# partial ref. BGCs ({bcls})")
                ms = gv(f"# missed ref. BGCs ({bcls})")
                class_rows.append({
                    "organism": org,
                    "mining_tool": tool,
                    "bgc_class": bcls,
                    "Assembly": asm,
                    "F_single": fs,
                    "Partial": pt,
                    "Missed": ms,
                })

class_df = pd.DataFrame(class_rows)
class_tot = (
    class_df.groupby(["mining_tool", "bgc_class", "Assembly"])[["F_single", "Partial", "Missed"]]
    .sum()
    .reindex(pd.MultiIndex.from_product([["antiSMASH", "GECCO"], BGC_CLASSES, METHODS], names=["mining_tool", "bgc_class", "Assembly"]))
    .reset_index()
)
class_tot.to_csv(TBL_DIR / "sec8_3_bgc_class_breakdown.csv", index=False)
print("\n=== [4] BIOSYNTHETIC CLASS-STRATIFIED RECOVERY (antiSMASH & GECCO) ===")
print(class_tot.to_string(index=False))

# 5. Structural & Guide-ANI Correlations with BGC Recovery
corr_rows = []
for scaf in SCAFFOLDERS:
    q_sc = quast_df[quast_df["Assembly"] == scaf].set_index("organism")
    q_tg = quast_df[quast_df["Assembly"] == "Target"].set_index("organism")
    c_sc = ccf_df[ccf_df["Scaffolder"] == scaf].set_index("organism")
    a_sc = ani_df.set_index("organism")

    merged = pd.DataFrame({
        "Delta_F_single": c_sc["Delta_F_single_vs_Target"],
        "Delta_Missed": c_sc["Delta_Missed_vs_Target"],
        "Target_auNGA_norm": q_tg["auNGA_norm"],
        "Scaf_auNGA_norm": q_sc["auNGA_norm"],
        "Scaf_GF_pct": q_sc["Genome_fraction_pct"],
        "Delta_GF_pct": q_sc["Genome_fraction_pct"] - q_tg["Genome_fraction_pct"],
        "Scaf_Misassemblies": q_sc["Misassemblies"],
        "Scaf_Ns_per_100kbp": q_sc["Ns_per_100kbp"],
        "Guide_ANI_mean": a_sc["ani_mean"],
        "Guide_Cov_mean": a_sc["cov_mean"],
    }).dropna()

    for feat in ["Target_auNGA_norm", "Scaf_auNGA_norm", "Scaf_GF_pct", "Delta_GF_pct", "Scaf_Misassemblies", "Scaf_Ns_per_100kbp", "Guide_ANI_mean", "Guide_Cov_mean"]:
        if HAS_SCIPY:
            rho, p_rho = sp_stats.spearmanr(merged[feat], merged["Delta_F_single"])
            rho_m, p_rho_m = sp_stats.spearmanr(merged[feat], merged["Delta_Missed"])
        else:
            rho = merged[feat].corr(merged["Delta_F_single"], method="spearman")
            p_rho = np.nan
            rho_m = merged[feat].corr(merged["Delta_Missed"], method="spearman")
            p_rho_m = np.nan
        corr_rows.append({
            "Scaffolder": scaf,
            "Feature": feat,
            "Spearman_r_vs_Delta_F_single": round(rho, 4),
            "p_Delta_F_single": round(p_rho, 4) if pd.notna(p_rho) else np.nan,
            "Spearman_r_vs_Delta_Missed": round(rho_m, 4),
            "p_Delta_Missed": round(p_rho_m, 4) if pd.notna(p_rho_m) else np.nan,
        })

corr_df = pd.DataFrame(corr_rows)
corr_df.to_csv(TBL_DIR / "sec8_3_feature_correlations.csv", index=False)
print("\n=== [5] SPEARMAN CORRELATIONS WITH BGC DEFRAGMENTATION & CLUSTER LOSS ===")
print(corr_df.to_string(index=False))

# FIGURE 5: Biosynthetic Class-Stratified Recovery (Modular vs. Compact BGCs)
fig, axes = plt.subplots(1, 2, figsize=(14.8, 5.2))
fig.subplots_adjust(wspace=0.26)

for ax, tool in zip(axes, ["antiSMASH", "GECCO"]):
    sub = class_tot[class_tot["mining_tool"] == tool]
    x = np.arange(len(BGC_CLASSES))
    width = 0.16
    for idx, asm in enumerate(METHODS):
        vals = [sub[(sub["bgc_class"] == c) & (sub["Assembly"] == asm)]["F_single"].iloc[0] for c in BGC_CLASSES]
        ax.bar(x + (idx - 2) * width, vals, width=width, color=PALETTE[asm], label=asm)
    ax.set_xticks(x)
    ax.set_xticklabels(["NRPS", "PKS", "Hybrid", "RiPP", "Terpene", "Other"], fontweight="bold")
    ax.set_ylabel("Intact Single-Contig Reference BGCs (F_single)")
    ax.set_title(f"{'A' if tool=='antiSMASH' else 'B'}. {tool} single-contig recovery by biosynthetic class")
    ax.legend(loc="upper right", fontsize=8.5, frameon=True)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

fig.savefig(FIG_DIR / "fig5_bgc_class_recovery_breakdown.png")
plt.close(fig)

# FIGURE 6: Positive-Headroom Trajectory & Ragout Gap-Padding Penalty
fig, axes = plt.subplots(1, 2, figsize=(14.8, 5.2))
fig.subplots_adjust(wspace=0.28)

# Panel A: Trajectory for organisms with GSA > Target headroom
hr_df = overview[overview["organism"].isin(headroom_orgs)].sort_values("AS_Ref_F_single", ascending=True)
y_hr = np.arange(len(hr_df))
axes[0].hlines(y_hr, hr_df["AS_Target_F_single"], hr_df["AS_GSA_F_single"], color="#cbd5e1", linewidth=3.5, zorder=1, label="Target to GSA Ceiling Gap")
axes[0].scatter(hr_df["AS_Target_F_single"], y_hr, color=PALETTE["Target"], s=65, zorder=3, label="Target (MEGAHIT)")
axes[0].scatter(hr_df["AS_Medusa_F_single"], y_hr + 0.12, color=PALETTE["Medusa"], marker="^", s=65, zorder=4, label="Medusa")
axes[0].scatter(hr_df["AS_MultiCSAR_F_single"], y_hr, color=PALETTE["Multi-CSAR"], marker="s", s=65, zorder=5, label="Multi-CSAR")
axes[0].scatter(hr_df["AS_Ragout_F_single"], y_hr - 0.12, color=PALETTE["Ragout"], marker="v", s=65, zorder=4, label="Ragout")
axes[0].scatter(hr_df["AS_GSA_F_single"], y_hr, color="#15803d", marker="D", s=60, zorder=3, label="Ch. 7 GSA Ceiling")
axes[0].set_yticks(y_hr)
axes[0].set_yticklabels([o.replace("_genomic", "") for o in hr_df["organism"]], fontsize=8.8)
axes[0].set_xlabel("antiSMASH Single-Contig Intact BGCs (F_single)")
axes[0].set_title(f"A. Ceiling closure trajectory in headroom cohort (n = {len(hr_df)})")
axes[0].legend(loc="lower right", fontsize=8.0, frameon=True)
axes[0].grid(axis="x", linestyle="--", alpha=0.35)

# Panel B: N-gap padding vs. Delta Missed antiSMASH BGCs across all 3 scaffolders
for scaf in SCAFFOLDERS:
    q_sc = quast_df[quast_df["Assembly"] == scaf].set_index("organism")
    c_sc = ccf_df[ccf_df["Scaffolder"] == scaf].set_index("organism")
    axes[1].scatter(
        q_sc["Ns_per_100kbp"] + 1.0,
        c_sc["Delta_Missed_vs_Target"],
        color=PALETTE[scaf],
        label=scaf,
        s=55,
        alpha=0.85,
        edgecolors="white",
        linewidth=0.5,
    )
axes[1].axhline(0, color="#64748b", linestyle="--", linewidth=1.1)
axes[1].set_xscale("log")
axes[1].set_xlabel("Scaffold N-Gap Density (N's per 100 kbp + 1, log scale)")
axes[1].set_ylabel("Change in Missed Reference BGCs (ΔMissed vs. Target)")
axes[1].set_title("B. Scaffold N-gap density vs. change in missed reference BGCs")
axes[1].legend(loc="upper left", fontsize=8.8, frameon=True)
axes[1].grid(True, linestyle="--", alpha=0.35)

fig.savefig(FIG_DIR / "fig6_ccf_stratified_and_correlations.png")
plt.close(fig)

print("\nSaved Section 8.3 figures and tables successfully.")
