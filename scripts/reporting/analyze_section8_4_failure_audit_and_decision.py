#!/usr/bin/env python3
"""
Section 8.4 Analysis:
- Completeness-gated stratification (High-GF >= 80% vs. Moderate-GF 50-80% vs. Low-GF < 50%)
- antiSMASH contig-edge completeness shift (# BGCs complete vs. incomplete)
- Chimeric / unmapped / product-mismatch audit across Medusa, Multi-CSAR, and Ragout
- Case-study breakdown (448385.PRJNA28111, Vibrio_coralliilyticus_OCN014, Shewanella_baltica_OS223, 720555.PRJNA46075)
- Generates fig7 & fig8 and updates scaffolding_benchmark_17mags_report.html
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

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
quast_df = pd.read_csv(TBL_DIR / "quast_per_organism_all_assemblies.csv")
ccf_df = pd.read_csv(TBL_DIR / "antismash_ceiling_closure_fraction.csv")

# 1. Extract antiSMASH contig-edge completeness (# BGCs complete vs incomplete) & chimera indicators
audit_rows = []
for _, mrow in manifest.iterrows():
    org = mrow["organism"]
    cdf = pd.read_csv(REPO / mrow["bgc_quast_merged"], sep="\t")
    for prefix, tool in [("Antismash", "antiSMASH"), ("Gecco", "GECCO"), ("Deepbgc", "DeepBGC")]:
        for asm in METHODS:
            col = f"{prefix}_{asm}"
            if col not in cdf.columns:
                continue
            def gv(lbl):
                h = cdf.loc[cdf["file_label"] == lbl, col]
                return float(pd.to_numeric(h.iloc[0], errors="coerce")) if len(h) and pd.notna(pd.to_numeric(h.iloc[0], errors="coerce")) else 0.0
            audit_rows.append({
                "organism": org,
                "mining_tool": tool,
                "Assembly": asm,
                "Raw_BGCs": gv("# BGCs"),
                "Complete_Edge_BGCs": gv("# BGCs (complete)"),
                "Incomplete_Edge_BGCs": gv("# BGCs (incomplete)"),
                "F_single": gv("# full ref. BGCs, single-contig"),
                "Partial": gv("# partial ref. BGCs"),
                "Missed": gv("# missed ref. BGCs"),
                "Product_Mismatches": gv("# product type mismatches to ref."),
                "Unmapped_BGCs": gv("# unmapped BGCs to ref."),
            })

audit_df = pd.DataFrame(audit_rows)
audit_df.to_csv(TBL_DIR / "sec8_4_edge_completeness_and_chimera_audit.csv", index=False)

audit_tot = (
    audit_df.groupby(["mining_tool", "Assembly"])[
        ["Raw_BGCs", "Complete_Edge_BGCs", "Incomplete_Edge_BGCs", "F_single", "Partial", "Missed", "Product_Mismatches", "Unmapped_BGCs"]
    ]
    .sum()
    .reindex(pd.MultiIndex.from_product([["antiSMASH", "GECCO", "DeepBGC"], METHODS], names=["mining_tool", "Assembly"]))
    .reset_index()
)
print("=== [1] EDGE COMPLETENESS & UNMAPPED / MISMATCH AUDIT BY TOOL ===")
print(audit_tot.to_string(index=False))

# 2. Completeness-Gated Stratification (Target Genome Fraction Tiers)
def gf_tier(gf):
    if gf >= 80.0:
        return "Tier 1: High Completeness (GF >= 80%)"
    elif gf >= 50.0:
        return "Tier 2: Moderate Completeness (50% <= GF < 80%)"
    else:
        return "Tier 3: Low Completeness (GF < 50%)"

overview["Completeness_Tier"] = overview["Target_GF_pct"].apply(gf_tier)
tier_rows = []
for tier, grp in overview.groupby("Completeness_Tier"):
    n_org = len(grp)
    tgt_fs = grp["AS_Target_F_single"].sum()
    gsa_fs = grp["AS_GSA_F_single"].sum()
    med_fs = grp["AS_Medusa_F_single"].sum()
    mcs_fs = grp["AS_MultiCSAR_F_single"].sum()
    rag_fs = grp["AS_Ragout_F_single"].sum()
    gap = gsa_fs - tgt_fs
    tier_rows.append({
        "Completeness_Tier": tier,
        "N_orgs": n_org,
        "Median_Target_GF_pct": round(grp["Target_GF_pct"].median(), 2),
        "Median_Target_auNGA_norm": round(grp["Target_auNGA_norm"].median(), 5),
        "Median_MultiCSAR_auNGA_norm": round(grp["MultiCSAR_auNGA_norm"].median(), 5),
        "Sum_Target_F_single": int(tgt_fs),
        "Sum_Medusa_F_single": int(med_fs),
        "Sum_MultiCSAR_F_single": int(mcs_fs),
        "Sum_Ragout_F_single": int(rag_fs),
        "Sum_GSA_F_single": int(gsa_fs),
        "Medusa_Tier_CCF_pct": round(((med_fs - tgt_fs) / gap) * 100.0, 2) if gap > 0 else np.nan,
        "MultiCSAR_Tier_CCF_pct": round(((mcs_fs - tgt_fs) / gap) * 100.0, 2) if gap > 0 else np.nan,
        "Ragout_Tier_CCF_pct": round(((rag_fs - tgt_fs) / gap) * 100.0, 2) if gap > 0 else np.nan,
    })

tier_df = pd.DataFrame(tier_rows).sort_values("Completeness_Tier")
tier_df.to_csv(TBL_DIR / "sec8_4_completeness_gated_tiers.csv", index=False)
print("\n=== [2] COMPLETENESS-GATED SCAFFOLDING PERFORMANCE TIERS ===")
print(tier_df.to_string(index=False))

# 3. Representative case-study profiles (4 organisms)
case_orgs = [
    "448385.PRJNA28111",
    "Vibrio_coralliilyticus_OCN014_genomic",
    "Shewanella_baltica_OS223_genomic",
    "720555.PRJNA46075",
]
case_sub = overview[overview["organism"].isin(case_orgs)].copy()
case_sub.to_csv(TBL_DIR / "sec8_4_representative_case_studies.csv", index=False)
print("\n=== [3] REPRESENTATIVE CASE STUDIES ===")
print(case_sub.to_string(index=False))

# FIGURE 7: Contig-Edge Completeness Shift & Unmapped/Mismatch Chimera Audit
fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.0))
fig.subplots_adjust(wspace=0.28)

# Panel A: antiSMASH Complete vs Incomplete Edge BGCs across 5 assembly versions
as_aud = audit_tot[audit_tot["mining_tool"] == "antiSMASH"].set_index("Assembly").reindex(METHODS)
x = np.arange(len(METHODS))
axes[0].bar(x, as_aud["Complete_Edge_BGCs"], width=0.55, color="#15803d", label="Intact Internal BGCs (Not on Contig Edge)")
axes[0].bar(x, as_aud["Incomplete_Edge_BGCs"], width=0.55, bottom=as_aud["Complete_Edge_BGCs"], color="#f59e0b", label="Contig-Edge Truncated BGCs (Incomplete)")
for i, (c_val, inc_val) in enumerate(zip(as_aud["Complete_Edge_BGCs"], as_aud["Incomplete_Edge_BGCs"])):
    tot = c_val + inc_val
    pct_inc = (inc_val / tot * 100.0) if tot > 0 else 0.0
    axes[0].text(i, tot + 3.0, f"{pct_inc:.0f}%\nedge", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
axes[0].set_xticks(x)
axes[0].set_xticklabels(METHODS, fontweight="bold")
axes[0].set_ylim(0, 185)
axes[0].set_ylabel("Total Predicted antiSMASH Regions (17 Genomes)")
axes[0].set_title("A. Contig-edge truncation rates across assemblies (antiSMASH)")
axes[0].legend(loc="upper right", fontsize=8.3, frameon=True)
axes[0].grid(axis="y", linestyle="--", alpha=0.35)

# Panel B: DeepBGC Unmapped & Product-Type Mismatches (Chimera / False-Positive Audit)
db_aud = audit_tot[audit_tot["mining_tool"] == "DeepBGC"].set_index("Assembly").reindex(METHODS)
axes[1].bar(x - 0.18, db_aud["Unmapped_BGCs"], width=0.34, color="#64748b", label="Unmapped Predictions to Reference")
axes[1].bar(x + 0.18, db_aud["Product_Mismatches"], width=0.34, color="#dc2626", label="Product-Class Mismatches to Reference")
for i, (u_val, m_val) in enumerate(zip(db_aud["Unmapped_BGCs"], db_aud["Product_Mismatches"])):
    axes[1].text(i - 0.18, u_val + 40, f"{int(u_val)}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    axes[1].text(i + 0.18, m_val + 40, f"{int(m_val)}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
axes[1].set_xticks(x)
axes[1].set_xticklabels(METHODS, fontweight="bold")
axes[1].set_ylim(0, 3100)
axes[1].set_ylabel("Total Discordant Predictions (17 Genomes)")
axes[1].set_title("B. Unmapped and product-mismatched calls (DeepBGC)")
axes[1].legend(loc="upper right", fontsize=8.3, frameon=True)
axes[1].grid(axis="y", linestyle="--", alpha=0.35)

fig.savefig(FIG_DIR / "fig7_completeness_and_chimera_audit.png")
plt.close(fig)

# FIGURE 8: Completeness-Gated Decision Space (GF vs. auNGA_norm & CCF)
fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.0))
fig.subplots_adjust(wspace=0.28)

# Panel A: Decision Quadrant (Target GF % vs Target auNGA_norm)
mcs_ccf = ccf_df[ccf_df["Scaffolder"] == "Multi-CSAR"].set_index("organism")
for _, r in overview.iterrows():
    org = r["organism"]
    d_fs = mcs_ccf.loc[org, "Delta_F_single_vs_Target"]
    color = "#15803d" if d_fs > 0 else "#64748b"
    size = 140 if d_fs > 0 else 65
    axes[0].scatter(r["Target_GF_pct"], r["Target_auNGA_norm"], s=size, color=color, edgecolors="#0f172a", linewidth=0.9, zorder=4)
    if d_fs > 0 or org in case_orgs:
        axes[0].annotate(
            f"{org.split('_')[0].split('.')[0]} (Δ={int(d_fs):+d})",
            (r["Target_GF_pct"], r["Target_auNGA_norm"]),
            xytext=(6, 4),
            textcoords="offset points",
            fontsize=8.2,
            fontweight="bold" if d_fs > 0 else "normal",
        )

axes[0].axvline(80.0, color="#15803d", linestyle="--", linewidth=1.2, label="Completeness Gate (GF ≥ 80%)")
axes[0].axhline(1.12e-3, color="#dc2626", linestyle=":", linewidth=1.2, label="Ch. 6 EC50 contiguity (1.12e-3)")
axes[0].set_yscale("log")
axes[0].set_xlim(25, 105)
axes[0].set_xlabel("Input MAG completeness (Target Genome Fraction, %)")
axes[0].set_ylabel("Input contiguity (Target auNGA_norm, log scale)")
axes[0].set_title("A. Scaffolding gain by input MAG completeness and contiguity")
axes[0].legend(loc="lower right", fontsize=8.3, frameon=True)
axes[0].grid(True, linestyle="--", alpha=0.35)

# Panel B: Tiered Ceiling Closure Fraction across Completeness Tiers
tiers_plot = tier_df["Completeness_Tier"].tolist()
short_tiers = ["Tier 1: High GF\n(≥ 80%, n=3)", "Tier 2: Moderate GF\n(50–80%, n=6)", "Tier 3: Low GF\n(< 50%, n=8)"]
x_t = np.arange(len(short_tiers))
w = 0.25
for idx, scaf in enumerate(SCAFFOLDERS):
    col_key = "MultiCSAR_Tier_CCF_pct" if scaf == "Multi-CSAR" else f"{scaf}_Tier_CCF_pct"
    vals = tier_df[col_key].fillna(0.0).values
    axes[1].bar(x_t + (idx - 1) * w, vals, width=w, color=PALETTE[scaf], label=scaf)
    for xi, v in zip(x_t + (idx - 1) * w, vals):
        axes[1].text(xi, v + 0.8 if v >= 0 else v - 2.2, f"{v:.1f}%", ha="center", va="bottom" if v >= 0 else "top", fontsize=8.2, fontweight="bold")
axes[1].axhline(0, color="#64748b", linewidth=1.0)
axes[1].set_xticks(x_t)
axes[1].set_xticklabels(short_tiers, fontweight="bold")
axes[1].set_ylim(-6, 52)
axes[1].set_ylabel("Tier aggregate Ceiling Closure Fraction, CCF (%)")
axes[1].set_title("B. GSA ceiling closure stratified by input MAG completeness")
axes[1].legend(loc="upper right", fontsize=8.5, frameon=True)
axes[1].grid(axis="y", linestyle="--", alpha=0.35)

fig.savefig(FIG_DIR / "fig8_operational_decision_matrix.png")
plt.close(fig)

print("\nSaved Section 8.4 figures and tables successfully.")
