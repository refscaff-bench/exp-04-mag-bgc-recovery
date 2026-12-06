#!/usr/bin/env python3
"""
Chapter 8 Synthesis: Reference-Guided Scaffolding & BGC Recovery (17 MAGs)
Reads isolated files from data/scaffolding_benchmark_17mags/ and results/*_scaffolding/,
cross-links Chapter 7 GSA ceiling baselines, and writes outputs strictly to:
  results/bgc_reports/scaffolding_17mags/chapter8_synthesis/
"""
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path("/scratch/sigo00004/MAG_Study")
MANIFEST = REPO / "data/scaffolding_benchmark_17mags/cohort_17mags_manifest.tsv"
QUAST_ALL = REPO / "results/bgc_reports/scaffolding_17mags/combined_quast_reports.tsv"
BGC_ALL = REPO / "results/bgc_reports/scaffolding_17mags/combined_bgc_reports.tsv"
OUT_DIR = REPO / "results/bgc_reports/scaffolding_17mags/chapter8_synthesis"
OUT_DIR.mkdir(parents=True, exist_ok=True)

manifest = pd.read_csv(MANIFEST, sep="\t")
quast_df = pd.read_csv(QUAST_ALL, sep="\t")
bgc_df = pd.read_csv(BGC_ALL, sep="\t")

# 1. Verify GSA cross-links from Chapter 7
missing_gsa = manifest[(manifest["gsa_fasta"] == "MISSING") | (manifest["gsa_antismash_json"] == "MISSING")]
print(f"Manifest organisms: {len(manifest)} | Missing Chapter 7 GSA links: {len(missing_gsa)}")

# 2. Extract Guide-Reference ANI divergence from pyani_export
ani_rows = []
for _, row in manifest.iterrows():
    org = row["organism"]
    pyani_dir = REPO / row["pyani_dir"]
    ident_files = list(pyani_dir.rglob("*identity*.tsv")) + list(pyani_dir.rglob("*percentage_identity*.tab"))
    mean_ani, min_ani, max_ani, n_refs = np.nan, np.nan, np.nan, 0
    if ident_files:
        mat = pd.read_csv(ident_files[0], sep="\t", index_col=0)
        # Filter comparisons involving Reference vs guide genomes
        ref_cols = [c for c in mat.columns if "Reference" in c or org in c]
        if ref_cols:
            vals = mat[ref_cols[0]].drop(labels=[ref_cols[0]], errors="ignore").dropna().astype(float)
            if vals.max() <= 1.0:
                vals = vals * 100.0
            n_refs = len(vals)
            if n_refs > 0:
                mean_ani, min_ani, max_ani = vals.mean(), vals.min(), vals.max()
    ani_rows.append({
        "Genus": org,
        "ecosystem": row["ecosystem"],
        "n_guide_refs": n_refs,
        "guide_ani_mean": round(mean_ani, 3) if pd.notna(mean_ani) else np.nan,
        "guide_ani_min": round(min_ani, 3) if pd.notna(min_ani) else np.nan,
        "guide_ani_max": round(max_ani, 3) if pd.notna(max_ani) else np.nan,
    })
ani_df = pd.DataFrame(ani_rows)
ani_df.to_csv(OUT_DIR / "guide_reference_ani_summary.csv", index=False)

# 3. Structural QUAST summary with normalized auNGA (auNGA_asm / auNGA_ref)
ref_aunga = quast_df[quast_df["Assembly"] == "Reference"].set_index("Genus")["auNGA"].to_dict()
quast_df["auNGA_norm"] = quast_df.apply(
    lambda r: r["auNGA"] / ref_aunga[r["Genus"]] if ref_aunga.get(r["Genus"], 0) > 0 else np.nan,
    axis=1,
)

q_metrics = [
    "# contigs", "N50", "NGA50", "auNGA", "auNGA_norm",
    "Genome fraction (%)", "# misassemblies", "# scaffold gap ext. mis.",
    "# scaffold gap loc. mis.", "# N's per 100 kbp"
]
order = ["Reference", "Target", "Medusa", "Multi-CSAR", "Ragout"]
q_summary = quast_df.groupby("Assembly")[q_metrics].median().reindex(order).round(4)
q_summary.to_csv(OUT_DIR / "quast_cohort_medians.csv")

# 4. Reference-projected BGC-QUAST 4-state decomposition + Ceiling Closure Fraction (CCF)
state_map = {
    "Full reference BGCs (single-contig)": "F_single",
    "Full reference BGCs (multi-contig)": "F_multi",
    "Partial reference BGCs": "Partial",
    "Missed reference BGCs": "Missed",
    "# BGCs": "Raw_BGCs",
}

records = []
for _, mrow in manifest.iterrows():
    org = mrow["organism"]
    eco = mrow["ecosystem"]
    sub = bgc_df[bgc_df["Genus"] == org]

    # Pull Chapter 7 GSA ceiling BGC-QUAST counts (antiSMASH) if present
    gsa_bq = REPO / f"results/bgc_quast_ceiling/{eco}/{org}/report.tsv"
    gsa_counts = {}
    if gsa_bq.is_file():
        gdf = pd.read_csv(gsa_bq, sep="\t").set_index("file_label")
        gsa_col = [c for c in gdf.columns if c.endswith("_gsa")]
        if gsa_col:
            for raw_lbl, short_lbl in state_map.items():
                if raw_lbl in gdf.index:
                    gsa_counts[short_lbl] = pd.to_numeric(gdf.loc[raw_lbl, gsa_col[0]], errors="coerce")

    for tool_prefix, tool_name in [("Antismash", "antiSMASH"), ("Gecco", "GECCO"), ("Deepbgc", "DeepBGC")]:
        for asm in order:
            col = f"{tool_prefix}_{asm}"
            if col not in sub.columns:
                continue
            vals = {}
            for raw_lbl, short_lbl in state_map.items():
                hit = sub.loc[sub["file_label"] == raw_lbl, col]
                vals[short_lbl] = pd.to_numeric(hit.iloc[0], errors="coerce") if len(hit) else np.nan
            f_s = vals.get("F_single", np.nan)
            f_m = vals.get("F_multi", np.nan)
            part = vals.get("Partial", np.nan)
            miss = vals.get("Missed", np.nan)
            rec = (f_s + f_m + part) if pd.notna(f_s) and pd.notna(part) else np.nan
            records.append({
                "Genus": org,
                "ecosystem": eco,
                "mining_tool": tool_name,
                "Assembly": asm,
                "F_single": f_s,
                "F_multi": f_m,
                "Partial": part,
                "Missed": miss,
                "Recovered_Total": rec,
                "Raw_BGCs": vals.get("Raw_BGCs", np.nan),
                "GSA_F_single": gsa_counts.get("F_single", np.nan) if tool_name == "antiSMASH" else np.nan,
                "GSA_Recovered": (
                    gsa_counts.get("F_single", 0) + gsa_counts.get("F_multi", 0) + gsa_counts.get("Partial", 0)
                ) if tool_name == "antiSMASH" and "F_single" in gsa_counts else np.nan,
            })

long_bgc = pd.DataFrame(records)

# Compute CCF(F_single) and CCF(Recovered_Total) relative to Target baseline and GSA ceiling (antiSMASH)
as_wide = long_bgc[long_bgc["mining_tool"] == "antiSMASH"].pivot(
    index=["Genus", "ecosystem", "GSA_F_single", "GSA_Recovered"],
    columns="Assembly",
    values=["F_single", "Recovered_Total", "Missed"],
).reset_index()

ccf_rows = []
for _, r in as_wide.iterrows():
    org = r[("Genus", "")]
    gsa_fs = r[("GSA_F_single", "")]
    gsa_rec = r[("GSA_Recovered", "")]
    tgt_fs = r[("F_single", "Target")]
    tgt_rec = r[("Recovered_Total", "Target")]

    for scaf in ["Medusa", "Multi-CSAR", "Ragout"]:
        sc_fs = r[("F_single", scaf)]
        sc_rec = r[("Recovered_Total", scaf)]
        denom_fs = gsa_fs - tgt_fs
        denom_rec = gsa_rec - tgt_rec
        ccf_fs = (sc_fs - tgt_fs) / denom_fs if pd.notna(denom_fs) and denom_fs > 0 else np.nan
        ccf_rec = (sc_rec - tgt_rec) / denom_rec if pd.notna(denom_rec) and denom_rec > 0 else np.nan
        ccf_rows.append({
            "Genus": org,
            "ecosystem": r[("ecosystem", "")],
            "Scaffolder": scaf,
            "Target_F_single": tgt_fs,
            "Scaffolder_F_single": sc_fs,
            "GSA_F_single": gsa_fs,
            "CCF_F_single": round(ccf_fs, 4) if pd.notna(ccf_fs) else np.nan,
            "Target_Recovered": tgt_rec,
            "Scaffolder_Recovered": sc_rec,
            "GSA_Recovered": gsa_rec,
            "CCF_Recovered": round(ccf_rec, 4) if pd.notna(ccf_rec) else np.nan,
        })

ccf_df = pd.DataFrame(ccf_rows)
long_bgc.to_csv(OUT_DIR / "bgc_4state_per_organism_all_tools.csv", index=False)
ccf_df.to_csv(OUT_DIR / "antismash_ceiling_closure_fraction.csv", index=False)

print("\n=== 1. QUAST COHORT MEDIANS (17 ORGANISMS) ===")
print(q_summary.to_string())

print("\n=== 2. BGC-QUAST TOTALS ACROSS 17 ORGANISMS BY MINING TOOL ===")
tot_bgc = (
    long_bgc.groupby(["mining_tool", "Assembly"])[["F_single", "Partial", "Missed", "Recovered_Total", "Raw_BGCs"]]
    .sum()
    .reindex(pd.MultiIndex.from_product([["antiSMASH", "GECCO", "DeepBGC"], order]))
)
print(tot_bgc.to_string())

print("\n=== 3. MEDIAN CEILING CLOSURE FRACTION (CCF, antiSMASH vs. Ch. 7 GSA) ===")
print(ccf_df.groupby("Scaffolder")[["CCF_F_single", "CCF_Recovered"]].median().round(4).to_string())
