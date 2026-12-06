#!/usr/bin/env python3
"""
Select and stage coverage-validated benchmark trios for Chapter 8 genome
scaffolding experiments (Option 3: improvement_priority_score >= 7.5 and
genome_fraction_mag >= 30.0%, excluding cross-strain consensus outliers).

Outputs in --output-dir (default: data/scaffolding_ready):
  - ground_truth/<organism>.fasta
  - gsa/<organism>_gsa.fasta
  - megahit/<organism>_megahit_mag.fasta
  - scaffolding_targets_manifest.csv   (Metadata, FASTA stats, BGC and QUAST metrics)
  - scaffolding_staging_report.log     (Detailed human-readable provenance & audit log)
  - binids.txt                         (All staged BINIDs, ranked by priority score)
  - binids_core.txt                    (Core high-signal subset: priority_score >= 15.0)
  - binids_marine.txt                  (Marine subset)
  - binids_plant_associated.txt        (Plant-associated subset)
"""

from __future__ import annotations

import argparse
import datetime
import re
import shutil
from pathlib import Path
from typing import Dict, Tuple

import pandas as pd


def fasta_stats(fasta_path: Path) -> Tuple[int, int]:
    """Return (contig_count, total_bp) for a FASTA file."""
    contigs = 0
    total_bp = 0
    with fasta_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                contigs += 1
            else:
                total_bp += len(line.strip())
    return contigs, total_bp


def load_camisim_metadata(gsa_base: Path) -> Dict[Tuple[str, str], Dict[str, str]]:
    """
    Parse CAMISIM genome_to_id.tsv and metadata.tsv (if present) to enrich
    manifest rows with original CAMI2 OTU IDs, NCBI TaxIDs, and source paths.
    """
    lookup: Dict[Tuple[str, str], Dict[str, str]] = {}

    for ds, sub in [("marine", "marine_gsa"), ("plant_associated", "plant_associated_gsa")]:
        ds_dir = gsa_base / sub
        g2id = ds_dir / "genome_to_id.tsv"
        meta = ds_dir / "metadata.tsv"

        otu_to_meta: Dict[str, Dict[str, str]] = {}
        if meta.is_file():
            try:
                mdf = pd.read_csv(meta, sep="\t")
                for _, r in mdf.iterrows():
                    oid = str(r.get("genome_ID", r.get("OTU", ""))).strip()
                    if oid:
                        otu_to_meta[oid] = {
                            "cami_otu_id": oid,
                            "ncbi_taxid": str(r.get("NCBI_ID", r.get("taxid", ""))).strip(),
                            "cami_novelty_category": str(r.get("novelty_category", "")).strip(),
                        }
            except Exception:
                pass

        if g2id.is_file():
            try:
                with g2id.open("r", encoding="utf-8", errors="ignore") as fh:
                    for line in fh:
                        parts = line.strip().split("\t")
                        if len(parts) < 2:
                            continue
                        oid, gpath = parts[0].strip(), parts[1].strip()
                        stem = Path(gpath).name
                        for ext in (".fasta.gz", ".fna.gz", ".fa.gz", ".fasta", ".fna", ".fa"):
                            if stem.endswith(ext):
                                stem = stem[: -len(ext)]
                                break
                        norm_stem = stem.replace("-", "_")
                        info = {
                            "cami_otu_id": oid,
                            "ncbi_taxid": otu_to_meta.get(oid, {}).get("ncbi_taxid", ""),
                            "cami_novelty_category": otu_to_meta.get(oid, {}).get("cami_novelty_category", ""),
                            "camisim_source_file": Path(gpath).name,
                        }
                        lookup[(ds, stem)] = info
                        lookup[(ds, norm_stem)] = info
            except Exception:
                pass

    return lookup


def derive_organism_label(dataset: str, bin_id: str, ncbi_taxid: str) -> str:
    """Create a clean human-readable organism/taxon label for downstream reference searches."""
    if dataset == "marine":
        clean = re.sub(r"_genomic$", "", bin_id)
        clean = clean.replace("_strain_", " ").replace("_str_", " ").replace("_", " ")
        return clean.strip()
    if ncbi_taxid and ncbi_taxid.lower() != "nan":
        return f"{bin_id} (NCBI TaxID: {ncbi_taxid})"
    return bin_id


def classify_regime(row: pd.Series) -> str:
    dm = row["diff_missed_rescuable"]
    df1c = row["diff_full_single"]
    if dm >= 5 and df1c >= 5:
        return "Dual_Regime_A_and_B"
    if dm >= 5:
        return "Regime_A_Rescue"
    if df1c >= 5:
        return "Regime_B_Defragmentation"
    return "Combined_Moderate"


def classify_completeness(mag_gf: float) -> str:
    if mag_gf >= 75.0:
        return "High_Completeness (>=75%)"
    if mag_gf >= 50.0:
        return "Moderate_Completeness (50-75%)"
    return "Partial_Completeness (30-50%)"


def main() -> None:
    ap = argparse.ArgumentParser(description="Stage Option 3 scaffolding targets and write cohort metadata manifest.")
    ap.add_argument(
        "--metrics-csv",
        default="results/bgc_reports/ref_state_improvement/all_ecosystems/summary_tables/all_organisms_ref_state_deltas.csv",
    )
    ap.add_argument("--benchmark-base", default="data/benchmark_ready")
    ap.add_argument("--gsa-meta-base", default="data/gsa_assemblies")
    ap.add_argument("--output-dir", default="data/scaffolding_ready")
    ap.add_argument("--min-score", type=float, default=7.5)
    ap.add_argument("--min-mag-gf", type=float, default=30.0)
    ap.add_argument("--core-score", type=float, default=15.0)
    args = ap.parse_args()

    metrics_path = Path(args.metrics_csv)
    bench_base = Path(args.benchmark_base)
    out_dir = Path(args.output_dir)

    if not metrics_path.is_file():
        raise FileNotFoundError(f"Metrics table not found: {metrics_path}")

    df_all = pd.read_csv(metrics_path)
    total_cohort = len(df_all)

    # Step 1: Exclude cross-strain consensus outliers (where MAG contiguity exceeds isolated GSA)
    df_non_inv = df_all[df_all["norm_auNGA_mag"] <= df_all["norm_auNGA_gsa"]].copy()
    n_inverted = total_cohort - len(df_non_inv)

    # Step 2: Apply Priority Score cutoff
    df_score = df_non_inv[df_non_inv["improvement_priority_score"] >= args.min_score].copy()
    n_low_score = len(df_non_inv) - len(df_score)

    # Step 3: Apply MAG Genome Fraction cutoff (exclude binning-limited traps)
    df_selected = df_score[df_score["genome_fraction_mag"] >= args.min_mag_gf].copy()
    df_binning_traps = df_score[df_score["genome_fraction_mag"] < args.min_mag_gf].copy()

    df_selected = df_selected.sort_values(
        by=["improvement_priority_score", "diff_missed_rescuable", "diff_full_single", "genome_fraction_mag"],
        ascending=[False, False, False, False],
    ).reset_index(drop=True)

    if out_dir.exists():
        shutil.rmtree(out_dir)
    for sub in ("ground_truth", "gsa", "megahit"):
        (out_dir / sub).mkdir(parents=True, exist_ok=True)

    camisim_lookup = load_camisim_metadata(Path(args.gsa_meta_base))

    enriched_rows = []
    staged_count = 0

    for rank_idx, row in df_selected.iterrows():
        ds = str(row["dataset"])
        bin_id = str(row["organism"])

        gt_src = bench_base / ds / "ground_truth" / f"{bin_id}.fasta"
        gsa_src = bench_base / ds / "gsa" / f"{bin_id}_gsa.fasta"
        mag_src = bench_base / ds / "megahit" / f"{bin_id}_megahit_mag.fasta"

        if not (gt_src.is_file() and gsa_src.is_file() and mag_src.is_file()):
            raise FileNotFoundError(f"Missing FASTA trio for {ds}/{bin_id}")

        gt_dst = out_dir / "ground_truth" / gt_src.name
        gsa_dst = out_dir / "gsa" / gsa_src.name
        mag_dst = out_dir / "megahit" / mag_src.name

        shutil.copy2(gt_src, gt_dst)
        shutil.copy2(gsa_src, gsa_dst)
        shutil.copy2(mag_src, mag_dst)
        staged_count += 1

        gt_contigs, gt_bp = fasta_stats(gt_dst)
        gsa_contigs, gsa_bp = fasta_stats(gsa_dst)
        mag_contigs, mag_bp = fasta_stats(mag_dst)

        cmeta = camisim_lookup.get((ds, bin_id), {})
        ncbi_taxid = cmeta.get("ncbi_taxid", "")
        organism_label = derive_organism_label(ds, bin_id, ncbi_taxid)
        regime = classify_regime(row)
        comp_band = classify_completeness(float(row["genome_fraction_mag"]))
        bench_slice = "Core_High_Signal" if float(row["improvement_priority_score"]) >= args.core_score else "Extended_Tier"

        enriched_rows.append(
            {
                "priority_rank": rank_idx + 1,
                "dataset": ds,
                "bin_id": bin_id,
                "organism_label": organism_label,
                "ncbi_taxid": ncbi_taxid,
                "cami_otu_id": cmeta.get("cami_otu_id", ""),
                "cami_novelty_category": cmeta.get("cami_novelty_category", ""),
                "benchmark_slice": bench_slice,
                "scaffolding_regime": regime,
                "bin_completeness_band": comp_band,
                "improvement_priority_score": round(float(row["improvement_priority_score"]), 2),
                "improvement_tier": row["improvement_tier"],
                "gt_ref_bgcs": int(row["gt_ref_bgcs"]),
                "gsa_full_single": int(row["gsa_full_single"]),
                "mag_full_single": int(row["mag_full_single"]),
                "diff_full_single": int(row["diff_full_single"]),
                "gsa_full_multi": int(row["gsa_full_multi"]),
                "mag_full_multi": int(row["mag_full_multi"]),
                "gsa_partial": int(row["gsa_partial"]),
                "mag_partial": int(row["mag_partial"]),
                "gsa_missed": int(row["gsa_missed"]),
                "mag_missed": int(row["mag_missed"]),
                "diff_missed_rescuable": int(row["diff_missed_rescuable"]),
                "genome_fraction_gsa_pct": round(float(row["genome_fraction_gsa"]), 3),
                "genome_fraction_mag_pct": round(float(row["genome_fraction_mag"]), 3),
                "auNGA_gt": round(float(row["auNGA_gt"]), 1),
                "auNGA_gsa": round(float(row["auNGA_gsa"]), 1),
                "auNGA_mag": round(float(row["auNGA_mag"]), 1),
                "norm_auNGA_gsa": f"{float(row['norm_auNGA_gsa']):.6e}",
                "norm_auNGA_mag": f"{float(row['norm_auNGA_mag']):.6e}",
                "NGA50_gsa": int(row["NGA50_gsa"]) if pd.notna(row["NGA50_gsa"]) else 0,
                "NGA50_mag": int(row["NGA50_mag"]) if pd.notna(row["NGA50_mag"]) else 0,
                "gt_contigs": gt_contigs,
                "gt_total_bp": gt_bp,
                "gsa_contigs": gsa_contigs,
                "gsa_total_bp": gsa_bp,
                "mag_contigs": mag_contigs,
                "mag_total_bp": mag_bp,
                "mag_to_gt_bp_ratio": round(mag_bp / max(1, gt_bp), 4),
                "rel_gt_fasta": f"ground_truth/{gt_src.name}",
                "rel_gsa_fasta": f"gsa/{gsa_src.name}",
                "rel_mag_fasta": f"megahit/{mag_src.name}",
            }
        )

    manifest_df = pd.DataFrame(enriched_rows)
    manifest_path = out_dir / "scaffolding_targets_manifest.csv"
    manifest_df.to_csv(manifest_path, index=False)

    # Write convenience BINID lists
    (out_dir / "binids.txt").write_text("\n".join(manifest_df["bin_id"]) + "\n", encoding="utf-8")
    core_df = manifest_df[manifest_df["benchmark_slice"] == "Core_High_Signal"]
    (out_dir / "binids_core.txt").write_text("\n".join(core_df["bin_id"]) + "\n", encoding="utf-8")
    (out_dir / "binids_marine.txt").write_text(
        "\n".join(manifest_df[manifest_df["dataset"] == "marine"]["bin_id"]) + "\n", encoding="utf-8"
    )
    (out_dir / "binids_plant_associated.txt").write_text(
        "\n".join(manifest_df[manifest_df["dataset"] == "plant_associated"]["bin_id"]) + "\n", encoding="utf-8"
    )

    # Write provenance and cohort summary log
    timestamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    n_mar = int((manifest_df["dataset"] == "marine").sum())
    n_pa = int((manifest_df["dataset"] == "plant_associated").sum())
    n_core = int((manifest_df["benchmark_slice"] == "Core_High_Signal").sum())
    n_ext = int((manifest_df["benchmark_slice"] == "Extended_Tier").sum())

    regime_counts = manifest_df["scaffolding_regime"].value_counts().to_dict()
    comp_counts = manifest_df["bin_completeness_band"].value_counts().to_dict()

    log_lines = [
        "=" * 94,
        "CHAPTER 7 -> CHAPTER 8 GENOME SCAFFOLDING TARGET SELECTION & STAGING LOG",
        "=" * 94,
        f"Generated Timestamp          : {timestamp}",
        f"Source Metrics Table         : {metrics_path}",
        f"Staged Output Directory      : {out_dir}/",
        f"Selection Rule (Option 3)    : norm_auNGA_mag <= norm_auNGA_gsa",
        f"                               AND improvement_priority_score >= {args.min_score:.1f}",
        f"                               AND genome_fraction_mag >= {args.min_mag_gf:.1f}%",
        "-" * 94,
        "1. COHORT FILTERING FUNNEL",
        "-" * 94,
        f"Total Evaluated Hard Mode Trios                  : {total_cohort}",
        f"  - Excluded Cross-Strain Consensus Outliers     : -{n_inverted} (norm_auNGA_mag > norm_auNGA_gsa)",
        f"  - Excluded Low Priority Score (< {args.min_score:.1f})          : -{n_low_score}",
        f"  - Excluded Binning-Limited Traps (MAG GF < {args.min_mag_gf:.0f}%): -{len(df_binning_traps)}",
        f"FINAL STAGED SCAFFOLDING TARGETS                 : {staged_count} ({n_mar} Marine + {n_pa} Plant-Associated)",
        "-" * 94,
        "2. STAGED COHORT STRATIFICATION SUMMARY",
        "-" * 94,
        f"Benchmark Slices:",
        f"  - Core High-Signal Subset (Score >= {args.core_score:.1f})      : {n_core} organisms (binids_core.txt)",
        f"  - Extended Tier Subset ({args.min_score:.1f} <= Score < {args.core_score:.1f})   : {n_ext} organisms",
        f"Scaffolding Improvement Regimes:",
        f"  - Dual_Regime_A_and_B (ΔM>=5 & ΔF_single>=5)   : {regime_counts.get('Dual_Regime_A_and_B', 0)}",
        f"  - Regime_B_Defragmentation (ΔF_single>=5)      : {regime_counts.get('Regime_B_Defragmentation', 0)}",
        f"  - Regime_A_Rescue (ΔM>=5)                      : {regime_counts.get('Regime_A_Rescue', 0)}",
        f"  - Combined_Moderate (Score>=7.5, split axes)   : {regime_counts.get('Combined_Moderate', 0)}",
        f"MAG Assembly Substrate Completeness:",
        f"  - High_Completeness (>=75% MAG GF)             : {comp_counts.get('High_Completeness (>=75%)', 0)}",
        f"  - Moderate_Completeness (50-75% MAG GF)        : {comp_counts.get('Moderate_Completeness (50-75%)', 0)}",
        f"  - Partial_Completeness (30-50% MAG GF)         : {comp_counts.get('Partial_Completeness (30-50%)', 0)}",
        f"Median GSA Genome Fraction                       : {manifest_df['genome_fraction_gsa_pct'].median():.2f}%",
        f"Median MEGAHIT MAG Genome Fraction               : {manifest_df['genome_fraction_mag_pct'].median():.2f}%",
        f"Total Ground Truth Reference BGCs Covered        : {int(manifest_df['gt_ref_bgcs'].sum())}",
        f"Total Rescuable Missed BGCs (Sum ΔM)             : {int(manifest_df['diff_missed_rescuable'].sum())}",
        f"Total Single-Contig Deficit (Sum ΔF_single)      : {int(manifest_df['diff_full_single'].sum())}",
        "-" * 94,
        "3. TOP 25 RANKED SCAFFOLDING TARGETS (FULL LIST IN scaffolding_targets_manifest.csv)",
        "-" * 94,
        f"{'Rank':<4} {'Dataset':<16} {'BINID':<46} {'Score':>5} {'GT':>3} {'ΔF1C':>4} {'ΔM':>4} {'MAG_GF%':>7} {'MAG_Ctg':>7} {'Regime'}",
    ]

    for _, r in manifest_df.head(25).iterrows():
        log_lines.append(
            f"{int(r['priority_rank']):<4} {r['dataset']:<16} {r['bin_id']:<46} "
            f"{r['improvement_priority_score']:>5.1f} {int(r['gt_ref_bgcs']):>3} "
            f"{int(r['diff_full_single']):>4} {int(r['diff_missed_rescuable']):>4} "
            f"{r['genome_fraction_mag_pct']:>7.2f} {int(r['mag_contigs']):>7} {r['scaffolding_regime']}"
        )

    log_lines.extend(
        [
            "-" * 94,
            f"4. AUDIT OF EXCLUDED BINNING-LIMITED TRAPS (Score >= {args.min_score:.1f} BUT MAG GF < {args.min_mag_gf:.0f}%)",
            "-" * 94,
            f"{'Dataset':<16} {'BINID':<48} {'Score':>5} {'ΔF1C':>4} {'ΔM':>4} {'GSA_GF%':>7} {'MAG_GF%':>7}",
        ]
    )

    df_traps_sorted = df_binning_traps.sort_values(by="improvement_priority_score", ascending=False)
    for _, r in df_traps_sorted.iterrows():
        log_lines.append(
            f"{r['dataset']:<16} {r['organism']:<48} {float(r['improvement_priority_score']):>5.1f} "
            f"{int(r['diff_full_single']):>4} {int(r['diff_missed_rescuable']):>4} "
            f"{float(r['genome_fraction_gsa']):>7.2f} {float(r['genome_fraction_mag']):>7.2f}"
        )

    log_lines.append("=" * 94)

    log_path = out_dir / "scaffolding_staging_report.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    print("\n".join(log_lines))
    print(f"\n[OK] Wrote manifest CSV -> {manifest_path}")
    print(f"[OK] Wrote staging audit log -> {log_path}")


if __name__ == "__main__":
    main()
