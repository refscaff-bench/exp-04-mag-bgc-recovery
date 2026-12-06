#!/usr/bin/env python3
"""Parse and merge BGC-QUAST and Standard QUAST report.tsv outputs."""

from __future__ import annotations

import glob
import os
import shutil
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd


def safe_float(val: Any) -> float:
    """Convert numeric string to float, returning NaN for '-' or invalid values."""
    try:
        return float(val)
    except (ValueError, TypeError):
        return float("nan")


def discover_report_files(root_dir: str) -> List[Tuple[str, str]]:
    """Return sorted (dataset_name, report_tsv_path) pairs.

    Supports both:
      - Single-dataset path: <root>/<organism>/report.tsv
      - Multi-dataset root:  <root>/<dataset>/<organism>/report.tsv
    """
    direct = sorted(glob.glob(os.path.join(root_dir, "*", "report.tsv")))
    if direct:
        ds_name = os.path.basename(os.path.normpath(root_dir))
        return [(ds_name, p) for p in direct]

    nested = sorted(glob.glob(os.path.join(root_dir, "*", "*", "report.tsv")))
    if nested:
        results: List[Tuple[str, str]] = []
        for p in nested:
            ds_name = os.path.basename(os.path.dirname(os.path.dirname(p)))
            results.append((ds_name, p))
        return results

    raise FileNotFoundError(
        f"No report.tsv files found under '{root_dir}' (checked 1-level and 2-level layouts)."
    )


def parse_bgc_quast_report(tsv_path: str, dataset: str) -> List[Dict[str, Any]]:
    """Transpose a 2-column BGC-QUAST report.tsv into reference and MAG records."""
    organism_name = os.path.basename(os.path.dirname(tsv_path))

    with open(tsv_path, "r", encoding="utf-8") as fh:
        lines = [line.rstrip("\n") for line in fh if line.strip()]

    if not lines:
        return []

    header_parts = lines[0].split("\t")
    n_cols = len(header_parts) - 1
    rows: List[Dict[str, Any]] = [
        {"dataset": dataset, "organism": organism_name} for _ in range(n_cols)
    ]

    for line in lines:
        parts = line.split("\t")
        metric = parts[0]
        for col_idx in range(n_cols):
            rows[col_idx][metric] = parts[col_idx + 1] if col_idx + 1 < len(parts) else ""

    for row in rows:
        label = row.pop("file_label", "")
        row["assembly_type"] = "megahit_mag" if label.endswith("_megahit_mag") else "reference"

    return rows


def parse_standard_quast_report(tsv_path: str) -> Dict[str, float]:
    """Extract structural metrics and normalized auNGA from dual-column QUAST report.tsv."""
    if not os.path.isfile(tsv_path):
        return {}

    with open(tsv_path, "r", encoding="utf-8") as fh:
        lines = [line.rstrip("\n") for line in fh if line.strip()]

    if len(lines) < 2:
        return {}

    headers = lines[0].split("\t")
    mag_idx: Optional[int] = None
    ref_idx: Optional[int] = None
    for idx in range(1, len(headers)):
        if headers[idx].endswith("_megahit_mag"):
            mag_idx = idx
        else:
            ref_idx = idx

    if mag_idx is None:
        return {}

    raw_metrics: Dict[str, Tuple[float, float]] = {}
    for line in lines[1:]:
        parts = line.split("\t")
        metric = parts[0]
        mag_val = safe_float(parts[mag_idx]) if mag_idx < len(parts) else float("nan")
        ref_val = (
            safe_float(parts[ref_idx])
            if (ref_idx is not None and ref_idx < len(parts))
            else float("nan")
        )
        raw_metrics[metric] = (mag_val, ref_val)

    mag_aunga, ref_aunga = raw_metrics.get("auNGA", (float("nan"), float("nan")))
    norm_aunga = (
        mag_aunga / ref_aunga
        if (pd.notna(mag_aunga) and pd.notna(ref_aunga) and ref_aunga > 0)
        else float("nan")
    )

    return {
        "quast_contigs": raw_metrics.get("# contigs", (float("nan"), float("nan")))[0],
        "quast_total_length": raw_metrics.get("Total length", (float("nan"), float("nan")))[0],
        "quast_ref_length": raw_metrics.get("Reference length", (float("nan"), float("nan")))[0],
        "quast_n50": raw_metrics.get("N50", (float("nan"), float("nan")))[0],
        "quast_ng50": raw_metrics.get("NG50", (float("nan"), float("nan")))[0],
        "quast_nga50": raw_metrics.get("NGA50", (float("nan"), float("nan")))[0],
        "quast_genome_fraction": raw_metrics.get("Genome fraction (%)", (float("nan"), float("nan")))[0],
        "quast_misassemblies": raw_metrics.get("# misassemblies", (float("nan"), float("nan")))[0],
        "quast_aunga_mag": mag_aunga,
        "quast_aunga_ref": ref_aunga,
        "norm_aunga": norm_aunga,
    }


def merge_all_reports(
    bgc_quast_dir: str,
    merged_csv_path: str,
    quast_dir: Optional[str] = None,
) -> pd.DataFrame:
    """Merge BGC-QUAST reports and join Standard QUAST structural metrics."""
    print("[STEP 1] Merging BGC-QUAST and Standard QUAST reports ...")
    report_entries = discover_report_files(bgc_quast_dir)
    print(f"  Discovered {len(report_entries)} BGC-QUAST report.tsv files.")

    all_rows: List[Dict[str, Any]] = []
    for dataset, tsv_path in report_entries:
        try:
            all_rows.extend(parse_bgc_quast_report(tsv_path, dataset))
        except Exception as exc:
            print(f"  [WARN] Failed parsing {tsv_path}: {exc}")

    df = pd.DataFrame(all_rows)
    skip_cols = {"dataset", "organism", "assembly_type", "Genome mining tool"}
    for col in df.columns:
        if col not in skip_cols:
            df[col] = df[col].apply(safe_float)

    # Join Standard QUAST metrics (including normalized auNGA) if available
    if quast_dir and os.path.isdir(quast_dir):
        quast_rows: List[Dict[str, Any]] = []
        for dataset, organism in df[["dataset", "organism"]].drop_duplicates().itertuples(index=False):
            q_path_nested = os.path.join(quast_dir, dataset, organism, "report.tsv")
            q_path_direct = os.path.join(quast_dir, organism, "report.tsv")
            q_path = q_path_nested if os.path.isfile(q_path_nested) else q_path_direct
            q_metrics = parse_standard_quast_report(q_path)
            if q_metrics:
                q_metrics["dataset"] = dataset
                q_metrics["organism"] = organism
                quast_rows.append(q_metrics)

        if quast_rows:
            df_quast = pd.DataFrame(quast_rows)
            df = df.merge(df_quast, on=["dataset", "organism"], how="left")
            print(f"  Joined Standard QUAST structural metrics for {len(df_quast)} organism pairs.")

    os.makedirs(os.path.dirname(merged_csv_path), exist_ok=True)
    df.to_csv(merged_csv_path, index=False)
    print(f"  Saved merged table -> {merged_csv_path} ({df['organism'].nunique()} organisms)")
    return df


def build_paired_summary(df: pd.DataFrame) -> pd.DataFrame:
    """Create a 1-row-per-organism comparison table joining Reference, MAG, and QUAST metrics."""
    df_ref = df[df["assembly_type"] == "reference"].copy()
    df_mag = df[df["assembly_type"] == "megahit_mag"].copy()

    ref_cols = ["dataset", "organism", "# BGCs", "Total BGC span in bp", "Mean BGC length in bp"]
    ref_cols = [c for c in ref_cols if c in df_ref.columns]
    df_ref_sub = df_ref[ref_cols].rename(
        columns={
            "# BGCs": "ref_bgcs",
            "Total BGC span in bp": "ref_bgc_span_bp",
            "Mean BGC length in bp": "ref_mean_bgc_len",
        }
    )

    mag_rename = {
        "# BGCs": "mag_bgcs",
        "# full ref. BGCs": "full_ref_bgcs",
        "# partial ref. BGCs": "partial_ref_bgcs",
        "# missed ref. BGCs": "missed_ref_bgcs",
        "Ref. BGC recovery rate": "recovery_rate",
        "Total BGC span in bp": "mag_bgc_span_bp",
        "Mean BGC length in bp": "mag_mean_bgc_len",
    }
    paired = df_mag.rename(columns=mag_rename).merge(df_ref_sub, on=["dataset", "organism"], how="left")
    return paired


def filter_interesting_pairs(
    df: pd.DataFrame,
    threshold: int,
    interesting_csv_path: str,
    candidate_list_path: str,
    bgc_quast_dir: str,
    copy_interesting_to: Optional[str] = None,
) -> pd.DataFrame:
    """Select candidate organisms with >= threshold missed reference BGCs."""
    print(f"[STEP 3] Filtering severe-loss candidates (Missed Ref. BGCs >= {threshold}) ...")
    df_mag = df[df["assembly_type"] == "megahit_mag"].copy()
    interesting = df_mag[df_mag["# missed ref. BGCs"] >= threshold].sort_values(
        "# missed ref. BGCs", ascending=False
    )

    candidates = interesting[["dataset", "organism"]].drop_duplicates().to_records(index=False).tolist()
    print(f"  {len(candidates)} organisms pass the filter (Missed Ref. BGCs >= {threshold}):")

    for dataset, org in candidates:
        row = interesting[(interesting["dataset"] == dataset) & (interesting["organism"] == org)].iloc[0]
        missed = int(row["# missed ref. BGCs"])
        rec_rate = row["Ref. BGC recovery rate"]
        norm_aunga = row.get("norm_aunga", float("nan"))
        aunga_str = f" | norm_auNGA: {norm_aunga:.2e}" if pd.notna(norm_aunga) else ""
        print(f"    - [{dataset}] {org:<48} | Missed: {missed:>2} | Recovery: {rec_rate:.2f}{aunga_str}")

        if copy_interesting_to:
            src_nested = os.path.join(bgc_quast_dir, dataset, org)
            src_direct = os.path.join(bgc_quast_dir, org)
            src_dir = src_nested if os.path.isdir(src_nested) else src_direct
            dst_dir = os.path.join(copy_interesting_to, dataset, org)
            if os.path.isdir(src_dir):
                os.makedirs(os.path.dirname(dst_dir), exist_ok=True)
                if os.path.exists(dst_dir):
                    shutil.rmtree(dst_dir)
                shutil.copytree(src_dir, dst_dir)

    cand_set = set(candidates)
    mask = df.apply(lambda r: (r["dataset"], r["organism"]) in cand_set, axis=1)
    df_filtered = df[mask].copy()

    os.makedirs(os.path.dirname(interesting_csv_path), exist_ok=True)
    df_filtered.to_csv(interesting_csv_path, index=False)

    with open(candidate_list_path, "w", encoding="utf-8") as fh:
        for _, org in sorted(candidates, key=lambda x: x[1]):
            fh.write(f"{org}\n")

    print(f"  Saved candidate table -> {interesting_csv_path}")
    print(f"  Saved candidate BINIDs -> {candidate_list_path}")
    return df_filtered


def format_global_summary(df: pd.DataFrame, df_filtered: pd.DataFrame, threshold: int) -> str:
    """Compute and format the global benchmark summary text block."""
    df_ref = df[df["assembly_type"] == "reference"]
    df_mag_filt = df_filtered[df_filtered["assembly_type"] == "megahit_mag"]
    df_ref_filt = df_filtered[df_filtered["assembly_type"] == "reference"]

    datasets = sorted(df_ref["dataset"].unique())
    ds_label = " + ".join(d.upper() for d in datasets)
    n_pairs = df_ref["organism"].nunique()
    total_ref_bgcs = int(df_ref["# BGCs"].sum()) if not df_ref.empty else 0
    avg_bgcs = df_ref["# BGCs"].mean() if not df_ref.empty else 0.0
    med_bgcs = df_ref["# BGCs"].median() if not df_ref.empty else 0.0

    if not df_ref.empty and df_ref["# BGCs"].notna().any():
        max_row = df_ref.loc[df_ref["# BGCs"].idxmax()]
        max_bgcs = int(max_row["# BGCs"])
        max_org = str(max_row["organism"]).replace("_genomic", "").replace("_", " ")
        max_str = f"{max_bgcs} ({max_org})"
    else:
        max_str = "N/A"

    n_cand = df_mag_filt["organism"].nunique()
    cand_missed = int(df_mag_filt["# missed ref. BGCs"].sum()) if not df_mag_filt.empty else 0
    cand_ref_total = int(df_ref_filt["# BGCs"].sum()) if not df_ref_filt.empty else 0

    lines = [
        "-" * 80,
        f"GLOBAL BGC BENCHMARK SUMMARY (CAMI2 {ds_label} - {n_pairs} MATCHED PAIRS)",
        "-" * 80,
        f"Total Organism Pairs Evaluated        : {n_pairs}",
        f"Total Ground Truth BGCs Detected     : {total_ref_bgcs:,}",
        f"Average BGCs Per Reference Genome     : {avg_bgcs:.2f}",
        f"Median BGCs Per Reference Genome      : {med_bgcs:.2f}",
        f"Maximum BGCs in a Single Reference    : {max_str}",
        f"Candidate Organisms with Severe Loss : {n_cand} (Missed Ref. BGCs >= {threshold})",
        f"Total Missed BGCs Across Candidates   : {cand_missed:,} (out of {cand_ref_total:,} Ref. BGCs)",
    ]

    if "norm_aunga" in df_mag_filt.columns and df["norm_aunga"].notna().any():
        med_norm_all = df[df["assembly_type"] == "megahit_mag"]["norm_aunga"].median()
        lines.append(f"Median Normalized auNGA (MAG / Ref)  : {med_norm_all:.6f}")

    lines.append("-" * 80)
    return "\n".join(lines)
