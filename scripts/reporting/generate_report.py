#!/usr/bin/env python3
"""BGC Analysis & Quality Reporting CLI Orchestrator.

Coordinates:
  1. aggregate_metrics.py   -> Merges BGC-QUAST + QUAST reports & filters candidates
  2. plot_bgc_landscape.py  -> Generates pre-filter, structural, and candidate figures
  3. build_html_report.py   -> Renders self-contained HTML dashboard
"""

from __future__ import annotations

import argparse
import os
import sys
import warnings

warnings.filterwarnings("ignore", category=UserWarning)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

from aggregate_metrics import (
    build_paired_summary,
    filter_interesting_pairs,
    format_global_summary,
    merge_all_reports,
)
from build_html_report import build_html_report
from plot_bgc_landscape import generate_postfilter_plots, generate_prefilter_plots


def main() -> None:
    parser = argparse.ArgumentParser(description="BGC Analysis & Quality Reporting Pipeline")
    parser.add_argument(
        "--bgc-quast-dir", "--quast-dir", dest="bgc_quast_dir", default="results/bgc_quast/marine",
        help="BGC-QUAST directory (single dataset e.g. results/bgc_quast/marine or root results/bgc_quast)",
    )
    parser.add_argument(
        "--standard-quast-dir", default="results/quast",
        help="Standard QUAST root directory for structural metrics and normalized auNGA (default: results/quast)",
    )
    parser.add_argument(
        "--output-dir", default="results/bgc_reports/marine",
        help="Output directory for summary tables, figures, and HTML report",
    )
    parser.add_argument(
        "--threshold", type=int, default=10,
        help="Missed reference BGC threshold for candidate selection (default: 10)",
    )
    parser.add_argument(
        "--copy-interesting-to", default=None,
        help="Optional directory to copy raw BGC-QUAST folders for candidate organisms",
    )
    args = parser.parse_args()

    bgc_quast_dir = os.path.abspath(args.bgc_quast_dir)
    std_quast_dir = os.path.abspath(args.standard_quast_dir)
    out_dir = os.path.abspath(args.output_dir)

    summary_dir = os.path.join(out_dir, "summary_tables")
    figures_dir = os.path.join(out_dir, "figures")
    os.makedirs(summary_dir, exist_ok=True)
    os.makedirs(figures_dir, exist_ok=True)

    merged_csv = os.path.join(summary_dir, "merged_bgc_quast_reports.csv")
    paired_csv = os.path.join(summary_dir, "paired_structural_and_bgc_metrics.csv")
    interesting_csv = os.path.join(summary_dir, "interesting_pairs_summary.csv")
    candidate_txt = os.path.join(summary_dir, "candidate_binids.txt")
    summary_txt = os.path.join(summary_dir, "global_summary.txt")
    html_report = os.path.join(out_dir, "report.html")

    print("=" * 80)
    print("  BIOSYNTHETIC GENE CLUSTER (BGC) QUANTITATIVE REPORTING PIPELINE")
    print(f"  BGC-QUAST Input Dir : {bgc_quast_dir}")
    print(f"  Standard QUAST Dir  : {std_quast_dir}")
    print(f"  Output Directory    : {out_dir}")
    print(f"  Candidate Threshold : Missed Ref. BGCs >= {args.threshold}")
    print("=" * 80)

    df = merge_all_reports(bgc_quast_dir, merged_csv, quast_dir=std_quast_dir)
    paired_df = build_paired_summary(df)
    paired_df.to_csv(paired_csv, index=False)

    pre_paths = generate_prefilter_plots(df, figures_dir)

    df_filtered = filter_interesting_pairs(
        df=df,
        threshold=args.threshold,
        interesting_csv_path=interesting_csv,
        candidate_list_path=candidate_txt,
        bgc_quast_dir=bgc_quast_dir,
        copy_interesting_to=args.copy_interesting_to,
    )

    post_paths = generate_postfilter_plots(df, df_filtered, figures_dir, args.threshold)

    build_html_report(df, df_filtered, pre_paths, post_paths, html_report, args.threshold)

    summary_block = format_global_summary(df, df_filtered, args.threshold)
    print("\n" + summary_block + "\n")
    with open(summary_txt, "w", encoding="utf-8") as fh:
        fh.write(summary_block + "\n")


if __name__ == "__main__":
    main()
