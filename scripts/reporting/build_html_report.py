#!/usr/bin/env python3
"""Render standalone HTML dashboard with base64-embedded figures and candidate tables."""

from __future__ import annotations

import base64
import os
from typing import Dict

import pandas as pd


def _image_to_base64(path: str) -> str:
    with open(path, "rb") as fh:
        encoded = base64.b64encode(fh.read()).decode("utf-8")
    return f"data:image/png;base64,{encoded}"


def _embed_img(path: str, alt: str) -> str:
    if not path or not os.path.isfile(path):
        return f"<p><em>{alt}: figure not generated for this subset.</em></p>"
    return f'<img src="{_image_to_base64(path)}" alt="{alt}" loading="lazy"/>'


def build_html_report(
    df: pd.DataFrame,
    df_filtered: pd.DataFrame,
    pre_paths: Dict[str, str],
    post_paths: Dict[str, str],
    html_report_path: str,
    threshold: int,
) -> None:
    """Write self-contained HTML report to disk."""
    print("[STEP 5] Building self-contained HTML report ...")

    df_ref = df[df["assembly_type"] == "reference"]
    df_mag = df[df["assembly_type"] == "megahit_mag"]
    df_mag_filt = df_filtered[df_filtered["assembly_type"] == "megahit_mag"]

    total_orgs = df_ref["organism"].nunique()
    total_ref_bgcs = int(df_ref["# BGCs"].sum()) if not df_ref.empty else 0
    total_mag_bgcs = int(df_mag["# BGCs"].sum()) if not df_mag.empty else 0
    avg_ref_bgcs = df_ref["# BGCs"].mean() if not df_ref.empty else 0.0
    n_interesting = df_mag_filt["organism"].nunique()

    table_rows = []
    df_mag_filt_sorted = df_mag_filt.sort_values("# missed ref. BGCs", ascending=False)
    for _, r in df_mag_filt_sorted.iterrows():
        org = r["organism"]
        ds = r.get("dataset", "")
        clean_name = org.replace("_genomic", "").replace("_", " ")
        ref_row = df_filtered[
            (df_filtered["organism"] == org)
            & (df_filtered["dataset"] == ds)
            & (df_filtered["assembly_type"] == "reference")
        ]
        ref_bgcs = int(ref_row["# BGCs"].iloc[0]) if not ref_row.empty else "N/A"
        mag_bgcs = int(r["# BGCs"]) if pd.notna(r["# BGCs"]) else "N/A"
        missed = int(r["# missed ref. BGCs"]) if pd.notna(r["# missed ref. BGCs"]) else "N/A"
        rec = f"{r['Ref. BGC recovery rate']:.2f}" if pd.notna(r.get("Ref. BGC recovery rate")) else "N/A"
        contigs = int(r["quast_contigs"]) if pd.notna(r.get("quast_contigs")) else "N/A"
        norm_aunga = f"{r['norm_aunga']:.2e}" if pd.notna(r.get("norm_aunga")) else "N/A"

        table_rows.append(
            f"<tr><td>{ds}</td><td><code>{clean_name}</code></td><td>{contigs}</td>"
            f"<td>{norm_aunga}</td><td>{ref_bgcs}</td><td>{mag_bgcs}</td>"
            f"<td style='color:#ff7675;font-weight:bold;'>{missed}</td><td>{rec}</td></tr>"
        )

    table_rows_html = (
        "\n".join(table_rows)
        if table_rows
        else f"<tr><td colspan='8'>No organisms met Missed Ref. BGCs ≥ {threshold}.</td></tr>"
    )

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1.0"/>
<title>BGC Integrity & Structural Fragmentation Report</title>
<style>
  :root {{
    --bg: #0f1117;
    --card-bg: rgba(30, 34, 45, 0.75);
    --border: rgba(255, 255, 255, 0.08);
    --text: #e0e0e0;
    --text-muted: #8b92a5;
  }}
  body {{
    margin: 0; padding: 0; background-color: var(--bg); color: var(--text);
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
  }}
  .container {{ max-width: 1240px; margin: 0 auto; padding: 40px 20px; }}
  h1 {{ font-size: 2.1rem; color: #fff; margin-bottom: 8px; }}
  .subtitle {{ color: var(--text-muted); font-size: 1.05rem; margin-bottom: 30px; }}
  .grid-stats {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 16px; margin-bottom: 40px; }}
  .stat-card {{ background: var(--card-bg); border: 1px solid var(--border); border-radius: 12px; padding: 20px; }}
  .stat-val {{ font-size: 1.9rem; font-weight: 700; color: #00cec9; }}
  .stat-lbl {{ color: var(--text-muted); font-size: 0.9rem; margin-top: 4px; }}
  .section {{ margin-bottom: 50px; }}
  .section h2 {{ font-size: 1.45rem; border-bottom: 1px solid var(--border); padding-bottom: 10px; margin-bottom: 24px; color: #a29bfe; }}
  .plot-card {{ background: var(--card-bg); border: 1px solid var(--border); border-radius: 12px; padding: 20px; margin-bottom: 24px; text-align: center; }}
  .plot-card img {{ max-width: 100%; height: auto; border-radius: 8px; }}
  table {{ width: 100%; border-collapse: collapse; margin-top: 16px; background: var(--card-bg); border-radius: 12px; overflow: hidden; }}
  th, td {{ padding: 12px 14px; text-align: left; border-bottom: 1px solid var(--border); }}
  th {{ background: rgba(108, 92, 231, 0.25); color: #fff; font-weight: 600; }}
  tr:hover {{ background: rgba(255, 255, 255, 0.03); }}
</style>
</head>
<body>
<div class="container">
  <h1>Biosynthetic Gene Cluster (BGC) Integrity Report</h1>
  <div class="subtitle">Secondary metabolite cluster loss across Hard-Mode CAMI2 metagenomic assemblies</div>

  <div class="grid-stats">
    <div class="stat-card"><div class="stat-val">{total_orgs}</div><div class="stat-lbl">Evaluated Pairs</div></div>
    <div class="stat-card"><div class="stat-val">{total_ref_bgcs:,}</div><div class="stat-lbl">Reference BGCs</div></div>
    <div class="stat-card"><div class="stat-val">{total_mag_bgcs:,}</div><div class="stat-lbl">MAG BGCs</div></div>
    <div class="stat-card"><div class="stat-val">{avg_ref_bgcs:.2f}</div><div class="stat-lbl">Avg BGCs / Reference</div></div>
    <div class="stat-card"><div class="stat-val">{n_interesting}</div><div class="stat-lbl">Severe-Loss Candidates (≥ {threshold})</div></div>
  </div>

  <div class="section">
    <h2>1. Cohort BGC counts and assembly fragmentation correlations</h2>
    <div class="plot-card">{_embed_img(pre_paths.get("bgc_count_dist", ""), "BGC Count Distribution")}</div>
    <div class="plot-card">{_embed_img(pre_paths.get("top20_bgc", ""), "Top 20 by BGC Count")}</div>
    <div class="plot-card">{_embed_img(pre_paths.get("bgc_type", ""), "BGC Type Breakdown")}</div>
    <div class="plot-card">{_embed_img(pre_paths.get("ref_vs_mag", ""), "Ref vs MAG Scatter")}</div>
    <div class="plot-card">{_embed_img(pre_paths.get("frag_vs_recovery", ""), "Fragmentation vs Recovery")}</div>
    <div class="plot-card">{_embed_img(pre_paths.get("recovery_rate", ""), "Recovery Rate Distribution")}</div>
    <div class="plot-card">{_embed_img(pre_paths.get("missed_dist", ""), "Missed BGCs Distribution")}</div>
    <div class="plot-card">{_embed_img(pre_paths.get("top30_missed", ""), "Top 30 Missed BGCs")}</div>
    <div class="plot-card">{_embed_img(pre_paths.get("bgc_vs_missed", ""), "BGC Count vs Missed Correlation")}</div>
  </div>

  <div class="section">
    <h2>2. Severe-loss candidate organisms (Missed Ref. BGCs ≥ {threshold})</h2>
    <div class="plot-card">{_embed_img(post_paths.get("summary_table", ""), "Summary Statistics")}</div>
    <div class="plot-card">{_embed_img(post_paths.get("int_missed", ""), "Candidate Missed BGCs")}</div>
    <div class="plot-card">{_embed_img(post_paths.get("int_recovery", ""), "Candidate Recovery Rate")}</div>

    <table>
      <thead>
        <tr>
          <th>Dataset</th>
          <th>Organism</th>
          <th>MAG Contigs</th>
          <th>Norm. auNGA</th>
          <th>Ref # BGCs</th>
          <th>MAG # BGCs</th>
          <th>Missed Ref. BGCs</th>
          <th>Recovery Rate</th>
        </tr>
      </thead>
      <tbody>
        {table_rows_html}
      </tbody>
    </table>
  </div>
</div>
</body>
</html>"""

    os.makedirs(os.path.dirname(html_report_path), exist_ok=True)
    with open(html_report_path, "w", encoding="utf-8") as fh:
        fh.write(html)
    print(f"  Saved HTML report -> {html_report_path}")