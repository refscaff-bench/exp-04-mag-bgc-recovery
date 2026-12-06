#!/usr/bin/env python3
"""
Package per-organism antiSMASH BGC-QUAST results across Reference, Target,
Medusa, Multi-CSAR, and Ragout (17 MAGs) into a ZIP archive.
"""
import shutil
from pathlib import Path
import zipfile
import pandas as pd

INCLUDE_FASTAS = False  # Set to True if you also want the 85 standardized .fasta files bundled

REPO = Path("/scratch/sigo00004/MAG_Study")
MANIFEST = REPO / "data/scaffolding_benchmark_17mags/cohort_17mags_manifest.tsv"
REP_DIR = REPO / "results/bgc_reports/scaffolding_benchmark_17mags"
OUT_ROOT = REPO / "results/supervisor_packages"
PKG_NAME = "scaffolding_antismash_bgc_benchmark_17mags"
STAGE_DIR = OUT_ROOT / PKG_NAME
ZIP_PATH = OUT_ROOT / f"{PKG_NAME}.zip"

if STAGE_DIR.exists():
    shutil.rmtree(STAGE_DIR)
STAGE_DIR.mkdir(parents=True, exist_ok=True)

manifest = pd.read_csv(MANIFEST, sep="\t")
METHODS = ["Reference", "Target", "Medusa", "Multi-CSAR", "Ragout"]
IGNORE = shutil.ignore_patterns(
    ".ipynb_checkpoints",
    "__pycache__",
    "*.tmp",
    ".DS_Store",
    ".agents",
    "AGENTS.md",
    "skills-lock.json",
    "ai_audit_reports",
    "*.bak",
)

# 1. Copy standalone HTML report, figures, and summary tables
rep_dst = STAGE_DIR / "01_summary_reports_and_figures"
rep_dst.mkdir(parents=True, exist_ok=True)

html_src = REP_DIR / "scaffolding_benchmark_17mags_report.html"
if html_src.is_file():
    shutil.copy2(html_src, rep_dst / html_src.name)

if (REP_DIR / "figures").is_dir():
    shutil.copytree(REP_DIR / "figures", rep_dst / "figures", ignore=IGNORE)

if (REP_DIR / "summary_tables").is_dir():
    shutil.copytree(REP_DIR / "summary_tables", rep_dst / "summary_tables", ignore=IGNORE)

# 2. Build clean organism-by-organism folders (antiSMASH BGC-QUAST + QUAST + pyANI + antiSMASH JSON/GBK)
org_base = STAGE_DIR / "02_per_organism_results"
org_base.mkdir(parents=True, exist_ok=True)

for _, row in manifest.iterrows():
    org = row["organism"]
    odir = org_base / org
    odir.mkdir(parents=True, exist_ok=True)

    bq_as_src = REPO / f"results/bgc_quast_scaffolding/scaffolding_17mags/{org}/antismash"
    if bq_as_src.is_dir():
        shutil.copytree(bq_as_src, odir / "antismash_bgc_quast", ignore=IGNORE)

    comp_src = REPO / row["bgc_quast_merged"]
    if comp_src.is_file():
        shutil.copy2(comp_src, odir / "comprehensive_bgc_report_all_miners.tsv")

    q_src = REPO / row["quast_report"]
    if q_src.is_file():
        (odir / "quast_structural").mkdir(parents=True, exist_ok=True)
        shutil.copy2(q_src, odir / "quast_structural" / "quast_report.tsv")
        transposed = q_src.parent / "transposed_report.tsv"
        if transposed.is_file():
            shutil.copy2(transposed, odir / "quast_structural" / "quast_transposed_report.tsv")

    pyani_src = REPO / row["pyani_dir"]
    if pyani_src.is_dir():
        (odir / "pyani_guide_divergence").mkdir(parents=True, exist_ok=True)
        for fname in ["ANIm_identity.tsv", "ANIm_query_cov.tsv", "ANIm_hadamard.tsv"]:
            f_src = pyani_src / fname
            if f_src.is_file():
                shutil.copy2(f_src, odir / "pyani_guide_divergence" / fname)

    as_dst = odir / "antismash_predictions"
    for m in METHODS:
        m_src = REPO / row["antismash_dir"] / m
        if m_src.is_dir():
            m_dst = as_dst / m
            m_dst.mkdir(parents=True, exist_ok=True)
            for ext in ("*.json", "*.gbk"):
                for f in m_src.glob(ext):
                    shutil.copy2(f, m_dst / f.name)

    if INCLUDE_FASTAS:
        fa_dst = odir / "standardized_fastas"
        fa_dst.mkdir(parents=True, exist_ok=True)
        for m in METHODS:
            fa_src = REPO / f"data/scaffolding_benchmark_17mags/standardized_fastas/{org}/{m}.fasta"
            if fa_src.is_file():
                shutil.copy2(fa_src, fa_dst / f"{m}.fasta")

# 3. Copy clean cohort manifest & organism list
man_dst = STAGE_DIR / "03_cohort_manifest"
man_dst.mkdir(parents=True, exist_ok=True)
shutil.copy2(MANIFEST, man_dst / "cohort_17mags_manifest.tsv")
shutil.copy2(REPO / "data/scaffolding_benchmark_17mags/organisms.txt", man_dst / "organisms.txt")

# 4. Write archive README.md
readme = """# Reference-Guided Scaffolding & antiSMASH BGC Recovery Benchmark (17 MAGs)

## Overview
This archive contains per-organism results, summary tables, figures, and the HTML report evaluating reference-guided scaffolding (Medusa, Multi-CSAR, Ragout) against un-scaffolded MEGAHIT bins (Target), Ground Truth chromosomes (Reference), and sequencing-depth ceilings (GSA).

- Cohort: 17 CAMI2 benchmark genomes (15 Marine, 2 Plant-Associated) selected from 108 staged trios using non-self guide reference panels (16 homologous guide genomes per organism; median ANIm = 98.12%).
- Assemblies evaluated per organism (5):
  1. Reference: Complete Ground Truth genome
  2. Target: Fragmented short-read MAG bin (MEGAHIT)
  3. Medusa: Graph-based multi-reference scaffolder
  4. Multi-CSAR: Multiple-reference synteny block chaining scaffolder
  5. Ragout: Hierarchical breakpoint-graph scaffolder

## Directory Guide

scaffolding_antismash_bgc_benchmark_17mags/
├── README.md                                      # This guide
├── 01_summary_reports_and_figures/
│   ├── scaffolding_benchmark_17mags_report.html   # Self-contained visual report (open in any browser)
│   ├── figures/                                   # PNG figures (fig1 - fig8)
│   └── summary_tables/                            # Cohort-wide & per-organism CSV tables
│       ├── cohort_17mags_master_overview.csv      # One-row-per-organism master table (QUAST + ANI + antiSMASH F_single)
│       ├── antismash_ceiling_closure_fraction.csv # Per-organism Ceiling Closure Fraction (CCF) vs. Target & GSA
│       ├── bgc_4state_per_organism_all_tools.csv  # Per-organism 4-state BGC recovery (antiSMASH, GECCO, DeepBGC)
│       ├── sec8_3_bgc_class_breakdown.csv         # NRPS, PKS, Hybrid, RiPP, Terpene, Other recovery breakdown
│       ├── sec8_4_completeness_gated_tiers.csv    # Performance stratified by input MAG Genome Fraction (<50%, 50-80%, >=80%)
│       └── quast_per_organism_all_assemblies.csv  # Full QUAST structural metrics per organism & assembly
├── 02_per_organism_results/
│   └── <organism_id>/                             # Dedicated folder for each of the 17 benchmark genomes
│       ├── antismash_bgc_quast/                   # BGC-QUAST compare-to-reference evaluation (report.tsv, plots, alignments)
│       ├── comprehensive_bgc_report_all_miners.tsv# Side-by-side antiSMASH, GECCO & DeepBGC BGC-QUAST table
│       ├── quast_structural/                      # QUAST v5.3 structural report (-r = Reference)
│       ├── pyani_guide_divergence/                # Pairwise ANIm identity & coverage matrices for the 16 guide genomes
│       └── antismash_predictions/                 # antiSMASH .json and .gbk outputs for Reference, Target, Medusa, Multi-CSAR, Ragout
└── 03_cohort_manifest/
    ├── cohort_17mags_manifest.tsv                 # Master path mapping table
    └── organisms.txt                              # List of all 17 organism IDs

## Summary of antiSMASH reference BGC recovery

1. Intact single-contig BGC recovery (`F_single`):
   Across 151 Ground Truth reference BGCs, Target bins recover 27 (17.9%) on a single contig and 53 (35.1%) as Partial fragments, with 71 Missed. Medusa and Multi-CSAR increase `F_single` to 39 (+44.4%) and 38 (+40.7%). Both tools reduce Partial fragments (53 -> 38-39), increase median BGC length 5.7x (4.38 kb -> 24.92 kb), and reduce contig-edge truncation flags by 93%-95% (84.0% -> 4.5%-6.9%). By contrast, Ragout drops sequence (34.65% median genome fraction vs. 51.16% in Target) and inserts N-gaps (39,844 N's/100 kbp), which increases Missed antiSMASH BGCs from 71 to 90 (+26.8%).

2. Scaffolder comparison (`Multi-CSAR` > `Medusa` >> `Ragout`):
   Multi-CSAR achieves similar intact BGC recovery to Medusa (38 vs. 39 in antiSMASH; 29 vs. 29 in GECCO), with 76.0% fewer median structural misassemblies (71.0 vs. 296.0) and 98.4% retention of input Target sequence.

3. Completeness dependence (`Genome Fraction >= 80%`):
   Reference-guided scaffolding reorders existing contigs and cannot reconstruct unbinned sequence. In high-completeness MAGs (Target GF >= 80%, n = 3), Multi-CSAR and Medusa close 32.35% of the gap to the GSA ceiling (21 -> 32 intact BGCs; in Sorangium cellulosum `448385.PRJNA28111`, intact BGCs increase from 21 to 30, 50.0% CCF). In moderate- and low-completeness MAGs (GF < 80%, n = 14), missing core biosynthetic genes prevent recovery of additional intact clusters (Tier CCF = 0.00% for Multi-CSAR).
"""
(STAGE_DIR / "README.md").write_text(readme)

# 5. Create compressed ZIP archive
if ZIP_PATH.exists():
    ZIP_PATH.unlink()

file_count = 0
with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
    for item in sorted(STAGE_DIR.rglob("*")):
        if item.is_file():
            zf.write(item, arcname=item.relative_to(OUT_ROOT))
            file_count += 1

zip_mb = ZIP_PATH.stat().st_size / (1024 ** 2)
print(f"Supervisor archive ready: {ZIP_PATH}")
print(f"Total archived files    : {file_count}")
print(f"Compressed ZIP size     : {zip_mb:.2f} MB")
