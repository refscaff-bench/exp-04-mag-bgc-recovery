#!/usr/bin/env python3
"""
Package tutorial/ notebooks, rendered PDFs, and a chapter index README into a
ZIP archive under results/supervisor_packages/.
"""
import shutil
from pathlib import Path
import zipfile

REPO = Path("/scratch/sigo00004/MAG_Study")
TUTORIAL_DIR = REPO / "tutorial"
OUT_ROOT = REPO / "results/supervisor_packages"
PKG_NAME = "mag_study_tutorial_step_by_step"
STAGE_DIR = OUT_ROOT / PKG_NAME
ZIP_PATH = OUT_ROOT / f"{PKG_NAME}.zip"

if STAGE_DIR.exists():
    shutil.rmtree(STAGE_DIR)
STAGE_DIR.mkdir(parents=True, exist_ok=True)

IGNORE = shutil.ignore_patterns(
    ".ipynb_checkpoints",
    "__pycache__",
    "*.aux",
    "*.log",
    "*.out",
    "*.tex",
    "*.bbl",
    "*.blg",
    "*.toc",
    "*.tmp",
    ".DS_Store",
    ".agents",
    "AGENTS.md",
    "skills-lock.json",
    "ai_audit_reports",
    "*.bak",
)

shutil.copytree(TUTORIAL_DIR, STAGE_DIR / "tutorial", ignore=IGNORE)

readme = """# MAG_Study Step-by-Step Notebooks & Rendered PDFs (`tutorial/`)

## Overview
This archive contains Jupyter notebooks (`MAG_study_Chapter1.ipynb` through `MAG_study_Chapter8.ipynb`) and their rendered PDF exports (`tutorial/pdfs/`). The notebooks cover baseline metagenomic assembly fragmentation, sequencing-depth ceilings, reference-guided scaffolding (Medusa, Multi-CSAR, Ragout), and BGC recovery.

## Archive Structure

mag_study_tutorial_step_by_step/
├── README.md                              # This guide
└── tutorial/
    ├── MAG_study_Chapter1.ipynb ... MAG_study_Chapter8.ipynb
    └── pdfs/                              # Compiled PDF versions of the chapter notebooks (including MAG_study_Chapter8.pdf)

## Chapter index
- Chapters 1–5: Dataset preparation, exploratory checks, and initial MAG/BGC profiling.
- Chapter 6: Baseline short-read fragmentation (MEGAHIT vs. Ground Truth) and contiguity inflection (`auNGA_norm` EC50).
- Chapter 7: Sequencing-depth Gold Standard Assembly (GSA) ceiling analysis and theoretical BGC recovery bounds.
- Chapter 8: Reference-guided scaffolding (Medusa, Multi-CSAR, Ragout) across 17 non-self-guide benchmark MAGs (85 assemblies), `BGC-QUAST` 4-state recovery (`F_single`, `Partial`, `Missed`), Ceiling Closure Fraction (CCF), and completeness-gated (`GF >= 80%`) guidance.
"""
(STAGE_DIR / "README.md").write_text(readme)

if ZIP_PATH.exists():
    ZIP_PATH.unlink()

file_count = 0
with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
    for item in sorted(STAGE_DIR.rglob("*")):
        if item.is_file():
            zf.write(item, arcname=item.relative_to(OUT_ROOT))
            file_count += 1

zip_mb = ZIP_PATH.stat().st_size / (1024 ** 2)
print(f"Tutorial archive ready: {ZIP_PATH}")
print(f"Total archived files  : {file_count}")
print(f"Compressed ZIP size   : {zip_mb:.2f} MB")
