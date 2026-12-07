# Experiment 04: CAMI2 MAG Scaffolding, GSA Ceiling, and BGC Recovery

Benchmarking whether reference-guided genome scaffolding recovers fragmented Biosynthetic Gene Clusters (BGCs) in CAMI2 metagenome-assembled genomes (MAGs) using non-self homologous guide panels.

- Interactive Experiment Page: https://refscaff-bench.github.io/projects/exp-04/
- Documentation Guide: https://refscaff-bench.github.io/docs/experiments/exp_04_mag_bgc_recovery.html
- Core Pipeline: https://github.com/refscaff-bench/core-framework
- Raw Tool Outputs and Benchmark Assemblies (Zenodo): [10.5281/zenodo.24910791](https://doi.org/10.5281/zenodo.24910791) (`antismash/`, `deepbgc/`, `gecco/`, `quast*`, `bgc_quast*`, `pyani_scaffolding/`, and staged FASTAs; 6.0 GB across 7 compressed archives)

## Repository structure

```text
exp-04-mag-bgc-recovery/
├── README.md
├── CITATION.cff
├── LICENSE
├── config/                    # Cohort manifests (108 staged trios and 17-MAG benchmark panel)
├── scripts/                   # Data preparation, BGC mining wrappers, scaffolding, and reporting scripts
├── tutorial/                  # Chapters 1-8 Jupyter notebooks (.ipynb) and compiled PDFs (pdfs/)
├── workflow/                  # Experiment-specific workflow integration directory
└── results/
    ├── bgc_reports/           # Full stage-by-stage reports (Chapters 6-8 HTML dashboards, PNGs, CSVs)
    ├── summary_tables/        # Mirrored Chapter 7-8 CSVs for web portal ingestion
    └── figures/               # Mirrored Chapter 8 benchmark figures (fig1-fig8, 300 DPI)
```

## Study stages and verified metrics

| Stage | Scope | Main metrics |
| :--- | :--- | :--- |
| Chapter 6: Baseline screen | 310 CAMI2 Hard Mode pairs (297 Marine, 13 Plant-Associated; 1,860 GT BGCs) | `EC50 = 1.12e-03`, `EC80 = 3.56e-03` (`auNGA_norm`, `n = 308` BGC-bearing MAGs); 22 severe-loss genomes miss 348/370 BGCs |
| Chapter 7: GSA ceiling and target staging | 310 GT/GSA/MEGAHIT trios filtered to 108 staged targets (`46` Core, `62` Extended) | GSA retains 872 single-contig BGCs vs. 137 in MEGAHIT (`Delta F_single = +735`; `Delta M = +835`); 33 binning-limited bins (`MAG GF < 30%`) excluded |
| Chapter 8: 17-MAG scaffolding benchmark | 17 MAGs (15 Marine, 2 Plant-Associated), 5 assembly states (85 assemblies), 16 non-self guide genomes per MAG (median ANIm 98.12%) | Multi-CSAR raises median `auNGA_norm` 12.6x (`0.0011` to `0.0141`), increases intact antiSMASH `F_single` from 27 to 38 (+40.7%) and GECCO `F_single` from 16 to 29 (+81.3%) with 71.0 median misassemblies (vs. 296.0 for Medusa) and 50.34% median genome fraction |
| Completeness-gated performance | Tier 1 (`GF >= 80%`, `n = 3`), Tier 2 (`50-80%`, `n = 6`), Tier 3 (`< 50%`, `n = 8`) | Both Multi-CSAR and Medusa close 32.35% of the GSA ceiling (`21` to `32` intact antiSMASH BGCs) in Tier 1; Ragout drops median genome fraction to 34.65%, inserts 39,843.96 N's/100 kbp, and raises missed antiSMASH BGCs from 71 to 90 |

## External dependencies

Third-party tools are excluded from this repository. To rerun the full evaluation pipeline from raw assemblies, install:
- `QUAST v5.3`, `antiSMASH v8.0.4`, `GECCO`, `DeepBGC`, `pyANI-plus`, `MeDuSa`, `Multi-CSAR`, and `Ragout`.
- `BGC-QUAST v1.1.0` (expected under `scripts/tools/bgc-quast/` when running `scripts/bgc_analysis/run_bgc_quast*.sh`).

## Tutorials, reports, and citation

- Step-by-step workflow walkthroughs: `tutorial/MAG_study_Chapter1.ipynb` through `tutorial/MAG_study_Chapter8.ipynb` (with prebuilt PDFs in `tutorial/pdfs/`).
- Stage-by-stage report index and metric definitions: `results/bgc_reports/README.md`.
- Raw assemblies and tool outputs: [10.5281/zenodo.24910791](https://doi.org/10.5281/zenodo.24910791).
