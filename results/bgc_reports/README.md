# BGC Benchmark Reports (`results/bgc_reports/`)

This directory holds the aggregated outputs for Chapters 6 to 8 of the CAMI2 MAG scaffolding benchmark. Each stage contains 300-DPI PNG figures (`figures/`), machine-readable CSV/TSV tables (`summary_tables/`), and standalone HTML reports (`*.html`).

## Directory layout

```text
results/bgc_reports/
├── README.md                          # Report directory guide (this file)
├── baseline_gt_vs_megahit/            # Chapter 6: Ground Truth vs. MEGAHIT baseline
│   ├── all_ecosystems/                #   310 Hard Mode pairs (1,860 GT BGCs)
│   ├── marine/                        #   CAMI2 Marine cohort (297 pairs; 1,585 GT BGCs)
│   └── plant_associated/              #   CAMI2 Plant-Associated cohort (13 pairs; 275 GT BGCs)
├── ref_state_improvement/             # Chapter 7.4-7.5: 3-way GT vs. GSA ceiling vs. MEGAHIT
│   ├── all_ecosystems/                #   310 trios (fig0-fig5 + 4-state transition tables)
│   ├── marine/                        #   CAMI2 Marine cohort (297 trios)
│   └── plant_associated/              #   CAMI2 Plant-Associated cohort (13 trios)
├── scaffolding_target_selection/      # Chapter 7.6-7.7: target filtering and cohort audit
│   ├── figures/                       #   4 figures (filtering funnel, selection space, substrate, comparison)
│   ├── summary_tables/                #   Funnel, stratification, Core tier, and excluded-bin CSVs
│   └── scaffolding_target_selection_report.html
└── scaffolding_benchmark_17mags/      # Chapter 8: 17-MAG reference-guided scaffolding benchmark
    ├── figures/                       #   8 figures (fig1-fig8 across Sections 8.2-8.4)
    ├── summary_tables/                #   QUAST, BGC-QUAST, pyANI, CCF, class, and tier CSVs
    └── scaffolding_benchmark_17mags_report.html
```

## Report stages

### 1. `baseline_gt_vs_megahit/` (Chapter 6: baseline BGC loss)
- Scripts: `scripts/reporting/generate_report.py` and `scripts/reporting/plot_critical_regimes.py`.
- Inputs: `results/bgc_quast/{marine,plant_associated}` and `results/quast/{marine,plant_associated}` (`-r = Ground Truth`, query `MEGAHIT`).
- Scope: Quantifies baseline BGC loss across 310 Hard Mode pairs (1,860 Ground Truth BGCs), fits the `EC50` (`1.12e-03`) and `EC80` (`3.56e-03`) normalized `auNGA` thresholds across 308 BGC-bearing genomes, and exports the 22 severe-loss candidates (`Missed Ref. BGCs >= 10`, losing 348 of 370 reference BGCs).

### 2. `ref_state_improvement/` (Chapter 7.4-7.5: 4-state reference decomposition)
- Scripts: `scripts/reporting/generate_ref_state_improvement_report.py` and `scripts/reporting/plot_bgc_state_schema.py`.
- Inputs: `results/bgc_quast_ceiling/{marine,plant_associated}` and `results/quast_ceiling/{marine,plant_associated}` (`-r = Ground Truth`, queries `GSA` and `MEGAHIT`).
- Scope: Projects GSA and MEGAHIT predictions onto Ground Truth coordinates across four mutually exclusive states (`Full Single-Contig`, `Full Multi-Contig`, `Partial`, `Missed`) with 100% count conservation across 1,860 reference BGCs. Separates read-depth dropouts from assembly fragmentation (GSA retains 872 single-contig BGCs vs. 137 in MEGAHIT; 366 missed in GSA vs. 1,201 in MEGAHIT), defines Regime A (`Delta M`) and Regime B (`Delta F_single`), and identifies 18 Marine cross-strain consensus outliers (`norm_auNGA_mag > norm_auNGA_gsa`).

### 3. `scaffolding_target_selection/` (Chapter 7.6-7.7: Chapter 8 target staging)
- Scripts: `scripts/scaffolding/stage_scaffolding_targets.py` and `scripts/reporting/generate_scaffolding_selection_report.py`.
- Inputs: `results/bgc_reports/ref_state_improvement/all_ecosystems/summary_tables/all_organisms_ref_state_deltas.csv` and `data/scaffolding_ready/scaffolding_targets_manifest.csv`.
- Scope: Audits the three-gate selection filter (`norm_auNGA_mag <= norm_auNGA_gsa`, `improvement_priority_score >= 7.5`, `genome_fraction_mag >= 30.0%`), documenting the 108 staged targets (46 Core with `Score >= 15.0` and 62 Extended) and 33 excluded binning-limited bins (`MAG GF < 30%`).

### 4. `scaffolding_benchmark_17mags/` (Chapter 8: 17-MAG scaffolding benchmark)
- Scripts: `scripts/reporting/generate_scaffolding_benchmark_report.py`, `scripts/reporting/analyze_section8_3_bgc_recovery.py`, and `scripts/reporting/analyze_section8_4_failure_audit_and_decision.py`.
- Inputs: `data/scaffolding_benchmark_17mags/cohort_17mags_manifest.tsv` and per-organism QUAST v5.3, BGC-QUAST v1.1.0 (`antiSMASH`, `GECCO`, `DeepBGC`), and `pyANI-plus` outputs across 17 MAGs (15 Marine, 2 Plant-Associated; 5 assembly states, 85 assemblies; 16 non-self homologous guide genomes per organism, median ANIm 98.12%).
- Scope: Evaluates contiguity, misassemblies, N-gap padding, 4-state BGC recovery, biosynthetic class gains, contig-edge truncation, and completeness tiers. Multi-CSAR raises median `auNGA_norm` 12.6x (`0.0011` to `0.0141`), increases antiSMASH `F_single` from 27 to 38 (+40.7%) and GECCO `F_single` from 16 to 29 (+81.3%) with 71.0 median misassemblies (vs. 296.0 for Medusa) while retaining 50.34% median genome fraction (vs. 51.16% in Target). In Tier 1 MAGs (`GF >= 80%`, `n = 3`), both Multi-CSAR and Medusa close 32.35% of the GSA ceiling (21 to 32 intact antiSMASH BGCs), whereas Ragout drops median genome fraction to 34.65%, inserts 39,843.96 N's/100 kbp, and increases missed antiSMASH BGCs from 71 to 90.
