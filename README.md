# RefScaff-Bench Experiment 04: CAMI2 MAG BGC Fragmentation and Scaffolding Recovery

Benchmarking short-read biosynthetic gene cluster (BGC) fragmentation across CAMI2 metagenome-assembled genomes (MAGs) and testing out-of-the-box reference-guided scaffolding with leakage-free homologous guide panels.

- Core pipeline: https://github.com/refscaff-bench/core-framework
- Generated tool outputs (Zenodo Data v1.0.0): https://doi.org/10.5281/zenodo.25458376 (`exp04_top10_chapter2_baseline.tar.gz`, `exp04_ch3_448385_core_v1_outputs.tar.gz`, `DATA_README.md`, `SHA256SUMS.txt`)

## Repository layout

```text
exp-04-mag-bgc-recovery/
├── CITATION.cff
├── LICENSE
├── README.md
├── config/
│   ├── 03_refs.yaml                  # GenBank candidate screening and ANI rules
│   └── 03_scaffolding/               # Portable core-framework v1.0.0 config and sample sheet
├── notebooks/
│   ├── Chapter1.ipynb                # CAMI2 data preparation and triplet selection
│   ├── Chapter2.ipynb                # Baseline BGC fragmentation across 99 triplets
│   ├── Chapter3.ipynb                # Reference panel screening and scaffolding recovery
│   └── pdfs/                         # Compiled PDFs for Chapters 1-3
├── results/
│   ├── 01_triplet_selection/         # Screening tables for 2,279 CAMI2 genomes and 99 triplets
│   ├── 02_bgc_baseline/              # Cohort, class, and per-organism baseline tables
│   ├── 03_reference_selection/       # 99-organism exhaustive GenBank/ANI funnel and cohort manifests
│   └── 03_scaffolding/               # core-framework v1.0.0 tables, plots, provenance, and HTML report
├── scripts/
│   ├── 01_data_prep/                 # Metadata screening and triplet FASTA extraction
│   ├── 02_bgc_baseline/              # antiSMASH v8.0.4, QUAST/BGC-QUAST wrappers, and aggregation
│   └── 03_reference_selection/       # Taxonomic staging, skani/MUMmer filtering, panel collection
└── workflow/
    └── 03_download_refs.smk          # Snakemake workflow for reference panel screening
```

## Benchmark stages and results

| Chapter | Scope | Main metrics |
| :--- | :--- | :--- |
| Chapter 1: Triplet selection | 2,279 CAMI2 genomes (`977` Marine, `894` Plant-Associated, `408` Strain-Madness) screened with `GT < 5`, `GSA < 5`, `MEGAHIT >= 1kb > 100` | `99` verified triplets (`93` Marine, `6` Plant-Associated, `0` Strain-Madness); GSA/GT length ratio `0.9999-1.0000` |
| Chapter 2: BGC baseline | `297` assemblies (`99 x 3`) evaluated with `antiSMASH v8.0.4`, `QUAST v5.3.0`, and GT-anchored `BGC-QUAST v1.1.0` | `683` GT BGCs; GSA retains `681/683` (`99.7%`) intact single-contig BGCs; MEGAHIT drops to `151/683` (`22.1%`, `77.8%` loss vs. GSA) despite `93.52%` median genome fraction (`6,496 bp` median NGA50); `702/850` (`82.6%`) raw MEGAHIT calls sit at contig edges |
| Chapter 3: Reference screening | `99` triplets ranked by `LostF1 = GSA_F1 - MH_F1` and screened exhaustively against `3,569,441` GenBank records (`335,995` Complete/Chromosome, `<= 10` contigs) for `15` guides in `[90.0, 99.0]%` GT ANI | `47` (`47.5%`) `Discarded: GenBank availability (< 15 genus refs)` (`INSUFFICIENT_METADATA`), `40` (`40.4%`) `Discarded: ANI divergence (< 15 in [90, 99]% ANI)` (`INSUFFICIENT_ANI_REFS`), `12` (`12.1%`) `Eligible 15-guide panel ([90.0, 99.0]% GT ANI)` (`COMPLETED`), `0` unprocessed; Rank 3 (`448385.PRJNA28111`, `LostF1 = 18`, `15` guides at `94.73-96.45%` GT ANI) remains the top eligible target |
| Chapter 3: Default scaffolding | `448385.PRJNA28111` (`CAMI2_PANEL_15`, `39` GT BGCs, `21` intact in MEGAHIT) run through `core-framework v1.0.0` (`MeDuSa`, `Multi-CSAR`, `Ragout v2.3` on CLI defaults) | Multi-CSAR and MeDuSa lift intact BGCs from `21` to `30/39` (`CCF = 0.500`), restoring `3/3` NRPS and `3/7` PKS; Multi-CSAR finishes in `7.6 min` (`3.15x` faster than MeDuSa, `20.5x` faster than Ragout) with highest `auNGA_norm` (`0.0472`, `7.4x` MEGAHIT); `0/40` edge-incomplete Multi-CSAR calls still hide `9/39` GT-anchored `Partial` BGCs; Ragout default `include_unplaced: false` drops genome fraction from `99.04%` to `96.80%`, inserts `10,451.7 N's/100 kbp`, and reaches `27/39` (`CCF = 0.333`) |

## Reproducing the workflow

1. Chapter 1 (CAMI2 screening and triplet extraction):

```bash
python3 scripts/01_data_prep/screen_cami2_metadata.py
python3 scripts/01_data_prep/extract_triplets.py
```

2. Chapter 2 (baseline BGC mining and aggregation):

```bash
bash scripts/02_bgc_baseline/run_antismash.sh -j 16 -c 1
bash scripts/02_bgc_baseline/run_bgc_quast.sh -j 8 -c 2
python3 scripts/02_bgc_baseline/aggregate_baseline.py
python3 scripts/02_bgc_baseline/summarize_classes_and_audit.py
```

3. Chapter 3 (reference panel selection and containerized scaffolding):

```bash
snakemake -s workflow/03_download_refs.smk --configfile config/03_refs.yaml --cores 8
refscaff-core-v1 run --config config/03_scaffolding/config.yaml --cores 8 --keep-going
```

## Data availability

- Raw CAMI2 ground-truth, GSA, and MEGAHIT assemblies are distributed by PUBLISSO and the CAMI2 Zenodo records, and guide genomes are obtained from NCBI GenBank (`assembly_summary_genbank.txt`). They are not duplicated here.
- Generated heavy tool outputs (`antiSMASH`, `QUAST`, `BGC-QUAST`, and `core-framework v1.0.0` scaffolds) are archived separately at Zenodo: https://doi.org/10.5281/zenodo.25458376.

## External dependencies

Third-party tools are excluded from this repository. Rerunning from raw inputs requires:
- `Python >= 3.11`, `Snakemake >= 9`, `NCBI datasets`, `skani v0.3.2`, and `MUMmer` (`nucmer`).
- `antiSMASH v8.0.4`, `QUAST v5.3.0`, and `BGC-QUAST v1.1.0` (expected under `scripts/tools/bgc-quast/` when running `scripts/02_bgc_baseline/run_bgc_quast.sh`).
- `refscaff-core-v1` (`core-framework v1.0.0`) container for Chapter 3 scaffolding and evaluation.

## Release notes

### `v1.1.0` (2027-01-01)

Extends the archived Zenodo `v1.0.0` release (`10.5281/zenodo.25458376`) with exhaustive screening across all `99` CAMI2 triplets (`0` unprocessed):
- Removed the 10-organism stopping cap (`exhaustive_screening: true` in `config/03_refs.yaml`) and evaluated the `14` remaining staged triplets (Ranks `65-96`, `LostF1 <= 3`), yielding `2` additional eligible 15-guide panels (`Alteromonas_macleodii_str_Balearic_Sea_AD45_genomic`, `Vibrio_cholerae_strain_Env-390_genomic`) and `12` ANI-divergence discards.
- Preserved raw `final_outcome` codes and appended `status_label` as column 24 in `results/03_reference_selection/reference_panel_manifest.tsv`.
- Added `results/03_reference_selection/selected_eligible_cohort.tsv` (`12` eligible panels) while leaving `selected_top10_cohort.tsv` untouched for `v1.0.0` compatibility.
- Chapter 1, Chapter 2, and Chapter 3 scaffolding results on `448385.PRJNA28111` are unchanged from the immutable Zenodo `v1.0.0` archive.

## Citation

If you use this repository or the archived tool outputs, cite the metadata in `CITATION.cff` and the Zenodo data record `10.5281/zenodo.25458376`.
