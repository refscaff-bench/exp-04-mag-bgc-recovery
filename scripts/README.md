# Pipeline Scripts

Scripts are grouped by workflow stage:

- `data_prep/`: Demultiplex pooled CAMI2 Gold Standard Assemblies into per-organism FASTAs (`demux_gsa.py`).
- `bgc_analysis/`: Parallel `antiSMASH v8.0` runs on Ground Truth/MEGAHIT pairs (`run_antismash.sh`) and GSA bins (`run_antismash_gsa.sh`), plus paired (`run_bgc_quast.sh`) and Ground-Truth-anchored ceiling (`run_bgc_quast_ceiling.sh`) `QUAST` + `BGC-QUAST` evaluations.
- `scaffolding/`: Target selection and trio staging (`stage_scaffolding_targets.py`) and 17-MAG scaffolding benchmark synthesis (`analyze_scaffolding_17mags.py`).
- `reporting/`: Metric aggregation (`aggregate_metrics.py`), cohort and regime plotting (`plot_bgc_landscape.py`, `plot_critical_regimes.py`, `plot_bgc_state_schema.py`), HTML report builders (`build_html_report.py`, `generate_report.py`, `generate_ref_state_improvement_report.py`, `generate_scaffolding_selection_report.py`, `generate_scaffolding_benchmark_report.py`), Section 8.3–8.4 recovery and failure analyses (`analyze_section8_3_bgc_recovery.py`, `analyze_section8_4_failure_audit_and_decision.py`), and supervisor archive packagers (`package_supervisor_bundle.py`, `package_tutorial_bundle.py`).
- `tools/`: Pinned external evaluation software (`bgc-quast` v1.1.0).
