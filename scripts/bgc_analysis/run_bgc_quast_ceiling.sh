#!/usr/bin/env bash
# Run QUAST v5.3 and BGC-QUAST v1.1.0 with GSA bins and MEGAHIT MAGs aligned to
# the same Ground Truth reference (-r) to produce a 3-column ceiling comparison.

set -euo pipefail

BENCH_DIR="data/benchmark_ready/marine"
AS_DIR="results/antismash/marine"
QUAST_OUT="results/quast_ceiling/marine"
BGC_QUAST_OUT="results/bgc_quast_ceiling/marine"

TOTAL_CORES="$(nproc 2>/dev/null || echo 16)"
CPUS_PER_JOB=2
JOBS=$(( TOTAL_CORES / CPUS_PER_JOB ))
[[ "$JOBS" -lt 1 ]] && JOBS=1

SUBSET=0
FORCE=0
DRY_RUN=0

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
BGC_QUAST_PY="$REPO_ROOT/scripts/tools/bgc-quast/bgc-quast.py"

CONDA_ENV_DIR="/scratch/sigo00004/storage/conda_envs/bgc_quast_env"
CONDA_ENV_BIN="$CONDA_ENV_DIR/bin"
QUAST_PY="$CONDA_ENV_BIN/quast.py"
BGC_PYTHON="$CONDA_ENV_BIN/python"

usage() {
    cat << EOF
Usage: $(basename "$0") [OPTIONS]

Options:
  -i, --benchmark-dir DIR    Dataset benchmark dir with ground_truth/, gsa/, megahit/
                             (default: ${BENCH_DIR})
  -a, --antismash-dir DIR    Directory containing antiSMASH results (default: ${AS_DIR})
  -o, --quast-out DIR        Output directory for standard QUAST (default: ${QUAST_OUT})
  -b, --bgc-quast-out DIR    Output directory for BGC-QUAST (default: ${BGC_QUAST_OUT})
  -j, --jobs NUM             Number of parallel organism workers (default: ${JOBS})
  -c, --cpus-per-job NUM     CPU threads per worker (default: ${CPUS_PER_JOB})
  -s, --subset NUM           Run only on the first NUM matched trios (default: all)
  -f, --force                Re-run and overwrite existing completed outputs
  -d, --dry-run              Validate inputs and print execution plan without running
  -h, --help                 Display this help message and exit
EOF
    exit 0
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--benchmark-dir) BENCH_DIR="$2"; shift 2 ;;
        -a|--antismash-dir) AS_DIR="$2"; shift 2 ;;
        -o|--quast-out)     QUAST_OUT="$2"; shift 2 ;;
        -b|--bgc-quast-out) BGC_QUAST_OUT="$2"; shift 2 ;;
        -j|--jobs)          JOBS="$2"; shift 2 ;;
        -c|--cpus-per-job)  CPUS_PER_JOB="$2"; shift 2 ;;
        -s|--subset)        SUBSET="$2"; shift 2 ;;
        -f|--force)         FORCE=1; shift ;;
        -d|--dry-run)       DRY_RUN=1; shift ;;
        -h|--help)          usage ;;
        *)                  echo "ERROR: Unknown option: $1" >&2; usage ;;
    esac
done

if [[ ! -x "$QUAST_PY" ]]; then
    echo "ERROR: Required QUAST binary not found at '$QUAST_PY'." >&2
    exit 1
fi
export PATH="$CONDA_ENV_BIN:$PATH"

QUAST_VERSION="$("$QUAST_PY" --version 2>&1 | head -n 1)"
if [[ ! "$QUAST_VERSION" =~ 5\.3 ]]; then
    echo "ERROR: QUAST version must be 5.3.x, but '$QUAST_PY' reported: '$QUAST_VERSION'." >&2
    exit 1
fi

if [[ ! -x "$BGC_PYTHON" || ! -f "$BGC_QUAST_PY" ]]; then
    echo "ERROR: Missing Python or BGC-QUAST script." >&2
    exit 1
fi

GT_DIR="$BENCH_DIR/ground_truth"
GSA_DIR="$BENCH_DIR/gsa"
MAG_DIR="$BENCH_DIR/megahit"

if [[ ! -d "$GT_DIR" || ! -d "$GSA_DIR" || ! -d "$MAG_DIR" ]]; then
    echo "ERROR: Missing ground_truth, gsa, or megahit directory under '$BENCH_DIR'." >&2
    exit 1
fi

TIMESTAMP="$(date +%Y%m%d_%H%M%S)"
LOG_DIR="$BGC_QUAST_OUT/logs"
WORKER_LOG_DIR="$LOG_DIR/per_organism"
STATUS_DIR="$LOG_DIR/status_${TIMESTAMP}"
PROV_DIR="$LOG_DIR/provenance_${TIMESTAMP}"
MASTER_LOG="$LOG_DIR/pipeline_${TIMESTAMP}.log"
SUMMARY_TSV="$LOG_DIR/run_summary_${TIMESTAMP}.tsv"

mkdir -p "$QUAST_OUT" "$BGC_QUAST_OUT" "$WORKER_LOG_DIR" "$STATUS_DIR" "$PROV_DIR"
BGC_QUAST_VERSION="$(cat "$REPO_ROOT/scripts/tools/bgc-quast/VERSION.txt" 2>/dev/null || echo 'unknown')"

{
    echo "timestamp=${TIMESTAMP}"
    echo "hostname=$(hostname)"
    echo "git_commit=$(git -C "$REPO_ROOT" rev-parse --short HEAD 2>/dev/null || echo 'N/A')"
    echo "quast_version=${QUAST_VERSION}"
    echo "bgc_quast_version=${BGC_QUAST_VERSION}"
    echo "benchmark_dir=${BENCH_DIR}"
    echo "antismash_dir=${AS_DIR}"
    echo "quast_out=${QUAST_OUT}"
    echo "bgc_quast_out=${BGC_QUAST_OUT}"
    echo "jobs=${JOBS}"
    echo "cpus_per_job=${CPUS_PER_JOB}"
} > "$PROV_DIR/run_metadata.env"

log_msg() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$MASTER_LOG"
}

RAW_MANIFEST="$PROV_DIR/raw_trios.tsv"
MANIFEST="$PROV_DIR/matched_trios.tsv"
: > "$RAW_MANIFEST"

missing_inputs=0
for gt_fasta in "$GT_DIR"/*.fasta; do
    [[ -f "$gt_fasta" ]] || continue
    bin_id="$(basename "$gt_fasta" .fasta)"

    gsa_fasta="$GSA_DIR/${bin_id}_gsa.fasta"
    mag_fasta="$MAG_DIR/${bin_id}_megahit_mag.fasta"

    gt_json="$AS_DIR/ground_truth/$bin_id/$bin_id.json"
    gsa_json="$AS_DIR/gsa/${bin_id}_gsa/${bin_id}_gsa.json"
    mag_json="$AS_DIR/megahit/${bin_id}_megahit_mag/${bin_id}_megahit_mag.json"

    if [[ ! -f "$gsa_fasta" || ! -f "$mag_fasta" || ! -f "$gt_json" || ! -f "$gsa_json" || ! -f "$mag_json" ]]; then
        missing_inputs=$((missing_inputs + 1))
        log_msg "[WARNING] Incomplete trio inputs for $bin_id"
        continue
    fi

    gt_bytes=$(stat -c%s "$gt_fasta" 2>/dev/null || wc -c < "$gt_fasta")
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$bin_id" "$gt_fasta" "$gsa_fasta" "$mag_fasta" "$gt_json" "$gsa_json" "$mag_json" "$gt_bytes" >> "$RAW_MANIFEST"
done

sort -t$'\t' -k8,8nr "$RAW_MANIFEST" > "$MANIFEST"
rm -f "$RAW_MANIFEST"

if [[ "$SUBSET" -gt 0 ]]; then
    head -n "$SUBSET" "$MANIFEST" > "${MANIFEST}.tmp"
    mv "${MANIFEST}.tmp" "$MANIFEST"
fi

discovered=$(wc -l < "$MANIFEST")

{
    echo "--- Parallel Ground-Truth-Anchored Ceiling QUAST & BGC-QUAST Pipeline ---"
    echo " Benchmark Dir     : $BENCH_DIR"
    echo " antiSMASH Dir     : $AS_DIR"
    echo " QUAST Output      : $QUAST_OUT"
    echo " BGC-QUAST Output  : $BGC_QUAST_OUT"
    echo " Matched Trios     : $discovered (scheduled largest-first; missing: $missing_inputs)"
    echo " Parallel Workers  : $JOBS | CPUs/Worker: $CPUS_PER_JOB"
    echo "---"
} | tee -a "$MASTER_LOG"

if [[ "$discovered" -eq 0 ]]; then
    log_msg "ERROR: Zero complete benchmark trios matched."
    exit 1
fi

if [[ "$DRY_RUN" -eq 1 ]]; then
    head -n 3 "$MANIFEST" | tee -a "$MASTER_LOG"
    exit 0
fi

evaluate_ceiling_trio() {
    local line="$1"
    local bin_id gt_fasta gsa_fasta mag_fasta gt_json gsa_json mag_json gt_bytes
    IFS=$'\t' read -r bin_id gt_fasta gsa_fasta mag_fasta gt_json gsa_json mag_json gt_bytes <<< "$line"

    local org_quast_dir="$QUAST_OUT/$bin_id"
    local org_bgc_dir="$BGC_QUAST_OUT/$bin_id"
    local worker_log="$WORKER_LOG_DIR/${bin_id}.log"
    local status_file="$STATUS_DIR/${bin_id}.tsv"
    local start_ts end_ts duration

    start_ts=$(date +%s)

    if [[ "$FORCE" -eq 0 && -s "$org_quast_dir/report.tsv" && -s "$org_bgc_dir/report.tsv" ]]; then
        printf "%s\tSKIPPED\t0\t0\t0\t%s\t%s\n" \
            "$bin_id" "$org_quast_dir/report.tsv" "$org_bgc_dir/report.tsv" > "$status_file"
        return 0
    fi

    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Starting: $bin_id (${gt_bytes} B)" | tee -a "$MASTER_LOG"

    local clean_id="${bin_id//./-}"
    local quast_gsa_label="${clean_id}_gsa"
    local quast_mag_label="${clean_id}_megahit_mag"
    local quast_ref_label="${clean_id}"

    set +e
    {
        if [[ "$FORCE" -eq 0 && -s "$org_quast_dir/report.tsv" ]]; then
            quast_rc=0
        else
            "$QUAST_PY" "$gsa_fasta" "$mag_fasta" "$gt_fasta" \
                -r "$gt_fasta" \
                -o "$org_quast_dir" \
                --threads "$CPUS_PER_JOB" \
                --silent
            quast_rc=$?
        fi

        bgc_rc=1
        if [[ "$quast_rc" -eq 0 && -s "$org_quast_dir/report.tsv" ]]; then
            "$BGC_PYTHON" "$BGC_QUAST_PY" "$gsa_json" "$mag_json" \
                --mode compare-to-reference \
                --reference-mining-result "$gt_json" \
                --quast-output-dir "$org_quast_dir" \
                --genome "$gsa_fasta" \
                --genome "$mag_fasta" \
                --names "${quast_gsa_label},${quast_mag_label}" \
                --reference-genome "$gt_fasta" \
                --ref-name "$quast_ref_label" \
                --output-dir "$org_bgc_dir" \
                --threads "$CPUS_PER_JOB"
            bgc_rc=$?
        fi
    } > "$worker_log" 2>&1
    set -e

    end_ts=$(date +%s)
    duration=$((end_ts - start_ts))

    if [[ "${quast_rc:-1}" -eq 0 && "${bgc_rc:-1}" -eq 0 && -s "$org_quast_dir/report.tsv" && -s "$org_bgc_dir/report.tsv" ]]; then
        printf "%s\tSUCCESS\t%s\t%s\t%s\t%s\t%s\n" \
            "$bin_id" "$duration" "$quast_rc" "$bgc_rc" "$org_quast_dir/report.tsv" "$org_bgc_dir/report.tsv" > "$status_file"
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] Finished: $bin_id (${duration}s)" | tee -a "$MASTER_LOG"
    else
        printf "%s\tFAILED\t%s\t%s\t%s\t%s\t%s\n" \
            "$bin_id" "$duration" "${quast_rc:-1}" "${bgc_rc:-1}" "$worker_log" "-" > "$status_file"
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] FAILED:   $bin_id (${duration}s) -> see $worker_log" | tee -a "$MASTER_LOG" >&2
    fi
}

export -f evaluate_ceiling_trio
export QUAST_OUT BGC_QUAST_OUT WORKER_LOG_DIR STATUS_DIR MASTER_LOG
export QUAST_PY QUAST_VERSION BGC_PYTHON BGC_QUAST_PY BGC_QUAST_VERSION CPUS_PER_JOB FORCE

if command -v parallel &>/dev/null; then
    parallel --jobs "$JOBS" --halt never evaluate_ceiling_trio :::: "$MANIFEST"
else
    xargs -P "$JOBS" -d '\n' -I {} bash -c 'evaluate_ceiling_trio "$1"' _ {} < "$MANIFEST"
fi

printf "bin_id\tstatus\tduration_sec\tquast_exit\tbgc_quast_exit\tquast_report\tbgc_quast_report\n" > "$SUMMARY_TSV"
cat "$STATUS_DIR"/*.tsv | sort >> "$SUMMARY_TSV"
rm -rf "$STATUS_DIR"

succ_count=$(awk -F'\t' 'NR>1 && $2=="SUCCESS"' "$SUMMARY_TSV" | wc -l)
skip_count=$(awk -F'\t' 'NR>1 && $2=="SKIPPED"' "$SUMMARY_TSV" | wc -l)
fail_count=$(awk -F'\t' 'NR>1 && $2=="FAILED"'  "$SUMMARY_TSV" | wc -l)

{
    echo "--- Ceiling QUAST & BGC-QUAST Pipeline Summary ---"
    echo " Pipeline Summary : SUCCESS=${succ_count} | SKIPPED=${skip_count} | FAILED=${fail_count}"
    echo " QUAST Results    : $QUAST_OUT"
    echo " BGC-QUAST Results: $BGC_QUAST_OUT"
    echo " Summary Ledger   : $SUMMARY_TSV"
    echo "---"
} | tee -a "$MASTER_LOG"
