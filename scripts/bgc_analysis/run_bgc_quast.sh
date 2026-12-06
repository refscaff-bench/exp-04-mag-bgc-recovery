#!/usr/bin/env bash
# Evaluate BGC integrity using QUAST v5.3 and BGC-QUAST v1.1.0:
# 1) Standard QUAST aligns both MAG and Ground Truth against the reference (preserving the reference auNGA denominator).
# 2) BGC-QUAST v1.1.0 (compare-to-reference) runs across matched pairs.

set -euo pipefail

# Default configuration
GT_DIR="data/benchmark_ready/marine/ground_truth"
MAG_DIR="data/benchmark_ready/marine/megahit"
AS_DIR="results/antismash/marine"
QUAST_OUT="results/quast/marine"
BGC_QUAST_OUT="results/bgc_quast/marine"

# Default to 2 CPUs per worker across available cores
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
  -g, --ground-truth DIR     Ground truth references directory (default: ${GT_DIR})
  -m, --megahit-dir DIR      MEGAHIT MAGs directory (default: ${MAG_DIR})
  -a, --antismash-dir DIR    Directory containing antiSMASH results (default: ${AS_DIR})
  -q, --quast-out DIR        Output directory for standard QUAST (default: ${QUAST_OUT})
  -b, --bgc-quast-out DIR    Output directory for BGC-QUAST (default: ${BGC_QUAST_OUT})
  -j, --jobs NUM             Number of parallel organism workers (default: ${JOBS})
  -c, --cpus-per-job NUM     CPU threads per worker (default: ${CPUS_PER_JOB})
  -t, --threads NUM          Alias for --cpus-per-job
  -s, --subset NUM           Run only on the first NUM matched pairs (default: all)
  -f, --force                Re-run and overwrite existing completed outputs
  -d, --dry-run              Validate inputs and print execution plan without running
  -h, --help                 Display this help message and exit
EOF
    exit 0
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -g|--ground-truth)  GT_DIR="$2"; shift 2 ;;
        -m|--megahit-dir)   MAG_DIR="$2"; shift 2 ;;
        -a|--antismash-dir) AS_DIR="$2"; shift 2 ;;
        -q|--quast-out)     QUAST_OUT="$2"; shift 2 ;;
        -b|--bgc-quast-out) BGC_QUAST_OUT="$2"; shift 2 ;;
        -j|--jobs)          JOBS="$2"; shift 2 ;;
        -c|--cpus-per-job)  CPUS_PER_JOB="$2"; shift 2 ;;
        -t|--threads)       CPUS_PER_JOB="$2"; shift 2 ;;
        -s|--subset)        SUBSET="$2"; shift 2 ;;
        -f|--force)         FORCE=1; shift ;;
        -d|--dry-run)       DRY_RUN=1; shift ;;
        -h|--help)          usage ;;
        *)                  echo "ERROR: Unknown option: $1" >&2; usage ;;
    esac
done

# 1. Require QUAST 5.3.x from the pinned conda environment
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

if [[ ! -x "$BGC_PYTHON" ]]; then
    echo "ERROR: Python interpreter not found at '$BGC_PYTHON'." >&2
    exit 1
fi

if [[ ! -f "$BGC_QUAST_PY" ]]; then
    echo "ERROR: BGC-QUAST script not found at '$BGC_QUAST_PY'." >&2
    exit 1
fi

if [[ ! -d "$GT_DIR" || ! -d "$MAG_DIR" ]]; then
    echo "ERROR: Input directories missing (GT: '$GT_DIR', MAG: '$MAG_DIR')." >&2
    exit 1
fi

# Auto-resolve dataset subfolder if parent results/antismash was supplied
ds_guess="$(basename "$(dirname "$GT_DIR")")"
if [[ -d "$AS_DIR/$ds_guess" && ! -d "$AS_DIR/ground_truth" ]]; then
    AS_DIR="$AS_DIR/$ds_guess"
fi

# 2. Initialize logging and provenance directories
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
    echo "git_dirty=$(git -C "$REPO_ROOT" status --porcelain 2>/dev/null | wc -l)"
    echo "conda_env=${CONDA_ENV_DIR}"
    echo "quast_bin=${QUAST_PY}"
    echo "quast_version=${QUAST_VERSION}"
    echo "bgc_quast_py=${BGC_QUAST_PY}"
    echo "bgc_quast_version=${BGC_QUAST_VERSION}"
    echo "python_bin=${BGC_PYTHON}"
    echo "gt_dir=${GT_DIR}"
    echo "mag_dir=${MAG_DIR}"
    echo "antismash_dir=${AS_DIR}"
    echo "quast_out=${QUAST_OUT}"
    echo "bgc_quast_out=${BGC_QUAST_OUT}"
    echo "jobs=${JOBS}"
    echo "cpus_per_job=${CPUS_PER_JOB}"
    echo "subset=${SUBSET}"
    echo "force=${FORCE}"
} > "$PROV_DIR/run_metadata.env"

"$BGC_PYTHON" -m pip list --format=freeze > "$PROV_DIR/python_packages.txt" 2>/dev/null || true

log_msg() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$MASTER_LOG"
}

# 3. Discover matched pairs & schedule largest-first to prevent straggler tail
RAW_MANIFEST="$PROV_DIR/raw_pairs.tsv"
MANIFEST="$PROV_DIR/matched_pairs.tsv"
: > "$RAW_MANIFEST"

discovered=0
missing_inputs=0

for ref_fasta in "$GT_DIR"/*.fasta; do
    [[ -f "$ref_fasta" ]] || continue

    ref_stem="$(basename "$ref_fasta" .fasta)"
    bin_id="${ref_stem%_gsa}"

    mag_fasta=""
    for candidate in "$MAG_DIR/${bin_id}_megahit_mag.fasta" "$MAG_DIR/${bin_id}.fasta"; do
        if [[ -f "$candidate" ]]; then mag_fasta="$candidate"; break; fi
    done

    ref_json=""
    for p in \
        "$AS_DIR/ground_truth/$ref_stem/$ref_stem.json" \
        "$AS_DIR/$ref_stem/$ref_stem.json"; do
        if [[ -f "$p" ]]; then ref_json="$p"; break; fi
    done

    mag_json=""
    for p in \
        "$AS_DIR/megahit/${bin_id}_megahit_mag/${bin_id}_megahit_mag.json" \
        "$AS_DIR/megahit/${bin_id}/${bin_id}.json" \
        "$AS_DIR/${bin_id}_megahit_mag/${bin_id}_megahit_mag.json"; do
        if [[ -f "$p" ]]; then mag_json="$p"; break; fi
    done

    if [[ -z "$mag_fasta" || -z "$ref_json" || -z "$mag_json" ]]; then
        missing_inputs=$((missing_inputs + 1))
        log_msg "[WARNING] Incomplete inputs for $bin_id (MAG=${mag_fasta:-missing}, RefJSON=${ref_json:-missing}, MAGJSON=${mag_json:-missing})"
        continue
    fi

    ref_bytes=$(stat -c%s "$ref_fasta" 2>/dev/null || wc -c < "$ref_fasta")
    printf "%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$bin_id" "$ref_fasta" "$mag_fasta" "$ref_json" "$mag_json" "$ref_bytes" >> "$RAW_MANIFEST"
done

# Sort largest reference genome first for parallel load balancing
sort -t$'\t' -k6,6nr "$RAW_MANIFEST" > "$MANIFEST"
rm -f "$RAW_MANIFEST"

if [[ "$SUBSET" -gt 0 ]]; then
    head -n "$SUBSET" "$MANIFEST" > "${MANIFEST}.tmp"
    mv "${MANIFEST}.tmp" "$MANIFEST"
fi

discovered=$(wc -l < "$MANIFEST")

{
    echo "--- Parallel QUAST & BGC-QUAST Benchmarking Pipeline ---"
    echo " Ground Truth Dir  : $GT_DIR"
    echo " MEGAHIT MAG Dir   : $MAG_DIR"
    echo " antiSMASH Dir     : $AS_DIR"
    echo " QUAST Output      : $QUAST_OUT"
    echo " BGC-QUAST Output  : $BGC_QUAST_OUT"
    echo " Matched Pairs     : $discovered (scheduled largest-first; missing: $missing_inputs)"
    echo " Parallel Workers  : $JOBS"
    echo " CPUs Per Worker   : $CPUS_PER_JOB (Total: $((JOBS * CPUS_PER_JOB)) / $TOTAL_CORES host cores)"
    echo " QUAST Binary      : $QUAST_PY ($QUAST_VERSION)"
    echo " BGC-QUAST Version : $BGC_QUAST_VERSION"
    echo " Master Log        : $MASTER_LOG"
    echo " Summary Ledger    : $SUMMARY_TSV"
    echo " Provenance Dir    : $PROV_DIR"
    echo "---"
} | tee -a "$MASTER_LOG"

if [[ "$discovered" -eq 0 ]]; then
    log_msg "ERROR: Zero complete benchmark pairs matched. Check input directories."
    exit 1
fi

if [[ "$DRY_RUN" -eq 1 ]]; then
    log_msg "[DRY-RUN] Manifest written to $MANIFEST ($discovered pairs). First 3 entries:"
    head -n 3 "$MANIFEST" | tee -a "$MASTER_LOG"
    exit 0
fi

# 4. Isolated per-organism worker function
evaluate_pair() {
    local line="$1"
    local bin_id ref_fasta mag_fasta ref_json mag_json ref_bytes
    IFS=$'\t' read -r bin_id ref_fasta mag_fasta ref_json mag_json ref_bytes <<< "$line"

    local org_quast_dir="$QUAST_OUT/$bin_id"
    local org_bgc_dir="$BGC_QUAST_OUT/$bin_id"
    local worker_log="$WORKER_LOG_DIR/${bin_id}.log"
    local status_file="$STATUS_DIR/${bin_id}.tsv"
    local start_ts end_ts duration

    start_ts=$(date +%s)

    # Idempotent checkpoint: require BOTH QUAST and BGC-QUAST reports to exist
    if [[ "$FORCE" -eq 0 && -s "$org_quast_dir/report.tsv" && -s "$org_bgc_dir/report.tsv" ]]; then
        printf "%s\tSKIPPED\t0\t0\t0\t%s\t%s\n" \
            "$bin_id" "$org_quast_dir/report.tsv" "$org_bgc_dir/report.tsv" > "$status_file"
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] Skipped (exists): $bin_id" >> "$MASTER_LOG"
        return 0
    fi

    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Starting: $bin_id (${ref_bytes} B)" | tee -a "$MASTER_LOG"

    local quast_mag_label="${bin_id//./-}_megahit_mag"
    local quast_ref_label="${bin_id//./-}"

    set +e
    {
        if [[ "$FORCE" -eq 0 && -s "$org_quast_dir/report.tsv" ]]; then
            echo "=== [$bin_id] Stage A: Standard QUAST (cached) ==="
            quast_rc=0
        else
            echo "=== [$bin_id] Stage A: Standard QUAST ($QUAST_VERSION) ==="
            "$QUAST_PY" "$mag_fasta" "$ref_fasta" \
                -r "$ref_fasta" \
                -o "$org_quast_dir" \
                --threads "$CPUS_PER_JOB" \
                --silent
            quast_rc=$?
            echo "QUAST exit code: $quast_rc"
        fi

        bgc_rc=1
        if [[ "$quast_rc" -eq 0 && -s "$org_quast_dir/report.tsv" ]]; then
            echo "=== [$bin_id] Stage B: BGC-QUAST Compare-to-Reference (v$BGC_QUAST_VERSION) ==="
            "$BGC_PYTHON" "$BGC_QUAST_PY" "$mag_json" \
                --mode compare-to-reference \
                --reference-mining-result "$ref_json" \
                --quast-output-dir "$org_quast_dir" \
                --genome "$mag_fasta" \
                --names "$quast_mag_label" \
                --reference-genome "$ref_fasta" \
                --ref-name "$quast_ref_label" \
                --output-dir "$org_bgc_dir" \
                --threads "$CPUS_PER_JOB"
            bgc_rc=$?
            echo "BGC-QUAST exit code: $bgc_rc"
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

export -f evaluate_pair
export QUAST_OUT BGC_QUAST_OUT WORKER_LOG_DIR STATUS_DIR MASTER_LOG
export QUAST_PY QUAST_VERSION BGC_PYTHON BGC_QUAST_PY BGC_QUAST_VERSION CPUS_PER_JOB FORCE

# 5. Parallel execution (GNU Parallel preferred, xargs fallback)
if command -v parallel &>/dev/null; then
    parallel --jobs "$JOBS" --halt never evaluate_pair :::: "$MANIFEST"
else
    xargs -P "$JOBS" -d '\n' -I {} bash -c 'evaluate_pair "$1"' _ {} < "$MANIFEST"
fi

# 6. Merge per-organism status TSVs into run summary
printf "bin_id\tstatus\tduration_sec\tquast_exit\tbgc_quast_exit\tquast_report\tbgc_quast_report\n" > "$SUMMARY_TSV"
cat "$STATUS_DIR"/*.tsv | sort >> "$SUMMARY_TSV"
rm -rf "$STATUS_DIR"

succ_count=$(awk -F'\t' 'NR>1 && $2=="SUCCESS"' "$SUMMARY_TSV" | wc -l)
skip_count=$(awk -F'\t' 'NR>1 && $2=="SKIPPED"' "$SUMMARY_TSV" | wc -l)
fail_count=$(awk -F'\t' 'NR>1 && $2=="FAILED"'  "$SUMMARY_TSV" | wc -l)

{
    echo "--- QUAST & BGC-QUAST Pipeline Summary ---"
    echo " Pipeline Summary : SUCCESS=${succ_count} | SKIPPED=${skip_count} | FAILED=${fail_count}"
    echo " QUAST Results    : $QUAST_OUT"
    echo " BGC-QUAST Results: $BGC_QUAST_OUT"
    echo " Summary Ledger   : $SUMMARY_TSV"
    echo "---"
} | tee -a "$MASTER_LOG"
