#!/usr/bin/env bash
# Run antiSMASH v8.0 in parallel on demultiplexed per-organism GSA bins (*_gsa.fasta).

set -euo pipefail

# Default configuration
INPUT_DIR="data/benchmark_ready/marine/gsa"
OUTPUT_DIR="results/antismash/marine/gsa"
PARALLEL_JOBS=8
CPUS_PER_JOB=2
GENEFINDING_TOOL="prodigal"
DRY_RUN=0
SMOKE_TEST=0

usage() {
    cat << EOF
Usage: $(basename "$0") [OPTIONS]

Options:
  -i, --input-dir DIR        Input directory containing *_gsa.fasta files
                             (default: ${INPUT_DIR})
  -o, --output-dir DIR       Output directory for GSA antiSMASH results
                             (default: ${OUTPUT_DIR})
  -j, --jobs NUM             Number of concurrent antiSMASH jobs (default: ${PARALLEL_JOBS})
  -c, --cpus-per-job NUM     CPU threads assigned to each antiSMASH run (default: ${CPUS_PER_JOB})
  -g, --genefinding TOOL     Gene-finding tool: prodigal, glimmer, none (default: ${GENEFINDING_TOOL})
  -s, --smoke-test           Run end-to-end verification on the single smallest GSA FASTA only
  -d, --dry-run              Validate inputs and print planned jobs without executing
  -h, --help                 Display this help message and exit

Example:
  $(basename "$0") -i data/benchmark_ready/marine/gsa -o results/antismash/marine/gsa -j 8 -c 2
EOF
    exit 0
}

INVOCATION_CMD="$0 $*"

while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input-dir)      INPUT_DIR="$2"; shift 2 ;;
        -o|--output-dir)     OUTPUT_DIR="$2"; shift 2 ;;
        -j|--jobs)           PARALLEL_JOBS="$2"; shift 2 ;;
        -c|--cpus-per-job)   CPUS_PER_JOB="$2"; shift 2 ;;
        -g|--genefinding)    GENEFINDING_TOOL="$2"; shift 2 ;;
        -s|--smoke-test)     SMOKE_TEST=1; shift ;;
        -d|--dry-run)        DRY_RUN=1; shift ;;
        -h|--help)           usage ;;
        *)                   echo "ERROR: Unknown option: $1" >&2; usage ;;
    esac
done

if ! [[ "$PARALLEL_JOBS" =~ ^[1-9][0-9]*$ && "$CPUS_PER_JOB" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: --jobs and --cpus-per-job must be positive integers." >&2
    exit 1
fi

if [[ ! -d "$INPUT_DIR" ]]; then
    echo "ERROR: Input directory '${INPUT_DIR}' does not exist." >&2
    exit 1
fi

# Ensure antiSMASH is discoverable
if ! command -v antismash &>/dev/null; then
    if [[ -x "/scratch/sigo00004/storage/conda_envs/antismash8/bin/antismash" ]]; then
        export PATH="/scratch/sigo00004/storage/conda_envs/antismash8/bin:$PATH"
    else
        echo "ERROR: 'antismash' executable not found in PATH or conda environments." >&2
        exit 1
    fi
fi

INPUT_DIR="$(cd "$INPUT_DIR" && pwd)"
mkdir -p "$OUTPUT_DIR" "$OUTPUT_DIR/logs"
OUTPUT_DIR="$(cd "$OUTPUT_DIR" && pwd)"

RUN_TS="$(date +'%Y%m%d_%H%M%S')"
PIPELINE_LOG="$OUTPUT_DIR/logs/pipeline_${RUN_TS}.log"
SUMMARY_TSV="$OUTPUT_DIR/logs/run_summary_${RUN_TS}.tsv"
PROV_DIR="$OUTPUT_DIR/logs/provenance_${RUN_TS}"

exec > >(tee -a "$PIPELINE_LOG") 2>&1

record_provenance() {
    mkdir -p "$PROV_DIR"
    {
        echo "timestamp_iso=$(date -Iseconds)"
        echo "hostname=$(hostname)"
        echo "user=${USER:-unknown}"
        echo "available_cpus=$(nproc 2>/dev/null || echo unknown)"
        echo "working_dir=$(pwd)"
        echo "invocation=${INVOCATION_CMD}"
        echo "input_dir=${INPUT_DIR}"
        echo "output_dir=${OUTPUT_DIR}"
        echo "parallel_jobs=${PARALLEL_JOBS}"
        echo "cpus_per_job=${CPUS_PER_JOB}"
        echo "genefinding_tool=${GENEFINDING_TOOL}"
        echo "smoke_test=${SMOKE_TEST}"
        if git rev-parse --is-inside-work-tree &>/dev/null; then
            echo "git_branch=$(git rev-parse --abbrev-ref HEAD)"
            echo "git_commit=$(git rev-parse HEAD)"
            echo "git_dirty=$( [[ -n $(git status --porcelain) ]] && echo "true" || echo "false" )"
        fi
    } > "$PROV_DIR/run_manifest.env"

    {
        echo "=== antiSMASH ==="
        antismash --version 2>&1 || true
        echo -e "\n=== Prodigal ==="
        prodigal -v 2>&1 | head -n 3 || true
        echo -e "\n=== HMMER ==="
        hmmsearch -h 2>&1 | head -n 3 || true
        echo -e "\n=== DIAMOND ==="
        diamond version 2>&1 || true
        echo -e "\n=== Python ==="
        python --version 2>&1 || true
    } > "$PROV_DIR/tool_versions.txt"

    if command -v conda &>/dev/null; then
        conda list > "$PROV_DIR/conda_packages.txt" 2>&1 || true
    fi
    python -m pip list --format=freeze > "$PROV_DIR/pip_freeze.txt" 2>&1 || true
}

# Sort input FASTAs largest-first to reduce straggler tail latency
mapfile -t FASTA_FILES < <(
    find "$INPUT_DIR" -maxdepth 1 -type f -name "*_gsa.fasta" -printf '%s\t%p\n' \
        | sort -rn \
        | cut -f2-
)

if [[ "${#FASTA_FILES[@]}" -eq 0 ]]; then
    echo "ERROR: No '*_gsa.fasta' files found in '$INPUT_DIR'." >&2
    exit 1
fi

EMPTY_COUNT=0
for f in "${FASTA_FILES[@]}"; do
    if [[ ! -s "$f" ]]; then
        echo "[PREFLIGHT-ERROR] Empty (0-byte) GSA FASTA file: $f" >&2
        EMPTY_COUNT=$((EMPTY_COUNT + 1))
    fi
done

if [[ "$EMPTY_COUNT" -gt 0 ]]; then
    echo "ERROR: Pre-flight validation failed ($EMPTY_COUNT empty GSA files)." >&2
    exit 1
fi

if [[ "$SMOKE_TEST" -eq 1 ]]; then
    FASTA_FILES=("${FASTA_FILES[-1]}")
fi

if [[ "$DRY_RUN" -eq 0 ]]; then
    record_provenance
    printf "timestamp\tsubset\tgenome_id\tstatus\texit_code\tduration_sec\tfasta_bytes\tlog_file\n" > "$SUMMARY_TSV"
fi

echo "--- Parallel antiSMASH GSA Benchmarking Pipeline ---"
echo " Input Directory   : $INPUT_DIR"
echo " Output Directory  : $OUTPUT_DIR"
echo " Discovered FASTAs : ${#FASTA_FILES[@]} (scheduled largest-first)"
echo " Parallel Workers  : $PARALLEL_JOBS"
echo " CPUs Per Worker   : $CPUS_PER_JOB (Total: $((PARALLEL_JOBS * CPUS_PER_JOB)) cores)"
echo " Gene-finding Tool : $GENEFINDING_TOOL"
echo " antiSMASH Version : $(antismash --version 2>&1 | head -n 1)"
echo " Smoke Test Mode   : $SMOKE_TEST"
if [[ "$DRY_RUN" -eq 0 ]]; then
    echo " Master Log        : $PIPELINE_LOG"
    echo " Summary Ledger    : $SUMMARY_TSV"
    echo " Provenance Dir    : $PROV_DIR"
fi
echo "---"

export OUTPUT_DIR CPUS_PER_JOB GENEFINDING_TOOL DRY_RUN SUMMARY_TSV

run_antismash_gsa_single() {
    local fasta_path="$1"
    local base_name
    base_name=$(basename "$fasta_path")
    local genome_id="${base_name%.*}"
    local fasta_bytes
    fasta_bytes=$(stat -c '%s' "$fasta_path")

    local out_dir="$OUTPUT_DIR/$genome_id"
    local log_file="${out_dir}_antismash.log"

    if [[ -d "$out_dir" && -s "$out_dir/$genome_id.json" ]]; then
        echo "[SKIP] $genome_id (already completed)"
        printf "%s\tgsa\t%s\tSKIPPED\t0\t0\t%s\t%s\n" \
            "$(date -Iseconds)" "$genome_id" "$fasta_bytes" "$log_file" >> "$SUMMARY_TSV"
        return 0
    fi

    if [[ "$DRY_RUN" -eq 1 ]]; then
        echo "[DRY-RUN] ($fasta_bytes bytes) antismash $fasta_path --output-dir $out_dir --cpus $CPUS_PER_JOB --genefinding-tool $GENEFINDING_TOOL -v"
        return 0
    fi

    echo "[$(date +'%Y-%m-%d %H:%M:%S')] Starting: $genome_id (${fasta_bytes} B)"
    local stage_dir="${out_dir}.tmp.$$"
    rm -rf "$stage_dir"

    local work_dir
    work_dir=$(mktemp -d "${TMPDIR:-/tmp}/antismash_gsa_${genome_id}_XXXXXX")

    local start_epoch
    start_epoch=$(date +%s)

    set +e
    (
        cd "$work_dir" || exit 1
        antismash \
            "$fasta_path" \
            --output-dir "$stage_dir" \
            --cpus "$CPUS_PER_JOB" \
            --genefinding-tool "$GENEFINDING_TOOL" \
            -v \
            > "$log_file" 2>&1
    )
    local rc=$?
    set -e

    rm -rf "$work_dir"

    local end_epoch duration_sec
    end_epoch=$(date +%s)
    duration_sec=$((end_epoch - start_epoch))

    if [[ "$rc" -eq 0 && -s "$stage_dir/$genome_id.json" ]]; then
        rm -rf "$out_dir"
        mv "$stage_dir" "$out_dir"
        echo "[$(date +'%Y-%m-%d %H:%M:%S')] Finished: $genome_id (${duration_sec}s)"
        printf "%s\tgsa\t%s\tSUCCESS\t0\t%s\t%s\t%s\n" \
            "$(date -Iseconds)" "$genome_id" "$duration_sec" "$fasta_bytes" "$log_file" >> "$SUMMARY_TSV"
        return 0
    else
        rm -rf "$stage_dir"
        echo "[$(date +'%Y-%m-%d %H:%M:%S')] [ERROR] Failed: $genome_id (exit=$rc, ${duration_sec}s, see $log_file)" >&2
        printf "%s\tgsa\t%s\tFAILED\t%s\t%s\t%s\t%s\n" \
            "$(date -Iseconds)" "$genome_id" "$rc" "$duration_sec" "$fasta_bytes" "$log_file" >> "$SUMMARY_TSV"
        return 1
    fi
}

export -f run_antismash_gsa_single

set +e
printf '%s\0' "${FASTA_FILES[@]}" | \
    xargs -0 -P "$PARALLEL_JOBS" -I {} bash -c 'run_antismash_gsa_single "$@"' _ {}
XARGS_RC=$?
set -e

if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "--- Dry-run validation completed. ---"
    exit 0
fi

SUCCESS_CNT=$(awk -F'\t' '$4=="SUCCESS"{c++} END{print c+0}' "$SUMMARY_TSV")
SKIPPED_CNT=$(awk -F'\t' '$4=="SKIPPED"{c++} END{print c+0}' "$SUMMARY_TSV")
FAILED_CNT=$(awk -F'\t' '$4=="FAILED"{c++} END{print c+0}' "$SUMMARY_TSV")

echo "--- antiSMASH GSA Pipeline Summary ---"
echo " Pipeline Summary : SUCCESS=${SUCCESS_CNT} | SKIPPED=${SKIPPED_CNT} | FAILED=${FAILED_CNT}"
echo " Results Directory: $OUTPUT_DIR"
echo " Summary Ledger   : $SUMMARY_TSV"
echo "---"

if [[ "$FAILED_CNT" -gt 0 || "$XARGS_RC" -ne 0 ]]; then
    echo "ERROR: ${FAILED_CNT} job(s) failed. Inspect FAILED rows in $SUMMARY_TSV" >&2
    exit 1
fi
