#!/usr/bin/env bash
set -euo pipefail

ANTISMASH_BIN="${ANTISMASH_BIN:-$(command -v antismash || true)}"
JOBS=16
CPUS=1

while [[ $# -gt 0 ]]; do
  case "$1" in
    -j|--jobs) JOBS="$2"; shift 2 ;;
    -c|--cpus) CPUS="$2"; shift 2 ;;
    *) echo "Usage: $0 [-j JOBS] [-c CPUS]" >&2; exit 1 ;;
  esac
done

[[ -n "$ANTISMASH_BIN" ]] && export PATH="$(dirname "$ANTISMASH_BIN"):$PATH"
[[ -x "$ANTISMASH_BIN" ]] || { echo "antismash not found at $ANTISMASH_BIN" >&2; exit 1; }

LOG_DIR="logs/antismash"
OUT_BASE="results/02_bgc_baseline/antismash"
mkdir -p "$LOG_DIR" "$OUT_BASE"

export ANTISMASH_BIN CPUS LOG_DIR OUT_BASE

run_one() {
  local ds="$1" layer="$2" fasta="$3"
  local stem
  stem="$(basename "$fasta" .fasta)"
  local out_dir="${OUT_BASE}/${ds}/${layer}/${stem}"
  local json_file="${out_dir}/${stem}.json"
  local log_file="${LOG_DIR}/${ds}_${layer}_${stem}.log"

  if [[ -s "$json_file" ]]; then
    return 0
  fi

  rm -rf "$out_dir"
  mkdir -p "$(dirname "$out_dir")"

  local t0 t1
  t0=$(date +%s)
  if "$ANTISMASH_BIN" "$fasta" \
      --output-dir "$out_dir" \
      --cpus "$CPUS" \
      --genefinding-tool prodigal \
      > "$log_file" 2>&1; then
    t1=$(date +%s)
    echo "OK    ${ds}/${layer}/${stem} ($((t1 - t0))s)"
  else
    t1=$(date +%s)
    echo "FAIL  ${ds}/${layer}/${stem} ($((t1 - t0))s) -> $log_file" >&2
    return 1
  fi
}
export -f run_one

JOB_LIST=$(mktemp)
trap 'rm -f "$JOB_LIST"' EXIT

for ds in marine plant_associated; do
  for layer in ground_truth gsa megahit; do
    for f in data/triplets/"$ds"/"$layer"/*.fasta; do
      stem="$(basename "$f" .fasta)"
      if [[ ! -s "${OUT_BASE}/${ds}/${layer}/${stem}/${stem}.json" ]]; then
        printf "%s\t%s\t%s\t%s\n" "$(stat -c %s "$f")" "$ds" "$layer" "$f"
      fi
    done
  done
done | sort -rn -k1,1 | cut -f2-4 > "$JOB_LIST"

echo "antiSMASH: $("$ANTISMASH_BIN" --version)"
echo "Remaining jobs to run: $(wc -l < "$JOB_LIST") | workers=$JOBS | cpus/job=$CPUS"

if [[ -s "$JOB_LIST" ]]; then
  xargs -a "$JOB_LIST" -P "$JOBS" -n 3 bash -c 'run_one "$@"' _
fi

echo "Done. JSON counts:"
for ds in marine plant_associated; do
  for layer in ground_truth gsa megahit; do
    n=$(find "${OUT_BASE}/${ds}/${layer}" -maxdepth 2 -name "*.json" | wc -l)
    echo "  ${ds}/${layer}: ${n}"
  done
done
