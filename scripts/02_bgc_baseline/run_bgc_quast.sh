#!/usr/bin/env bash
set -euo pipefail

ENV_BIN="${BGC_QUAST_ENV_BIN:-}"
QUAST_PY="${ENV_BIN:+${ENV_BIN}/}quast.py"
BGC_PYTHON="${ENV_BIN:+${ENV_BIN}/}python"
[[ -z "$ENV_BIN" ]] && QUAST_PY="$(command -v quast.py || true)"
[[ -z "$ENV_BIN" ]] && BGC_PYTHON="$(command -v python3 || command -v python || true)"
BGC_QUAST_PY="scripts/tools/bgc-quast/bgc-quast.py"

JOBS=8
CPUS=2
SMOKE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    -j|--jobs) JOBS="$2"; shift 2 ;;
    -c|--cpus) CPUS="$2"; shift 2 ;;
    --smoke-test) SMOKE=1; shift ;;
    *) echo "Usage: $0 [-j JOBS] [-c CPUS] [--smoke-test]" >&2; exit 1 ;;
  esac
done

[[ -n "$ENV_BIN" ]] && [[ -n "$ENV_BIN" ]] && export PATH="${ENV_BIN}:$PATH"
[[ -x "$QUAST_PY" ]] || { echo "quast.py not found at $QUAST_PY" >&2; exit 1; }
[[ -f "$BGC_QUAST_PY" ]] || { echo "bgc-quast.py not found at $BGC_QUAST_PY" >&2; exit 1; }

LOG_DIR="logs/bgc_quast"
QUAST_OUT="results/02_bgc_baseline/quast"
BGC_OUT="results/02_bgc_baseline/bgc_quast"
mkdir -p "$LOG_DIR" "$QUAST_OUT" "$BGC_OUT"

export QUAST_PY BGC_PYTHON BGC_QUAST_PY CPUS LOG_DIR QUAST_OUT BGC_OUT

run_one() {
  local ds="$1" oid="$2"
  local gt_fa="data/triplets/${ds}/ground_truth/${oid}.fasta"
  local gsa_fa="data/triplets/${ds}/gsa/${oid}_gsa.fasta"
  local mh_fa="data/triplets/${ds}/megahit/${oid}_megahit.fasta"

  local gt_json="results/02_bgc_baseline/antismash/${ds}/ground_truth/${oid}/${oid}.json"
  local gsa_json="results/02_bgc_baseline/antismash/${ds}/gsa/${oid}_gsa/${oid}_gsa.json"
  local mh_json="results/02_bgc_baseline/antismash/${ds}/megahit/${oid}_megahit/${oid}_megahit.json"

  local q_dir="${QUAST_OUT}/${ds}/${oid}"
  local b_dir="${BGC_OUT}/${ds}/${oid}"
  local log_file="${LOG_DIR}/${ds}_${oid}.log"

  if [[ -s "${q_dir}/report.tsv" && -s "${b_dir}/report.tsv" ]]; then
    return 0
  fi

  rm -rf "$q_dir" "$b_dir"
  mkdir -p "$(dirname "$q_dir")" "$(dirname "$b_dir")"

  local t0 t1
  t0=$(date +%s)
  {
    "$QUAST_PY" "$gsa_fa" "$mh_fa" "$gt_fa" \
      -r "$gt_fa" \
      -l "gsa,megahit,ground_truth" \
      -o "$q_dir" \
      --threads "$CPUS" \
      --silent

    "$BGC_PYTHON" "$BGC_QUAST_PY" "$gsa_json" "$mh_json" \
      --mode compare-to-reference \
      --reference-mining-result "$gt_json" \
      --quast-output-dir "$q_dir" \
      --genome "$gsa_fa" \
      --genome "$mh_fa" \
      --names "gsa,megahit" \
      --reference-genome "$gt_fa" \
      --ref-name "ground_truth" \
      --output-dir "$b_dir" \
      --threads "$CPUS"
  } > "$log_file" 2>&1 || {
    t1=$(date +%s)
    echo "FAIL  ${ds}/${oid} ($((t1 - t0))s) -> $log_file" >&2
    return 1
  }

  t1=$(date +%s)
  echo "OK    ${ds}/${oid} ($((t1 - t0))s)"
}
export -f run_one

JOB_LIST=$(mktemp)
trap 'rm -f "$JOB_LIST"' EXIT

if [[ "$SMOKE" -eq 1 ]]; then
  printf "marine\tGlaciecola_sp_4H-3-7_YE-5_genomic\n" >> "$JOB_LIST"
  printf "plant_associated\t323098.PRJNA13474\n" >> "$JOB_LIST"
else
  awk -F'\t' 'NR>1 {print $1 "\t" $2}' results/01_triplet_selection/selected_triplets.tsv > "$JOB_LIST"
fi

echo "QUAST: $("$QUAST_PY" --version | head -n 1)"
echo "BGC-QUAST: $(cat scripts/tools/bgc-quast/VERSION.txt)"
echo "Jobs: $(wc -l < "$JOB_LIST") | workers=$JOBS | cpus/job=$CPUS"

xargs -a "$JOB_LIST" -P "$JOBS" -n 2 bash -c 'run_one "$@"' _
