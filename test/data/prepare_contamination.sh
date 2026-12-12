#!/usr/bin/env bash
# Prepare interleaved 90:10 Human HG002 (d10) + SARS-CoV-2 (d1) contamination dataset.
#
# Composition (90% Host : 10% Pathogen by read count, all R10.4.1 5 kHz):
#   --small :  9,000 d10_human + 1,000 d1_sarscov2 = 10,000 reads (from small_pod5_files/)
#   --full  : 54,000 d10_human + 6,000 d1_sarscov2 = 60,000 reads (from pod5_files/; uniform by default,
#             or pass --exclude-small to exclude small_pod5_files/ reads)
#
# Two-step reproducible workflow (manifest-level reproducibility):
#   - Default: extracts using the pre-generated manifest in test/data/manifests/ (Step 2).
#   - --replan: regenerates the manifest deterministically via mix-specific SHA-256 keys (Step 1)
#     before extracting (Step 2).
#   - --plan-only: runs Step 1 only.
#
# Usage:
#   bash prepare_contamination.sh [--small | --full] [--replan] [--plan-only] \
#       [--exclude-small] [--overwrite] [--data-root DIR] [--out-dir DIR] \
#       [--seed 42] [--reads-per-file 4000]
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MIX_PY="$(cd "${SCRIPT_DIR}/../scripts" && pwd)/mix_pod5.py"
PYTHON="${PYTHON:-python3}"

MODE="full"
REPLAN=0
PLAN_ONLY=0
EXCLUDE_SMALL=0
OVERWRITE=0
DATA_ROOT="${SCRIPT_DIR}"
OUT_DIR=""
MANIFEST=""
SEED=42
READS_PER_FILE=4000
TMP_DIR=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --small) MODE="small"; shift ;;
    --full) MODE="full"; shift ;;
    --replan) REPLAN=1; shift ;;
    --plan-only) PLAN_ONLY=1; REPLAN=1; shift ;;
    --exclude-small) EXCLUDE_SMALL=1; shift ;;
    --overwrite) OVERWRITE=1; shift ;;
    --data-root) DATA_ROOT="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --manifest) MANIFEST="$2"; shift 2 ;;
    --seed) SEED="$2"; shift 2 ;;
    --reads-per-file) READS_PER_FILE="$2"; shift 2 ;;
    --tmp-dir) TMP_DIR="$2"; shift 2 ;;
    -h|--help)
      sed -n '2,19p' "$0" | sed 's/^# \{0,1\}//'
      exit 0 ;;
    *) echo "[ERROR] Unknown argument: $1" >&2; exit 1 ;;
  esac
done

if [[ "$MODE" == "small" ]]; then
  POD_SUB="small_pod5_files"
  DOR_SUB="dorado-2.2.0-small-sup"
  N_HUMAN=9000
  N_COVID=1000
  MIX_NAME="contamination_small"
else
  POD_SUB="pod5_files"
  DOR_SUB="dorado-2.2.0-sup"
  N_HUMAN=54000
  N_COVID=6000
  MIX_NAME="contamination_full"
fi

D10_DIR="${DATA_ROOT}/d10_human_hg002_r1041"
D1_DIR="${DATA_ROOT}/d1_sarscov2_r1041"
[[ -n "$OUT_DIR" ]] || OUT_DIR="${DATA_ROOT}/${MIX_NAME}"
[[ -n "$MANIFEST" ]] || MANIFEST="${SCRIPT_DIR}/manifests/${MIX_NAME}.tsv.gz"

if [[ "$REPLAN" -eq 1 || ! -f "$MANIFEST" ]]; then
  echo "[prepare_contamination] Planning manifest (${MODE}, mix=${MIX_NAME}, seed=${SEED}) -> ${MANIFEST}"
  PLAN_ARGS=(
    "$MIX_PY" plan
    --mix-name "$MIX_NAME"
    --spec "d10_human:${D10_DIR}/${POD_SUB}:${N_HUMAN}"
    --spec "d1_sarscov2:${D1_DIR}/${POD_SUB}:${N_COVID}"
    --seed "$SEED"
    --reads-per-file "$READS_PER_FILE"
    --out "$MANIFEST"
  )
  if [[ "$EXCLUDE_SMALL" -eq 1 && "$MODE" == "full" ]]; then
    [[ -d "${D10_DIR}/small_pod5_files" ]] && PLAN_ARGS+=(--exclude-pod5 "${D10_DIR}/small_pod5_files")
    [[ -d "${D1_DIR}/small_pod5_files" ]]  && PLAN_ARGS+=(--exclude-pod5 "${D1_DIR}/small_pod5_files")
  fi
  "$PYTHON" "${PLAN_ARGS[@]}"
fi

if [[ "$PLAN_ONLY" -eq 1 ]]; then
  exit 0
fi

EXT_ARGS=(
  "$MIX_PY" extract
  --manifest "$MANIFEST"
  --source "d10_human:${D10_DIR}/${POD_SUB}"
  --source "d1_sarscov2:${D1_DIR}/${POD_SUB}"
  --out-dir "$OUT_DIR"
)
[[ "$OVERWRITE" -eq 1 ]] && EXT_ARGS+=(--overwrite)
[[ -n "$TMP_DIR" ]] && EXT_ARGS+=(--tmp-dir "$TMP_DIR")

if [[ -f "${D10_DIR}/ref.fa" && -f "${D1_DIR}/ref.fa" ]]; then
  EXT_ARGS+=(--ref "d10_human:${D10_DIR}/ref.fa" --ref "d1_sarscov2:${D1_DIR}/ref.fa")
fi
if [[ -f "${D10_DIR}/${DOR_SUB}/reads_sup.fasta" && -f "${D1_DIR}/${DOR_SUB}/reads_sup.fasta" ]]; then
  EXT_ARGS+=(
    --fasta "d10_human:${D10_DIR}/${DOR_SUB}/reads_sup.fasta"
    --fasta "d1_sarscov2:${D1_DIR}/${DOR_SUB}/reads_sup.fasta"
  )
fi
if [[ -f "${D10_DIR}/${DOR_SUB}/minimap2/true_mappings.paf" && -f "${D1_DIR}/${DOR_SUB}/minimap2/true_mappings.paf" ]]; then
  EXT_ARGS+=(
    --paf "d10_human:${D10_DIR}/${DOR_SUB}/minimap2/true_mappings.paf"
    --paf "d1_sarscov2:${D1_DIR}/${DOR_SUB}/minimap2/true_mappings.paf"
  )
fi

"$PYTHON" "${EXT_ARGS[@]}"
echo "[prepare_contamination] Done -> ${OUT_DIR}"
