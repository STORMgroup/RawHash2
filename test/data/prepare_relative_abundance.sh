#!/usr/bin/env bash
# Prepare log-staggered 5-species interleaved R10.4.1 (5 kHz) metagenomic dataset
# for relative abundance estimation and Sequence Until:
#   50% d10_human : 25% d5_scerevisiae : 15% d6_arabidopsis : 8% d4_ecoli : 2% d1_sarscov2
#
# Composition (host-heavy, log-staggered down to 2% rare pathogen, ~3.26 Gb / 51 contigs):
#   --small :  10,000 reads ( 5,000 /  2,500 /  1,500 /   800 /   200) from small_pod5_files/
#   --full  : 100,000 reads (50,000 / 25,000 / 15,000 / 8,000 / 2,000) from pod5_files/
#             (uniform by default; pass --exclude-small to exclude small_pod5_files/ reads)
#
# Two-step reproducible workflow (manifest-level reproducibility):
#   - Default: extracts using the pre-generated manifest in test/data/manifests/ (Step 2).
#   - --replan: regenerates the manifest deterministically via mix-specific SHA-256 keys (Step 1)
#     before extracting (Step 2).
#   - --plan-only: runs Step 1 only.
#
# Usage:
#   bash prepare_relative_abundance.sh [--small | --full] [--replan] [--plan-only] \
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
      sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'
      exit 0 ;;
    *) echo "[ERROR] Unknown argument: $1" >&2; exit 1 ;;
  esac
done

SPECIES=(d10_human d5_scerevisiae d6_arabidopsis d4_ecoli d1_sarscov2)
DIRS=(
  "${DATA_ROOT}/d10_human_hg002_r1041"
  "${DATA_ROOT}/d5_scerevisiae_r1041"
  "${DATA_ROOT}/d6_arabidopsis_r1041"
  "${DATA_ROOT}/d4_ecoli_r1041"
  "${DATA_ROOT}/d1_sarscov2_r1041"
)

if [[ "$MODE" == "small" ]]; then
  POD_SUB="small_pod5_files"
  DOR_SUB="dorado-2.2.0-small-sup"
  COUNTS=(5000 2500 1500 800 200)
  MIX_NAME="relative_abundance_small"
else
  POD_SUB="pod5_files"
  DOR_SUB="dorado-2.2.0-sup"
  COUNTS=(50000 25000 15000 8000 2000)
  MIX_NAME="relative_abundance_full"
fi

[[ -n "$OUT_DIR" ]] || OUT_DIR="${DATA_ROOT}/${MIX_NAME}"
[[ -n "$MANIFEST" ]] || MANIFEST="${SCRIPT_DIR}/manifests/${MIX_NAME}.tsv.gz"

if [[ "$REPLAN" -eq 1 || ! -f "$MANIFEST" ]]; then
  echo "[prepare_relative_abundance] Planning manifest (${MODE}, mix=${MIX_NAME}, seed=${SEED}) -> ${MANIFEST}"
  PLAN_ARGS=("$MIX_PY" plan --mix-name "$MIX_NAME" --seed "$SEED" --reads-per-file "$READS_PER_FILE" --out "$MANIFEST")
  for i in "${!SPECIES[@]}"; do
    PLAN_ARGS+=(--spec "${SPECIES[$i]}:${DIRS[$i]}/${POD_SUB}:${COUNTS[$i]}")
    if [[ "$EXCLUDE_SMALL" -eq 1 && "$MODE" == "full" && -d "${DIRS[$i]}/small_pod5_files" ]]; then
      PLAN_ARGS+=(--exclude-pod5 "${DIRS[$i]}/small_pod5_files")
    fi
  done
  "$PYTHON" "${PLAN_ARGS[@]}"
fi

if [[ "$PLAN_ONLY" -eq 1 ]]; then
  exit 0
fi

EXT_ARGS=("$MIX_PY" extract --manifest "$MANIFEST" --out-dir "$OUT_DIR")
[[ "$OVERWRITE" -eq 1 ]] && EXT_ARGS+=(--overwrite)
[[ -n "$TMP_DIR" ]] && EXT_ARGS+=(--tmp-dir "$TMP_DIR")

ALL_REFS=1
ALL_FASTAS=1
ALL_PAFS=1
for i in "${!SPECIES[@]}"; do
  EXT_ARGS+=(--source "${SPECIES[$i]}:${DIRS[$i]}/${POD_SUB}")
  [[ -f "${DIRS[$i]}/ref.fa" ]] || ALL_REFS=0
  [[ -f "${DIRS[$i]}/${DOR_SUB}/reads_sup.fasta" ]] || ALL_FASTAS=0
  [[ -f "${DIRS[$i]}/${DOR_SUB}/minimap2/true_mappings.paf" ]] || ALL_PAFS=0
done

if [[ "$ALL_REFS" -eq 1 ]]; then
  for i in "${!SPECIES[@]}"; do
    EXT_ARGS+=(--ref "${SPECIES[$i]}:${DIRS[$i]}/ref.fa")
  done
fi
if [[ "$ALL_FASTAS" -eq 1 ]]; then
  for i in "${!SPECIES[@]}"; do
    EXT_ARGS+=(--fasta "${SPECIES[$i]}:${DIRS[$i]}/${DOR_SUB}/reads_sup.fasta")
  done
fi
if [[ "$ALL_PAFS" -eq 1 ]]; then
  for i in "${!SPECIES[@]}"; do
    EXT_ARGS+=(--paf "${SPECIES[$i]}:${DIRS[$i]}/${DOR_SUB}/minimap2/true_mappings.paf")
  done
fi

"$PYTHON" "${EXT_ARGS[@]}"
echo "[prepare_relative_abundance] Done -> ${OUT_DIR}"
