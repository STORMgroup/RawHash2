#!/usr/bin/env bash
# Prepare uniform-chemistry (R10.4.1, 5 kHz) log-staggered 3-species microbial community dataset
# (S. cerevisiae + H. pylori 26695 + E. coli; ~19.2 Mb / 19 contigs combined reference):
#   70% d5_scerevisiae : 28% hpylori_26695 : 2% d4_ecoli
#
# All three sources are R10.4.1 e8.2 5 kHz with public single-command downloads:
#   - d5_scerevisiae_r1041 (12.31 Mb, 17 contigs; download_d5_scerevisiae_r1041.sh)
#   - hpylori_26695_r1041   ( 1.67 Mb,  1 contig;  ONT basemod benchmark HP26695_WT_5kHz.pod5, 1.8 GB;
#                             download_hpylori_26695_r1041.sh)
#   - d4_ecoli_r1041       ( 5.30 Mb,  1 contig;  download_d4_ecoli_r1041.sh)
#
# Composition (log-staggered down to 2% rare bacterium):
#   --small :  10,000 reads ( 7,000 /  2,800 /   200)
#   --full  : 100,000 reads (70,000 / 28,000 / 2,000) (uniform by default; pass --exclude-small to exclude
#             small_pod5_files/ reads where available)
#
# Usage:
#   bash prepare_microbial_community.sh [--small | --full] [--replan] [--plan-only] \
#       [--exclude-small] [--overwrite] [--data-root DIR] [--hpylori-dir DIR] \
#       [--out-dir DIR] [--seed 42] [--reads-per-file 4000]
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
HPYLORI_DIR=""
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
    --hpylori-dir) HPYLORI_DIR="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --manifest) MANIFEST="$2"; shift 2 ;;
    --seed) SEED="$2"; shift 2 ;;
    --reads-per-file) READS_PER_FILE="$2"; shift 2 ;;
    --tmp-dir) TMP_DIR="$2"; shift 2 ;;
    -h|--help)
      sed -n '2,21p' "$0" | sed 's/^# \{0,1\}//'
      exit 0 ;;
    *) echo "[ERROR] Unknown argument: $1" >&2; exit 1 ;;
  esac
done

D5_DIR="${DATA_ROOT}/d5_scerevisiae_r1041"
D4_DIR="${DATA_ROOT}/d4_ecoli_r1041"
if [[ -z "$HPYLORI_DIR" ]]; then
  HPYLORI_DIR="${DATA_ROOT}/hpylori_26695_r1041"
fi

if [[ "$MODE" == "small" ]]; then
  D5_POD="${D5_DIR}/small_pod5_files"
  D4_POD="${D4_DIR}/small_pod5_files"
  HP_POD="${HPYLORI_DIR}/small_pod5_files"
  if [[ ! -d "$HP_POD" ]]; then
    echo "[ERROR] Missing ${HP_POD}. Create a 10k-read small subset first (see download_hpylori_26695_r1041.sh)." >&2
    exit 1
  fi
  D5_FA="${D5_DIR}/dorado-2.2.0-small-sup/reads_sup.fasta"
  D4_FA="${D4_DIR}/dorado-2.2.0-small-sup/reads_sup.fasta"
  HP_FA="${HPYLORI_DIR}/dorado-2.2.0-small-sup/reads_sup.fasta"
  [[ -f "$HP_FA" ]] || HP_FA="${HPYLORI_DIR}/small_reads.fasta"
  [[ -f "$HP_FA" ]] || HP_FA="${HPYLORI_DIR}/basecalled/reads.fasta"
  [[ -f "$HP_FA" ]] || HP_FA="${HPYLORI_DIR}/reads.fasta"
  N_D5=7000; N_HP=2800; N_D4=200
  MIX_NAME="microbial_community_small"
else
  D5_POD="${D5_DIR}/pod5_files"
  D4_POD="${D4_DIR}/pod5_files"
  HP_POD="${HPYLORI_DIR}/pod5_files"
  D5_FA="${D5_DIR}/dorado-2.2.0-sup/reads_sup.fasta"
  D4_FA="${D4_DIR}/dorado-2.2.0-sup/reads_sup.fasta"
  HP_FA="${HPYLORI_DIR}/dorado-2.2.0-sup/reads_sup.fasta"
  [[ -f "$HP_FA" ]] || HP_FA="${HPYLORI_DIR}/basecalled/reads.fasta"
  [[ -f "$HP_FA" ]] || HP_FA="${HPYLORI_DIR}/reads.fasta"
  N_D5=70000; N_HP=28000; N_D4=2000
  MIX_NAME="microbial_community_full"
fi

[[ -n "$OUT_DIR" ]] || OUT_DIR="${DATA_ROOT}/${MIX_NAME}"
[[ -n "$MANIFEST" ]] || MANIFEST="${SCRIPT_DIR}/manifests/${MIX_NAME}.tsv.gz"

if [[ "$REPLAN" -eq 1 || ! -f "$MANIFEST" ]]; then
  echo "[prepare_microbial_community] Planning manifest (${MODE}, mix=${MIX_NAME}, seed=${SEED}) -> ${MANIFEST}"
  PLAN_ARGS=(
    "$MIX_PY" plan
    --mix-name "$MIX_NAME"
    --spec "d5_scerevisiae:${D5_POD}:${N_D5}"
    --spec "hpylori_26695:${HP_POD}:${N_HP}"
    --spec "d4_ecoli:${D4_POD}:${N_D4}"
    --seed "$SEED"
    --reads-per-file "$READS_PER_FILE"
    --out "$MANIFEST"
  )
  if [[ "$EXCLUDE_SMALL" -eq 1 && "$MODE" == "full" ]]; then
    [[ -d "${D5_DIR}/small_pod5_files" ]] && PLAN_ARGS+=(--exclude-pod5 "${D5_DIR}/small_pod5_files")
    [[ -d "${D4_DIR}/small_pod5_files" ]] && PLAN_ARGS+=(--exclude-pod5 "${D4_DIR}/small_pod5_files")
    [[ -d "${HPYLORI_DIR}/small_pod5_files" ]] && PLAN_ARGS+=(--exclude-pod5 "${HPYLORI_DIR}/small_pod5_files")
  fi
  "$PYTHON" "${PLAN_ARGS[@]}"
fi

if [[ "$PLAN_ONLY" -eq 1 ]]; then
  exit 0
fi

EXT_ARGS=(
  "$MIX_PY" extract
  --manifest "$MANIFEST"
  --source "d5_scerevisiae:${D5_POD}"
  --source "hpylori_26695:${HP_POD}"
  --source "d4_ecoli:${D4_POD}"
  --out-dir "$OUT_DIR"
)
[[ "$OVERWRITE" -eq 1 ]] && EXT_ARGS+=(--overwrite)
[[ -n "$TMP_DIR" ]] && EXT_ARGS+=(--tmp-dir "$TMP_DIR")

if [[ -f "${D5_DIR}/ref.fa" && -f "${HPYLORI_DIR}/ref.fa" && -f "${D4_DIR}/ref.fa" ]]; then
  EXT_ARGS+=(
    --ref "d5_scerevisiae:${D5_DIR}/ref.fa"
    --ref "hpylori_26695:${HPYLORI_DIR}/ref.fa"
    --ref "d4_ecoli:${D4_DIR}/ref.fa"
  )
fi
if [[ -f "$D5_FA" && -f "$HP_FA" && -f "$D4_FA" ]]; then
  EXT_ARGS+=(
    --fasta "d5_scerevisiae:${D5_FA}"
    --fasta "hpylori_26695:${HP_FA}"
    --fasta "d4_ecoli:${D4_FA}"
  )
fi

"$PYTHON" "${EXT_ARGS[@]}"
echo "[prepare_microbial_community] Done -> ${OUT_DIR}"
