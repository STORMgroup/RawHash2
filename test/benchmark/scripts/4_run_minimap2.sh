#!/usr/bin/env bash
# 4_run_minimap2.sh — Map basecalled reads to a reference using minimap2.
#
# Generates the ground-truth PAF file (true_mappings.paf) by aligning
# basecalled FASTA reads to a reference genome with timing and host memory usage.
#
# Usage:
#   bash 4_run_minimap2.sh -i READS_FASTA -r REF_FA -o OUTPUT_DIR [-t THREADS] [-x PRESET] [-m MM2_BIN]

set -euo pipefail

READS=""
REF=""
OUTPUT_DIR=""
THREADS=4
PRESET="map-ont"
MM2_BIN=""

usage() {
    cat <<EOF
Usage: $(basename "$0") -i READS_FASTA -r REF_FA -o OUTPUT_DIR [-t THREADS] [-x PRESET] [-m MM2_BIN]

Required:
  -i PATH   Input reads FASTA file
  -r PATH   Reference genome FASTA file
  -o PATH   Output directory

Optional:
  -t INT    Number of threads (default: ${THREADS})
  -x STR    minimap2 preset (default: ${PRESET}; e.g. lr:hq for R10.4.1 Q20+ simplex)
  -m PATH   Path to minimap2 binary (default: searches PATH)
  -h        Show this help
EOF
}

while getopts ":i:r:o:t:x:m:h" opt "$@"; do
    case "${opt}" in
        i) READS="${OPTARG}" ;;
        r) REF="${OPTARG}" ;;
        o) OUTPUT_DIR="${OPTARG}" ;;
        t) THREADS="${OPTARG}" ;;
        x) PRESET="${OPTARG}" ;;
        m) MM2_BIN="${OPTARG}" ;;
        h) usage; exit 0 ;;
        :) echo "Error: Option -${OPTARG} requires an argument." >&2; usage; exit 1 ;;
        \?) echo "Error: Unknown option -${OPTARG}." >&2; usage; exit 1 ;;
    esac
done

errors=0
[ -z "${READS}" ]      && echo "Error: -i READS_FASTA is required." >&2 && errors=$((errors+1))
[ -z "${REF}" ]        && echo "Error: -r REF_FA is required." >&2 && errors=$((errors+1))
[ -z "${OUTPUT_DIR}" ] && echo "Error: -o OUTPUT_DIR is required." >&2 && errors=$((errors+1))
[ "${errors}" -gt 0 ] && usage && exit 1

[ ! -f "${READS}" ] && echo "Error: Reads file not found: ${READS}" >&2 && exit 1
[ ! -f "${REF}" ]   && echo "Error: Reference file not found: ${REF}" >&2 && exit 1

READS="$(realpath "${READS}")"
REF="$(realpath "${REF}")"
OUTPUT_DIR="$(realpath -m "${OUTPUT_DIR}")"

if [ -z "${MM2_BIN}" ]; then
    if command -v minimap2 &>/dev/null; then
        MM2_BIN="$(command -v minimap2)"
    fi
fi
if [ -z "${MM2_BIN}" ] || [ ! -x "${MM2_BIN}" ]; then
    echo "Error: minimap2 binary not found or not executable: ${MM2_BIN:-<none>}" >&2
    exit 1
fi

mkdir -p "${OUTPUT_DIR}"

PAF="${OUTPUT_DIR}/true_mappings.paf"
TIME_FILE="${OUTPUT_DIR}/minimap2.time"

echo "=== minimap2 ground-truth mapping ==="
echo "  reads     : ${READS}"
echo "  reference : ${REF}"
echo "  output    : ${PAF}"
echo "  preset    : ${PRESET}"
echo "  threads   : ${THREADS}"
echo "  minimap2  : ${MM2_BIN} ($("${MM2_BIN}" --version))"
echo ""

/usr/bin/time -v -o "${TIME_FILE}" \
    "${MM2_BIN}" -x "${PRESET}" -t "${THREADS}" -o "${PAF}" "${REF}" "${READS}" \
    2> "${OUTPUT_DIR}/minimap2.err"

echo ""
echo "Done."
ls -lh "${PAF}" "${TIME_FILE}" 2>/dev/null
echo ""
echo "Timing summary:"
grep -E "Elapsed|Maximum resident" "${TIME_FILE}" 2>/dev/null | sed 's/^\t/  /' || true
echo ""
echo "Mapped PAF lines: $(grep -v '^$' "${PAF}" 2>/dev/null | wc -l)"
