#!/bin/bash
# Runs the indexing and mapping steps of RawHash2 and records /usr/bin/time -vpo logs.
set -euo pipefail

OUTDIR=$1   # Output directory
PREFIX=$2   # File prefix identifier
SIGNALS=$3  # Path to POD5/FAST5/SLOW5 directory or file
REF=$4      # Path to reference genome FASTA
PORE=$5     # Path to k-mer pore model file
PRESETX=$6  # RawHash2 preset (e.g., r10, r10large)
THREAD=$7   # Number of threads
PARAMS=${8:-""} # Optional extra parameters

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_BIN="$(cd "${SCRIPT_DIR}/../.." && pwd)/bin/rawhash2"
if [ -n "${RAWHASH2_BIN:-}" ]; then
    RH2="${RAWHASH2_BIN}"
elif [ -x "${REPO_BIN}" ]; then
    RH2="${REPO_BIN}"
else
    RH2="rawhash2"
fi

# shellcheck disable=SC2086
/usr/bin/time -vpo "${OUTDIR}/${PREFIX}_rawhash2_index_${PRESETX}.time" "${RH2}" -x "${PRESETX}" -t "${THREAD}" -p "${PORE}" -d "${OUTDIR}/${PREFIX}_rawhash2_${PRESETX}.ind" ${PARAMS} "${REF}"
# shellcheck disable=SC2086
/usr/bin/time -vpo "${OUTDIR}/${PREFIX}_rawhash2_map_${PRESETX}.time" "${RH2}" -x "${PRESETX}" -t "${THREAD}" -o "${OUTDIR}/${PREFIX}_rawhash2_${PRESETX}.paf" ${PARAMS} "${OUTDIR}/${PREFIX}_rawhash2_${PRESETX}.ind" "${SIGNALS}"
