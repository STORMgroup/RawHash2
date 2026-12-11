#!/bin/bash
set -euo pipefail

OUTDIR=$1
READS=$2
REF=$3
THREAD=$4

# Both-strand read-to-reference ground truth for Method 1 GFA evaluation
# (no -X or --for-only so both + and - strand unitigs are scored accurately).
minimap2 -x map-ont -t "${THREAD}" -o "${OUTDIR}/true_mappings.paf" "${REF}" "${READS}"
