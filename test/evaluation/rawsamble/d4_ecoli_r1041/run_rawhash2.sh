#!/bin/bash
set -euo pipefail

DATASET="d4_ecoli_r1041"
SIGNALS="../../../data/${DATASET}/pod5_files/"
READS="../../../data/${DATASET}/reads.fasta"
REF="../../../data/${DATASET}/ref.fa"
THREAD=${1:-32}
PRESET=${2:-r10ava-sensitive}
PORE="../../../../extern/local_kmer_models/uncalled_r1041_model_only_means.txt"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_BIN="$(cd "${SCRIPT_DIR}/../../../.." && pwd)/bin/rawhash2"
RH2="${RAWHASH2_BIN:-$([ -x "${REPO_BIN}" ] && echo "${REPO_BIN}" || echo rawhash2)}"

OUTDIR="rawsamble"
PARAMS=""

mkdir -p "${OUTDIR}"
INDEX="${OUTDIR}/${DATASET}_rawsamble_${PRESET}.ind"

/usr/bin/time -vpo "${OUTDIR}/${DATASET}_rawsamble_index_${PRESET}.time" "${RH2}" -x "${PRESET}" -t "${THREAD}" -p "${PORE}" -d "${INDEX}" ${PARAMS} "${SIGNALS}" > "${OUTDIR}/${DATASET}_rawsamble_index_${PRESET}.out" 2> "${OUTDIR}/${DATASET}_rawsamble_index_${PRESET}.err"
/usr/bin/time -vpo "${OUTDIR}/${DATASET}_rawsamble_map_${PRESET}.time" "${RH2}" -x "${PRESET}" -t "${THREAD}" ${PARAMS} "${INDEX}" "${SIGNALS}" > "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.paf" 2> "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.err"

miniasm "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.paf" > "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.gfa"

bash ../../../scripts/analyze_gfa.sh "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.gfa" > "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.results"
python3 ../../../scripts/compute_aun.py "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.gfa"

/usr/bin/time -vpo "${OUTDIR}/mm2_overlaps.time" minimap2 -t "${THREAD}" -x ava-ont --for-only "${READS}" "${READS}" > "${OUTDIR}/mm2_overlaps.paf"
miniasm "${OUTDIR}/mm2_overlaps.paf" > "${OUTDIR}/mm2_overlaps.gfa"
echo "GFA Stats from minimap2 (--for-only) overlaps:" >> "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.results"
bash ../../../scripts/analyze_gfa.sh "${OUTDIR}/mm2_overlaps.gfa" >> "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.results"
python3 ../../../scripts/compute_aun.py "${OUTDIR}/mm2_overlaps.gfa"

python3 ../../../scripts/pafstats_overlap.py "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.paf" "${OUTDIR}/mm2_overlaps.paf" 2>> "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.results"

bash ../../../scripts/run_minimap2_multimap.sh "${OUTDIR}" "${READS}" "${REF}" "${THREAD}"
echo "Method 1 GFA Read-Layout Evaluation (Rawsamble ${PRESET}):" >> "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.results"
python3 ../../../scripts/evaluate_gfa.py "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.gfa" "${OUTDIR}/true_mappings.paf" --ref "${REF}" >> "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.results"
echo "Method 1 GFA Read-Layout Evaluation (minimap2 --for-only):" >> "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.results"
python3 ../../../scripts/evaluate_gfa.py "${OUTDIR}/mm2_overlaps.gfa" "${OUTDIR}/true_mappings.paf" --ref "${REF}" >> "${OUTDIR}/${DATASET}_rawsamble_${PRESET}.results"
