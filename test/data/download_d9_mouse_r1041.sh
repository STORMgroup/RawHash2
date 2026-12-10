#!/usr/bin/env bash
# Dataset D9: M. musculus brain tissue (R10.4.1, 5 kHz, FLO-PRO114M, SQK-LSK114-XL, first 10 POD5 files of run1, 20.78 GB, 153,135 reads)
# Source: ONT base-modification benchmark (Kulkarni et al. 2024/2026), AWS Open Data ont-basemod-benchmark-data, flow cell PBC50106
set -euo pipefail

DATASET="d9_mouse_r1041"
BASE="https://ont-basemod-benchmark-data.s3.amazonaws.com"
mkdir -p "${DATASET}/pod5_files"
cd "${DATASET}"

# 1. Download M. musculus GRCm39 / mm39 reference genome
if [ ! -f ref.fa ]; then
    wget -qO ref.fa.gz "${BASE}/Analysis/Reference/mouse_mm39.fa.gz"
    gunzip -f ref.fa.gz
fi

# 2. Download the first 10 POD5 files (_0 .. _9) from run1 (flow cell PBC50106)
for idx in $(seq 0 9); do
    fname="PBC50106_572ae66b_714ef0e5_${idx}.pod5"
    [ -f "pod5_files/${fname}" ] || wget -c -O "pod5_files/${fname}" "${BASE}/Raw/pod5/mammals/mouse/mouse_brain/mouse_brain_run1_5kHz/${fname}"
done

# -----------------------------------------------------------------------------
# Optional downstream preparation (benchmark pipeline)
# Chemistry : R10.4.1 e8.2, FLO-PRO114M, SQK-LSK114-XL, 5 kHz
# Dorado    : 2.2.0 (SUP: dna_r10.4.1_e8.2_400bps_sup@v5.2.0, HAC: dna_r10.4.1_e8.2_400bps_hac@v6.1.0)
# minimap2  : v2.31 (-x lr:hq)
#
#   SCRIPTS=/path/to/rawhash2/test/benchmark/scripts
#   DORADO=/path/to/dorado-2.2.0-linux-x64/bin
#
#   # 1. Create 10k-read small subset:
#   bash "${SCRIPTS}/2_create_small_pod5.sh" -i ./pod5_files -o ./small_pod5_files -n 10000 -t 4
#
#   # 2. Reference-aligned basecalling with move tables (SUP & HAC):
#   bash "${SCRIPTS}/3_run_dorado.sh" -b "${DORADO}/dorado" -m "${DORADO}/dna_r10.4.1_e8.2_400bps_sup@v5.2.0" \
#     -r ./ref.fa -i ./pod5_files -o ./dorado-2.2.0-sup -x cuda:0 -f reads_sup.fasta -t 8
#   ln -sfn dorado-2.2.0-sup/reads_sup.fasta reads.fasta
#
#   bash "${SCRIPTS}/3_run_dorado.sh" -b "${DORADO}/dorado" -m "${DORADO}/dna_r10.4.1_e8.2_400bps_hac@v6.1.0" \
#     -r ./ref.fa -i ./pod5_files -o ./dorado-2.2.0-hac -x cuda:0 -f reads_hac.fasta -t 8
#
#   # 3. Standalone minimap2 ground truth & Remora signal refinement:
#   bash "${SCRIPTS}/4_run_minimap2.sh" -i ./reads.fasta -r ./ref.fa -o ./dorado-2.2.0-sup/minimap2 -t 8 -x lr:hq
#   bash "${SCRIPTS}/7_refine_moves_remora.sh" -r -q 20 \
#     -b ./dorado-2.2.0-sup/reads_ref_aligned.bam -p ./pod5_files \
#     -l ../../extern/local_kmer_models/uncalled_r1041_model_only_means.txt \
#     -o ./dorado-2.2.0-sup
# -----------------------------------------------------------------------------

cd ..
