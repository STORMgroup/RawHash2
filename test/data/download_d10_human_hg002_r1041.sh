#!/usr/bin/env bash
# Dataset D10: H. sapiens GIAB HG002 (R10.4.1, 5 kHz, FLO-PRO114M, SQK-LSK114, 16 POD5 files, 11.07 GB, 64,000 reads)
# Source: AWS ONT Open Data giab_2023.05 (flow cell PAO89685)
set -euo pipefail

DATASET="d10_human_hg002_r1041"
BASE="https://ont-open-data.s3.amazonaws.com/giab_2023.05/flowcells/hg002/20230424_1302_3H_PAO89685_2264ba8c/pod5_pass"
mkdir -p "${DATASET}/pod5_files"
cd "${DATASET}"

# 1. Download T2T-CHM13v2.0 (UCSC hs1) reference genome
if [ ! -f ref.fa ]; then
    wget -qO ref.fa.gz "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.fa.gz"
    gunzip -f ref.fa.gz
fi

# 2. Download the exact 16 POD5 files (11.07 GB, 64,000 reads) from flow cell PAO89685
for idx in 97 99 981 982 983 985 986 987 989 991 992 993 995 996 997 999; do
    fname="PAO89685_pass__2264ba8c_afee3a87_${idx}.pod5"
    [ -f "pod5_files/${fname}" ] || wget -c -O "pod5_files/${fname}" "${BASE}/${fname}"
done

# -----------------------------------------------------------------------------
# Optional downstream preparation (benchmark pipeline)
# Chemistry : R10.4.1 e8.2, FLO-PRO114M, SQK-LSK114, 5 kHz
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
