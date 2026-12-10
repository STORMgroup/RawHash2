#!/usr/bin/env bash
# Dataset D7: D. melanogaster ISO1 (R10.4.1, 4 kHz, FLO-MIN114, SQK-LSK114, 58 POD5 files, 16.31 GB, 229,718 reads)
# Source: AWS ONT Open Data melanogaster_bkim_2023.01 (flow cell FAV70669)
set -euo pipefail

DATASET="d7_dmelanogaster_r1041"
THREADS="${THREADS:-8}"
mkdir -p "${DATASET}/fast5_files" "${DATASET}/pod5_files"
cd "${DATASET}"

# 1. Download D. melanogaster Release 6 plus ISO1 MT reference genome (RefSeq GCF_000001215.4)
if [ ! -f ref.fa ]; then
    wget -qO ref.fa.gz "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz"
    gunzip -f ref.fa.gz
fi

# 2. Download all 58 FAST5 files from AWS ONT Open Data and convert to POD5
aws s3 cp "s3://ont-open-data/contrib/melanogaster_bkim_2023.01/flowcells/D.melanogaster.R1041.400bps/D_melanogaster_1/20221217_1251_MN20261_FAV70669_117da01a/fast5/"     ./fast5_files/ --recursive --no-sign-request

if command -v pod5 &>/dev/null; then
    pod5 convert fast5 -r --one-to-one ./fast5_files -t "${THREADS}" -o ./pod5_files ./fast5_files
    rm -rf ./fast5_files
else
    echo "NOTE: 'pod5' not in PATH. Install pod5 and convert fast5_files/ to pod5_files/."
fi

# -----------------------------------------------------------------------------
# Optional downstream preparation (benchmark pipeline)
# Chemistry : R10.4.1 e8.2, FLO-MIN114, SQK-LSK114, 4 kHz
# Dorado    : 0.9.2 (SUP: dna_r10.4.1_e8.2_400bps_sup@v4.1.0, HAC: dna_r10.4.1_e8.2_400bps_hac@v4.1.0)
# minimap2  : v2.31 (-x map-ont)
#
#   SCRIPTS=/path/to/rawhash2/test/benchmark/scripts
#   DORADO=/path/to/dorado-0.9.2-linux-x64/bin
#
#   # 1. Create 10k-read small subset:
#   bash "${SCRIPTS}/2_create_small_pod5.sh" -i ./pod5_files -o ./small_pod5_files -n 10000 -t 4
#
#   # 2. Reference-aligned basecalling with move tables (SUP & HAC):
#   bash "${SCRIPTS}/3_run_dorado.sh" -b "${DORADO}/dorado" -m "${DORADO}/dna_r10.4.1_e8.2_400bps_sup@v4.1.0" \
#     -r ./ref.fa -i ./pod5_files -o ./dorado-0.9.2-sup -x cuda:0 -f reads_sup.fasta -t 8
#   ln -sfn dorado-0.9.2-sup/reads_sup.fasta reads.fasta
#
#   bash "${SCRIPTS}/3_run_dorado.sh" -b "${DORADO}/dorado" -m "${DORADO}/dna_r10.4.1_e8.2_400bps_hac@v4.1.0" \
#     -r ./ref.fa -i ./pod5_files -o ./dorado-0.9.2-hac -x cuda:0 -f reads_hac.fasta -t 8
#
#   # 3. Standalone minimap2 ground truth & Remora signal refinement:
#   bash "${SCRIPTS}/4_run_minimap2.sh" -i ./reads.fasta -r ./ref.fa -o ./dorado-0.9.2-sup/minimap2 -t 8 -x map-ont
#   bash "${SCRIPTS}/7_refine_moves_remora.sh" -r -q 20 \
#     -b ./dorado-0.9.2-sup/reads_ref_aligned.bam -p ./pod5_files \
#     -l ../../extern/local_kmer_models/uncalled_r1041_model_only_means.txt \
#     -o ./dorado-0.9.2-sup
# -----------------------------------------------------------------------------

cd ..
