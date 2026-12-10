#!/usr/bin/env bash
# Dataset D2: S. aureus JKD6159 (R10.4 e8.1, 4 kHz, SQK-NBD112-96, first 100 of 458 POD5 files, 20.62 GB, 400,000 reads)
# Source: NCBI SRA SRR21386013
set -euo pipefail

DATASET="d2_saureus_r104"
THREADS="${THREADS:-8}"
N_FILES=100

mkdir -p "${DATASET}/fast5_files" "${DATASET}/pod5_files"
cd "${DATASET}"

# 1. Download S. aureus JKD6159 reference genome (RefSeq GCF_000144955.2 / ASM14495v2)
if [ ! -f ref.fa ]; then
    wget -qO ref.fa.gz "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/144/955/GCF_000144955.2_ASM14495v2/GCF_000144955.2_ASM14495v2_genomic.fna.gz"
    gunzip -f ref.fa.gz
fi

# 2. Download FAST5 archive from SRA and convert to POD5 (keep first 100 natural-sorted files: output.00000..00099.pod5)
wget -qO- "https://sra-pub-src-1.s3.amazonaws.com/SRR21386013/S_aureus_JKD6159_ONT_R10.4_fast5.tar.gz.1" | tar -xz -C fast5_files

if command -v pod5 &>/dev/null; then
    mkdir -p all_pod5_files
    pod5 convert fast5 -r --one-to-one ./fast5_files -t "${THREADS}" -o ./all_pod5_files ./fast5_files
    find ./all_pod5_files -name "*.pod5" -type f | sort -V | head -n "${N_FILES}" | while IFS= read -r f; do
        mv -f "$f" ./pod5_files/
    done
    rm -rf ./all_pod5_files ./fast5_files
else
    echo "NOTE: 'pod5' not in PATH. Install pod5 and convert fast5_files/ to pod5_files/ (first ${N_FILES} files)."
fi

# -----------------------------------------------------------------------------
# Optional downstream preparation (benchmark pipeline)
# Chemistry : R10.4 e8.1, FLO-MIN112, SQK-NBD112-96, 4 kHz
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
