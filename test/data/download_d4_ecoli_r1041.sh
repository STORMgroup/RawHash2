#!/usr/bin/env bash
# Dataset D4: E. coli ATCC 25922 (R10.4.1, 5 kHz, SQK-NBD114-96, first 50 of 1,717 POD5 files: batch1..batch50, 2.73 GB, 200,000 reads)
# Source: Hall et al. 2024 (Figshare 45408628), single flow cell FAX33496
set -euo pipefail

DATASET="d4_ecoli_r1041"
mkdir -p "${DATASET}/pod5_files"
cd "${DATASET}"

# 1. Download E. coli CFT073 reference genome (GenBank GCA_000007445.1 / ASM744v1)
if [ ! -f ref.fa ]; then
    wget -qO ref.fa.gz "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/007/445/GCA_000007445.1_ASM744v1/GCA_000007445.1_ASM744v1_genomic.fna.gz"
    gunzip -f ref.fa.gz
fi

# 2. Download POD5 archive and keep natural-sorted batch1..batch50 (single flow cell FAX33496)
wget -qO- "https://figshare.unimelb.edu.au/ndownloader/files/45408628" | tar -x
for i in $(seq 1 50); do
    mv -f "ATCC_25922__202309/ATCC_25922__202309_batch${i}.pod5" pod5_files/
done
rm -rf ATCC_25922__202309

# -----------------------------------------------------------------------------
# Optional downstream preparation (benchmark pipeline)
# Chemistry : R10.4.1 e8.2, FLO-MIN114, SQK-NBD114-96, 5 kHz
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
