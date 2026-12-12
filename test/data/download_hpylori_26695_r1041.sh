#!/usr/bin/env bash
# Helicobacter pylori 26695 WT (R10.4.1 e8.2, 5 kHz, 1.8 GB single POD5, 42,145 reads)
# Source: ONT base-modification benchmark (Kulkarni et al. 2024)
# Used in the uniform-chemistry 5 kHz 3-species microbial community benchmark.
set -euo pipefail

DATASET="hpylori_26695_r1041"
mkdir -p "${DATASET}/pod5_files"
cd "${DATASET}"

# 1. Download H. pylori 26695 reference genome (RefSeq NC_018939.1 / GCF_000307795.1)
if [ ! -f ref.fa ]; then
    wget -qO ref.fa.gz "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/307/795/GCF_000307795.1_ASM30779v1/GCF_000307795.1_ASM30779v1_genomic.fna.gz"
    gunzip -f ref.fa.gz
fi

# 2. Download R10.4.1 5 kHz POD5 (~1.8 GB)
if [ ! -f pod5_files/HP26695_WT_5kHz.pod5 ]; then
    wget -qO pod5_files/HP26695_WT_5kHz.pod5 \
      "https://ont-basemod-benchmark-data.s3.amazonaws.com/Raw/pod5/bacteria/HP26695_WT_5kHz/HP26695_WT_5kHz.pod5"
fi

# -----------------------------------------------------------------------------
# Optional downstream preparation (required for --small mix & basecalled ground truth)
# Chemistry : R10.4.1 e8.2, 5 kHz
# Dorado    : SUP model (dna_r10.4.1_e8.2_400bps_sup@v5.2.0)
# minimap2  : -x lr:hq
#
#   SCRIPTS=/path/to/rawhash2/test/benchmark/scripts
#   DORADO=/path/to/dorado/bin
#
#   # 1. Create deterministic 10k-read small subset (for --small & --exclude-small):
#   bash "${SCRIPTS}/2_create_small_pod5.sh" -i ./pod5_files -o ./small_pod5_files -n 10000 -t 4
#
#   # 2. Reference-aligned basecalling (needed for base-level ground_truth_abundance.tsv & verify):
#   bash "${SCRIPTS}/3_run_dorado.sh" -b "${DORADO}/dorado" -m "${DORADO}/dna_r10.4.1_e8.2_400bps_sup@v5.2.0" \
#     -r ./ref.fa -i ./pod5_files -o ./dorado-2.2.0-sup -x cuda:0 -f reads_sup.fasta -t 8
#   ln -sfn dorado-2.2.0-sup/reads_sup.fasta reads.fasta
# -----------------------------------------------------------------------------

cd ..
