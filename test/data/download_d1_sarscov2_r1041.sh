#!/usr/bin/env bash
# Dataset D1: SARS-CoV-2 (R10.4.1, 5 kHz, SQK-RBK114-24, 10 POD5 files, 1.14 GB, 208,408 reads)
# Source: SquiDBase SQB000004 (https://squidbase.org) — 10 SARS-CoV-2 POD5 files
set -euo pipefail

DATASET="d1_sarscov2_r1041"
mkdir -p "${DATASET}/pod5_files"
cd "${DATASET}"

# 1. Download SARS-CoV-2 Wuhan-Hu-1 reference genome (RefSeq GCF_009858895.2 / ASM985889v3)
if [ ! -f ref.fa ]; then
    wget -qO ref.fa.gz "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/858/895/GCF_009858895.2_ASM985889v3/GCF_009858895.2_ASM985889v3_genomic.fna.gz"
    gunzip -f ref.fa.gz
fi

# 2. Download the 10 SARS-CoV-2 POD5 files from SquiDBase accession SQB000004.
# SquiDBase serves files via time-limited signed URLs generated on https://squidbase.org.
# Required files (10 files, 1.14 GB total):
#   2697049_SARS-CoV-25.pod5  2697049_SARS-CoV-26.pod5  2697049_SARS-CoV-27.pod5
#   2697049_SARS-CoV-28.pod5  2697049_SARS-CoV-29.pod5  2697049_SARS-CoV-30.pod5
#   2697049_SARS-CoV-31.pod5  2697049_SARS-CoV-32.pod5  2697049_SARS-CoV-69.pod5
#   2697049_SARS-CoV-70.pod5
#
# If you have a file of signed URLs from SquiDBase (one URL per line), pass it via:
#   SQUIDBASE_URLS=/path/to/sqb000004_sarscov2_urls.txt bash download_d1_sarscov2_r1041.sh
if [ -n "${SQUIDBASE_URLS:-}" ] && [ -f "${SQUIDBASE_URLS}" ]; then
    while IFS= read -r url; do
        [ -z "${url}" ] && continue
        fname="$(basename "${url%%\?*}")"
        [ -f "pod5_files/${fname}" ] || curl -fL --retry 5 -o "pod5_files/${fname}" "${url}"
    done < "${SQUIDBASE_URLS}"
else
    echo "NOTE: SquiDBase (https://squidbase.org, accession SQB000004) requires signed download URLs."
    echo "      Download the 10 2697049_SARS-CoV-*.pod5 files listed above into ${DATASET}/pod5_files/,"
    echo "      or re-run with SQUIDBASE_URLS=/path/to/urls.txt."
fi

# -----------------------------------------------------------------------------
# Optional downstream preparation (benchmark pipeline)
# Chemistry : R10.4.1 e8.2, FLO-MIN114, SQK-RBK114-24, 5 kHz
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
