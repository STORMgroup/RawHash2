#!/usr/bin/env bash
# Dataset D5: S. cerevisiae diploid NA (R10.4.1, 5 kHz, FLO-PRO114M, SQK-NBD114-24, 10 x 24k-read POD5 chunks = 240,000 reads, 26.24 GB)
# Source: ENA PRJEB89249 / ERR15843876 (single flow cell PBG86154)
set -euo pipefail

DATASET="d5_scerevisiae_r1041"
THREADS="${THREADS:-8}"
mkdir -p "${DATASET}/pod5_files"
cd "${DATASET}"

# 1. Download S. cerevisiae S288C R64 reference genome (RefSeq GCF_000146045.2)
if [ ! -f ref.fa ]; then
    wget -qO ref.fa.gz "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_genomic.fna.gz"
    gunzip -f ref.fa.gz
fi

# 2. Download diploid_NA POD5 archive from ENA and split first 240,000 reads into 10 x 24,000-read POD5 files
wget -qO- "http://ftp.sra.ebi.ac.uk/vol1/run/ERR158/ERR15843876/diploid_NA_POD5.tar.gz" | tar -xz
SRC_POD5="$(find . -maxdepth 3 -name "*diploid_NA*.pod5" -type f | head -n 1)"

if command -v pod5 &>/dev/null && [ -n "${SRC_POD5}" ]; then
    pod5 view -IH "${SRC_POD5}" | head -n 240000 > first_240k_ids.txt || true
    awk 'BEGIN{OFS="\t"; print "read_id","target"} {chunk=int((NR-1)/24000); printf "%s\tcerev_new_%03d.pod5\n", $1, chunk}' first_240k_ids.txt > subset_summary.tsv
    pod5 subset -t "${THREADS}" --summary subset_summary.tsv --columns target -o pod5_files "${SRC_POD5}"
    rm -f first_240k_ids.txt subset_summary.tsv "${SRC_POD5}"
else
    echo "NOTE: 'pod5' not in PATH. Extract first 240,000 reads from ${SRC_POD5:-diploid_NA.pod5} into pod5_files/."
fi

# -----------------------------------------------------------------------------
# Optional downstream preparation (benchmark pipeline)
# Chemistry : R10.4.1 e8.2, FLO-PRO114M, SQK-NBD114-24, 5 kHz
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
