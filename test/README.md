# Reproducing the Results (R10.x Benchmark Suite)

This directory contains dataset download scripts (`data/`), per-dataset evaluation suites (`evaluation/`), modular Dorado/minimap2/Remora/RawHash2 benchmarking scripts (`benchmark/`), and analysis tools (`scripts/`).

## Prerequisites

* **RawHash2 (`bin/rawhash2`):** Build from the repository root (`make cmake` or `make`). The evaluation scripts automatically use `bin/rawhash2` from this repository (override with `RAWHASH2_BIN=/path/to/rawhash2`).
* **Minimap2 (v2.30+):** Used to generate ground-truth alignments from basecalled reads (`-x lr:hq` for 5 kHz R10.4.1 SUP/HAC reads, `-x map-ont` for 4 kHz R10.4 reads).
  * [Minimap2 releases](https://github.com/lh3/minimap2/releases)
* **Dorado (`2.2.0` for 5 kHz R10.4.1; `0.9.2` for 4 kHz R10.4 `d2`/`d3`/`d7`):** Used for basecalling and emitting move tables.
* **Samtools (1.17+):** Required for FASTA extraction from BAMs, move-table extraction, and Dorado split-read detection (`pi:Z:` tags) in `scripts/eval_audit.py`.
* **Python 3.10+** with `numpy`, `pod5`, `pysam`, and `tqdm` (plus `ont-remora >= 3.3.0` for reference-guided peak refinement).
* **For Rawsamble overlapping only:** [Miniasm v0.3-r179](https://github.com/lh3/miniasm/releases/tag/v0.3).

### Example Environment Setup (Conda)

```bash
conda create -n rawhash2-eval -c conda-forge -c bioconda python=3.10 numpy samtools minimap2 seqkit
conda activate rawhash2-eval
pip install pod5 pysam tqdm ont-remora

# Optional (for Rawsamble assembly graphs): build miniasm v0.3-r179
wget -q https://github.com/lh3/miniasm/archive/refs/tags/v0.3.tar.gz
tar -xzf v0.3.tar.gz && rm -f v0.3.tar.gz
make -C miniasm-0.3 && cp miniasm-0.3/miniasm "$CONDA_PREFIX/bin/"
```

## Datasets (`d1`–`d10`, R10.4 / R10.4.1)

See **[data/README.md](./data/README.md)** for all 10 R10.x datasets ordered by reference genome size (`29.9 kb` SARS-CoV-2 to `3.12 Gb` Human HG002) and their download scripts:

```bash
cd ./data
```

## Evaluation

### Read Mapping (`d1`–`d10`)

See **[evaluation/read_mapping/README.md](./evaluation/read_mapping/README.md)** to run RawHash2 (`-x r10` for `d1`–`d8`, `-x r10large` for `d9`–`d10`), minimap2 ground truth, and accuracy/throughput comparison:

```bash
cd ./evaluation/read_mapping
```

### Accuracy & Throughput Evaluation (`scripts/eval_audit.py`)

`scripts/eval_audit.py` evaluates RawHash2 PAFs against minimap2 ground truth (`true_mappings.paf`):
* Computes precision, recall, and F1 over all reads as well as truth-mapped, truth-unmapped, unique (`MAPQ=60`), and ambiguous (`MAPQ<60`) subsets, along with coordinate scale ratios, per-chunk accuracy, and throughput (`BP/s`, `ms/read`, `ms/chunk`, `ch/core`).
* **Dorado split-read handling:** Automatically detects Dorado `0.9.2` split-read parent IDs from the sibling `reads_ref_aligned.bam` (`pi:Z:` tags, requires `samtools`) and excludes split parents by default (pass `--include-splits` to include them).
* **Read filtering:** Supports `--exclude-ids` / `--only-ids` for subset scoring and `--peaks-file FILE --filter-failed-peaks` when evaluating Remora peak runs.

```bash
python3 scripts/eval_audit.py mapping.paf -r true_mappings.paf -e mapping.err --chunk-ms 800
```

### Modular Benchmarking Pipeline (Basecalling, Remora Refinement, Evaluation)

See **[benchmark/README.md](./benchmark/README.md)** for step-by-step scripts covering POD5 subsetting, Dorado basecalling, minimap2 truth generation, Remora peak refinement, and RawHash2 evaluation.

### Read Overlapping (Rawsamble)

See **[evaluation/rawsamble/README.md](./evaluation/rawsamble/README.md)** for all-vs-all R10.x overlapping and `miniasm` *de novo* assembly evaluation (`d5_scerevisiae_r1041` long-read assembly and `d4_ecoli_r1041` short-read overlaps).

### Live Streaming Evaluation (MinKNOW / Icarust)

See **[../live/LIVE.md](../live/LIVE.md)** for building with `-DENABLE_GRPC=ON` and running live adaptive sampling with Icarust or a real MinKNOW sequencer.
