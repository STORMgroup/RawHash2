<!-- Repository continuity notice -->
> [!NOTE]
> **Active Development, Pre-Release Notice & Earlier Versions**
>
> RawHash was originally developed at [**CMU-SAFARI/RawHash**](https://github.com/CMU-SAFARI/RawHash) (v1.0 – v2.1):
>
> [![CMU-SAFARI/RawHash Stars](https://img.shields.io/github/stars/CMU-SAFARI/RawHash?style=social)](https://github.com/CMU-SAFARI/RawHash) [![CMU-SAFARI/RawHash Forks](https://img.shields.io/github/forks/CMU-SAFARI/RawHash?style=social)](https://github.com/CMU-SAFARI/RawHash/network/members) [![Earlier Releases](https://img.shields.io/github/v/release/CMU-SAFARI/RawHash?label=earlier%20releases&color=blue)](https://github.com/CMU-SAFARI/RawHash/releases)
>
> Active development now continues here in [**STORMgroup/RawHash2**](https://github.com/STORMgroup/RawHash2). The latest stable citable release is [**v2.2.1**](https://github.com/STORMgroup/RawHash2/releases/tag/v2.2.1) on `main`. This **`rawhash2.5`** branch is a **pre-release** integrating our next-generation R10.x mapping engine developed as part of **RawGate** (manuscript in preparation).

<p align="center" width="100%">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./gitfigures/rawhash2-logo-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="./gitfigures/rawhash2-logo.png">
    <img width="72%" alt="RawHash2 with Rawsamble" src="./gitfigures/rawhash2-logo.png">
  </picture>
</p>

<p align="center">
  <a href="https://github.com/STORMgroup/RawHash2/releases"><img alt="Latest Release" src="https://img.shields.io/github/v/release/STORMgroup/RawHash2?label=latest%20release&color=blue"></a>
  <a href="./LICENSE"><img alt="License" src="https://img.shields.io/github/license/STORMgroup/RawHash2"></a>
  <a href="https://github.com/STORMgroup/RawHash2/actions/workflows/release.yml"><img alt="Release Build" src="https://img.shields.io/github/actions/workflow/status/STORMgroup/RawHash2/release.yml?label=release%20CI"></a>
</p>

# RawHash2 Overview

RawHash2 is a hash-based mechanism to map raw nanopore signals to a reference genome in real time without basecalling. It 1) builds a compact hash-table index from the expected signal of a reference genome and 2) incrementally maps raw nanopore signal chunks to the reference genome fast enough to keep up with real-time sequencing even on mammalian genomes (e.g., mouse and human).

Rawsamble is an all-vs-all raw signal overlapping mechanism integrated into RawHash2 that finds overlaps between raw signals without a reference genome. Its PAF output can be passed directly to assemblers such as `miniasm` to construct *de novo* assemblies.

<p align="center" width="100%">
    <img width="50%" src="./gitfigures/overview.png">
</p>

RawHash2 supports **POD5** (recommended, ONT default), **FAST5**, **SLOW5**, and **BLOW5** signal formats. When the prefix of a read can be confidently mapped in adaptive mode, RawHash2 terminates early and outputs mapping coordinates and diagnostic tags in PAF format (following the [UNCALLED](https://github.com/skovaka/UNCALLED) / [Sigmap](https://github.com/haowenz/sigmap) convention).

# What is New in v2.5 (Pre-Release, Developed as Part of RawGate)

* **Next-generation R10.x engine (now the default):**
  1. **Activity-gated robust block normalization (`--robust-norm`, on by default for R10):** handles sustained flat stalls (`>= 1,000` samples), whole-chunk leading stalls, and long-read DC drift using a single non-stall sample basis.
  2. **TV denoising + 0D persistent extrema (`--seg-method persistence`):** replaces Welch's t-test segmentation on R10.x with speed-scaled total-variation denoising and persistent peak/valley extraction, with dynamic chunk-boundary carry-over.
  3. **Peak/valley mixed-radix quantization & margin-robust reference seeding:** reference-side seed selection (`--robust-seeds`) chooses the most edge-robust seed per window, paired with query-side soft boundary-flip probing (`--probe-budget`, default `9`).
  4. **Speed-invariant coordinates & runner-up ratio decision rule:** handles both 4 kHz and 5 kHz R10.4 / R10.4.1 chemistries without per-run sampling-rate tuning (at 4 kHz, a 4,000-sample chunk spans 1.0 s instead of 0.8 s), and uses the best-vs-runner-up chain score ratio (`--runner-up-ratio`) for adaptive termination.
* **Persistence-based Rawsamble (`r10ava`, `r10ava-fast`, `r10ava-short`):** extends v2.5 persistence extrema, robust normalization, speed-invariant bp coordinates, and multithreaded signal indexing to all-vs-all overlapping, with an `8G` base-pair default index batch size (`-I NUM`, matching `minimap2`) for both reference mapping and signal overlapping.
* **Unified presets & tiered CLI help:** `-x r10` (default, genomes `< 500 Mb`) and `-x r10large` (genomes `>= 500 Mb`, e.g., mouse/human) for read mapping, and `-x r10ava` (universal default), `-x r10ava-fast`, and `-x r10ava-short` for Rawsamble overlapping.
* **POD5 v0.3.49:** upgraded POD5 integration (shared `libpod5_format.so` default on Linux with relocatable `$ORIGIN/../lib` RPATH packaging; `POD5_STATIC=1` / `-DPOD5_STATIC=ON` optional).
* **v2.2.1 foundation included:** CMake + standalone GNU Make builds, pure C99 core, external segmentation (`--peaks-file`, `--events-file`, `--events-pos-file`, `--moves-file`) with offset-indexed batch loading and arbitrary line length, RawAlign DTW CIGAR output, multithreaded SLOW5 I/O, beta MinKNOW gRPC streaming (`--live`), and Rawsamble (*Bioinformatics*, 2026).

# Installation

## Prerequisites

| Requirement | Linux | macOS |
|---|---|---|
| C / C++ compiler | **GCC 11+** (`gcc`/`g++` 11+; or Clang 13+ with libstdc++ 11+) | Xcode Command Line Tools (Apple Clang; Apple Silicon `arm64` for POD5) |
| Build tools | GNU Make; CMake 3.16+ (recommended) | GNU Make; CMake 3.16+ (recommended) |
| Libraries & utilities | `zlib` dev headers (`zlib1g-dev` / `zlib-devel`), `curl` or `wget` | System `zlib` and `curl` (included) |

> **Compiler notes:**
> * **POD5 (default):** When POD5 support is enabled, all source files are compiled as C++11 and linked against POD5 v0.3.49. On Linux, RawHash2 links dynamically against `libpod5_format.so` by default (requires glibc 2.28+ / GCC 7+ libstdc++; static linking via `POD5_STATIC=1` or `-DPOD5_STATIC=ON` requires GCC 14+). On macOS, pre-built POD5 v0.3.49 archives are available for **Apple Silicon (`arm64`) only**; Intel macOS (`x86_64`) requires disabling POD5 (`NOPOD5=1` or `-DENABLE_POD5=OFF`).
> * **Custom compiler or Conda toolchain:** On older Linux clusters, pass `CXX=/path/to/g++ CC=/path/to/gcc` (Make) or `-DCMAKE_CXX_COMPILER=/path/to/g++ -DCMAKE_C_COMPILER=/path/to/gcc` (CMake), or use Conda: `conda create -n rawhash2-build cxx-compiler cmake make zlib`.
> * **Pure C99 build (no POD5/HDF5/gRPC):** With `make NOPOD5=1` (or `-DENABLE_POD5=OFF`), RawHash2 compiles as pure C99 with any C99-compatible C compiler (`gcc`, `clang`, etc.), though POD5 input will not be available.
> * **CPU portability:** Default builds compile with `-march=native` for maximum speed on the build host. For heterogeneous clusters or release binaries, add `PORTABLE=1` (Make) or `-DPORTABLE=ON` (CMake) to target portable `x86-64-v2` (or override with `MARCH=...` / `-DARCH_FLAG=...`).

## Quick Start

* **Option 1: Stable release binaries (`v2.2.1`)** — see [GitHub Releases](https://github.com/STORMgroup/RawHash2/releases) for portable pre-built `Linux-x86_64` and `macOS-arm64` tarballs, or the submodule-complete source tarball (GitHub's auto-generated "Source code" archives do **not** include submodules).
* **Option 2: Build the `rawhash2.5` pre-release from GitHub (`--recursive` is required for submodules):**

```bash
git clone --recursive -b rawhash2.5 https://github.com/STORMgroup/RawHash2.git rawhash2
cd rawhash2

# Recommended: CMake
make cmake

# Alternative: GNU Make (no CMake required)
make
```

Both methods produce `bin/rawhash2` with **POD5 support enabled by default**.

## Build Options (HDF5, SLOW5, POD5, Debug, Portable)

### Using CMake (Recommended)

```bash
# Default build (POD5 only, -march=native)
make cmake

# Portable cross-CPU build (-march=x86-64-v2 on x86_64)
make cmake CMAKE_OPTS="-DPORTABLE=ON"

# Enable additional signal formats
make cmake CMAKE_OPTS="-DENABLE_HDF5=ON -DENABLE_SLOW5=ON"
make cmake CMAKE_OPTS="-DENABLE_HDF5=ON -DUSE_SYSTEM_HDF5=ON"
make cmake CMAKE_OPTS="-DENABLE_POD5=OFF"

# Debug / profiling / sanitizers
make cmake CMAKE_OPTS="-DCMAKE_BUILD_TYPE=Debug -DENABLE_ASAN=ON"
make cmake CMAKE_OPTS="-DENABLE_PROFILING=ON"
make cmake CMAKE_OPTS="-DENABLE_TSAN=ON"
```

### Using Make (No CMake Required)

```bash
make                        # Default (POD5 only, -march=native)
make PORTABLE=1             # Portable (-march=x86-64-v2 on x86_64)
make NOPOD5=1               # Pure C99 without POD5
make NOHDF5=0 NOSLOW5=0     # Enable HDF5 and SLOW5 alongside POD5
make DEBUG=1                # Debug build with AddressSanitizer
make PROFILE=1              # Profiling build (-DPROFILERH=1)
make subset                 # Rebuild rawhash2 without rebuilding extern/
```

## MinKNOW Integration and Adaptive Sampling (BETA)

RawHash2 supports real-time adaptive sampling via the MinKNOW gRPC API (`--live`), tested with both the [Icarust](https://github.com/LooseLab/Icarust) simulator and MinKNOW sequencers:

```bash
# 1. Install dependencies (Linux via conda; macOS: brew install grpc cmake)
conda create -n rawhash2-live cmake make cxx-compiler libgrpc protobuf
conda activate rawhash2-live

# 2. Build with gRPC support
make cmake CMAKE_OPTS="-DENABLE_GRPC=ON"

# 3. Build an R10.x index and stream live from MinKNOW (or run bash live/test_live.sh with Icarust)
bin/rawhash2 -x r10 -p extern/local_kmer_models/uncalled_r1041_model_only_means.txt -d ref.ind ref.fa
bin/rawhash2 -x r10 --live --live-host <host> --live-port 8004 \
  --live-tls --live-tls-cert /path/to/ca.crt -t 16 ref.ind > live.paf
```

For full setup, Icarust simulation (`live/test_live.sh`), architecture, and troubleshooting details, see **[live/LIVE.md](live/LIVE.md)**.

# Usage

## Getting Help (Tiered CLI Help)

```bash
rawhash2 -h                # Standard usage, R10.x presets, and common parameters
rawhash2 --help-advanced   # Probing, chaining, normalization, external segmentation, debug flags
rawhash2 --help-all        # Print all options together
```

## Presets at a Glance

RawHash2 v2.5 defaults to **`-x r10`** (no `-x` flag required for R10.x genomes `< 500 Mb`). Use **`-x r10large`** for genomes `>= 500 Mb` (e.g., mouse, human).

| Preset | Use Case | Key Settings |
|---|---|---|
| **`r10`** *(default)* | R10.4 / R10.4.1 genomes `< 500 Mb` (viral, bacterial, yeast, fly, plants) | `k=9, e=11, w=2`, persistence, `--probe-budget 9`, `--robust-norm` |
| **`r10large`** *(alias: `r10fast`)* | R10.4 / R10.4.1 large genomes `>= 500 Mb` (e.g., mouse, human) | `k=9, e=13, w=4` (same query parameters as `r10`) |
| **`rna`** | Direct RNA (`SQK-RNA004`, 4 kHz) real-time transcriptome mapping (default) | `k=9, e=10, w=2`, poly(A) trim, adaptive event-rate gate, SW+DTW verification |
| **`rna-fast`** | Direct RNA (`SQK-RNA004`, 4 kHz) higher-throughput / lower-RAM mode | `k=9, e=11, w=2`, single-scale seeding, adaptive event-rate gate |
| **`r10ava`** | R10.x all-vs-all overlapping (Rawsamble universal default) | `k=9, e=14, w=4`, persistence, `--probe-budget 3`, `--bw 2000`, `--chain-gap-scale 0.5`, `--occ-frac 0.001` |
| **`r10ava-fast`** *(alias: `r10ava-large`)* | R10.x faster / lower-RAM overlapping for large or deep datasets | `k=9, e=13, w=4`, `--probe-budget 0`, `--min-score 30`, `--min-score2 50` |
| **`r10ava-short`** *(alias: `r10ava-viral`)* | R10.x overlapping for ultra-short viral/small-pool datasets (`< 1 kb` amplicons) | `k=9, e=11, w=2`, `--probe-budget 3`, `--min-score 20`, `--min-score2 50`, `--min-anchors 3` |

**Tuning tips:**
* **Sensitivity / speed dial (`--probe-budget`):** Both `-x r10` and `-x r10large` default to `--probe-budget 9` (boundary-flip soft probes per query seed). Lowering toward `0` increases speed; raising slightly improves short-read recall at higher CPU cost.
* **Medium-size genomes (~150–500 Mb):** Passing `-e 12 -w 2` (at both indexing and mapping) or switching to `-x r10large` offers higher throughput with a modest sensitivity trade-off.
* For backward-compatibility options (`--help-legacy`), see `rawhash2 --help-legacy`.

## Indexing and Mapping

Pre-building the index (`-d ref.ind`) is strongly recommended for real-time applications. Use the 9-mer R10.4.1 pore model at `extern/local_kmer_models/uncalled_r1041_model_only_means.txt`:

```bash
# Standard R10.x genome (< 500 Mb): -x r10 (default)
rawhash2 -x r10 -t 32 -p extern/local_kmer_models/uncalled_r1041_model_only_means.txt \
  -d ref.ind test/data/d4_ecoli_r1041/ref.fa
rawhash2 -x r10 -t 32 -o mapping.paf ref.ind test/data/d4_ecoli_r1041/pod5_files/

# Large / mammalian R10.x genome (>= 500 Mb, e.g., mouse or human): -x r10large
rawhash2 -x r10large -t 32 -p extern/local_kmer_models/uncalled_r1041_model_only_means.txt \
  -d human.ind test/data/d10_human_hg002_r1041/ref.fa
rawhash2 -x r10large -t 32 -o mapping.paf human.ind test/data/d10_human_hg002_r1041/pod5_files/

# Full-signal (non-adaptive) mapping: map entire reads instead of stopping early
rawhash2 -x r10 --disable-adaptive -t 32 -o mapping_full.paf ref.ind test/data/d4_ecoli_r1041/pod5_files/
```

Inputs can be directories of signal files (POD5, FAST5, SLOW5, BLOW5), individual files, or glob patterns. For large datasets (thousands of files), pass directories rather than individual file paths.

## Direct RNA (SQK-RNA004) Transcriptome Mapping

This branch adds real-time direct RNA (`SQK-RNA004`, 4 kHz) raw-signal mapping against compacted gene-level transcriptomes using the 9-mer RNA004 pore model (`extern/kmer_models/rna004/9mer_levels_v1.txt`).

```bash
# 1. Build the gene-level transcriptome compactor
gcc -O3 scripts/compact_tx_by_gene.c -o bin/compact_tx_by_gene -lz -lm

# 2. Prepare and compact a transcriptome (GENCODE human/mouse or Ensembl yeast)
python3 scripts/prepare_transcriptome.py gencode \
  --transcripts gencode.v47.transcripts.fa.gz \
  --gtf gencode.v47.annotation.gtf.gz \
  --prefix gencode.v47 --out-dir ref_rna/ \
  --compactor bin/compact_tx_by_gene --compact-out ref_rna/gencode.v47.compact.fa

# 3. Build the Direct RNA index (-x rna default, or -x rna-fast)
rawhash2 -x rna -t 16 -p extern/kmer_models/rna004/9mer_levels_v1.txt \
  -d ref_rna/gencode.v47.rna.ind ref_rna/gencode.v47.compact.fa

# 4. Map Direct RNA signals in real-time (adaptive) mode
rawhash2 -x rna -t 16 -o rna_mapping.paf ref_rna/gencode.v47.rna.ind reads.pod5

# Optional: full-strand (non-adaptive) mapping, or faster preset (-x rna-fast)
rawhash2 -x rna --disable-adaptive -t 16 -o rna_full.paf ref_rna/gencode.v47.rna.ind reads.pod5
```

For hybrid workflows, unmapped gate-passing reads (`er:f:` at or above the calibrated run threshold and processed signal `ps:i: <= 80000` samples, i.e., `<= 20 s` at 4 kHz) can be passed directly to `dorado basecaller --read-ids` on the original POD5 file.

## PAF Output Format & Custom Tags

RawHash2 outputs standard 12-column PAF records (using `*` for unmapped reads) followed by diagnostic tags:

| Tag | Type | Meaning |
|---|---|---|
| `mt:f` | float | Per-read mapping wall time (ms) |
| `ci:i` | int | Decision chunk index (1-based; total chunks processed if unmapped) |
| `sl:i` | int | Total raw samples processed for this read |
| `cm:i` | int | Number of anchors in the best chain |
| `nc:i` | int | Number of candidate chains |
| `s1:i` | int | Best chain chaining score |
| `s2:i` | int | Best overlapping runner-up chain score |
| `sm:f` | float | Mean chaining score across candidate chains |
| `ur:f` | float | Unique-seed ratio (`1 - rep_len / qlen`, computed on tier-0 seeds only) |
| `rr:i` | int | Number of adaptive normalization regime resets (`--robust-norm`) |
| `sc:i` | int | Number of whole stall chunks skipped (`--robust-norm`) |
| `alns:f` / `aln:s` | float / string | DTW alignment score and CIGAR string (when `--dtw-output-cigar` is enabled) |

# Functionalities

## Signal Alignment (RawAlign)

RawHash2 integrates DTW-based signal alignment ([RawAlign](https://doi.org/10.1109/ACCESS.2024.3520669)). DTW alignment operates on t-test events (`-x r10-ttest` or `-x r9`); build the index with `--store-sig`, then enable chain evaluation and optional CIGAR output:

```bash
rawhash2 -x r10-ttest -d ref.ind -p extern/local_kmer_models/uncalled_r1041_model_only_means.txt --store-sig -t 32 ref.fa
rawhash2 -x r10-ttest -t 32 --dtw-evaluate-chains --dtw-output-cigar ref.ind pod5_files/ > mapping.paf
```

Key options: `--dtw-border-constraint` (`global`, `sparse`, `local`; default `sparse`), `--dtw-fill-method` (`full` or `banded[=FRAC]`; default `banded`), `--dtw-match-bonus` (`0.4`), `--dtw-min-score` (`20.0`).

## External & Reference-Guided Segmentation

By default in v2.5, RawHash2 segments raw signal via **TV denoising + 0D persistent extrema** (`--seg-method persistence`). You can alternatively supply pre-computed or reference-guided segmentation (e.g., Dorado move tables or Remora-refined peaks):

| Option | Input Format (tab-separated, one line per read) | Use Case |
|---|---|---|
| `--peaks-file` | `read_id  peak1 peak2 ... peakN` | Pre-computed or Remora reference-guided segment boundaries (applies trimmed-span robust normalization) |
| `--events-file` | `read_id  ev1 ev2 ... evN` | Pre-computed normalized event values |
| `--events-pos-file` | `read_id  pos1 pos2 ... posN` | End sample position per event in `--events-file` (enables chunk-by-chunk adaptive mapping) |
| `--moves-file` | `read_id  mv:B:c,STRIDE,0,1,...  ts:i:OFFSET` | Dorado move tables |

When querying a v2.5 persistence index (`-x r10` / `-x r10large`), external peaks/moves/events automatically pass through persistent extrema extraction to match the index encoding. By default, external files are offset-indexed and loaded per batch for bounded RAM (pass `--no-index-ext-data` to load fully into RAM upfront).

```bash
# Extract move tables from a Dorado BAM (requires samtools)
test/scripts/extract_moves_from_bam.sh reads_dorado.bam > moves.tsv

# Map with Dorado moves or Remora-refined peaks (reference-guided segmentation)
rawhash2 -x r10 --disable-adaptive --peaks-file peaks_refined.tsv -t 32 ref.ind pod5_files/ > mapping_peaks.paf
```

## Sequence Until (Real-Time Abundance Estimation)

Sequence Until monitors per-taxon relative abundance online and stops once every taxon either meets the target simultaneous confidence-interval precision (`--su-rel-tol`, default `0.20`) or has its upper confidence bound below the abundance floor (`--su-min-abund`, default `0.01`), screened for non-stationary mapped composition drift by a split-half test (`--su-drift-alpha`, default `0.01`). Note: Sequence Until operates on single-pass streaming runs, assumes the major organisms present in the sample are represented in the reference index, and requires a single-part index; `--su-unit reads` is the primary validated mode (`--su-unit samples` is experimental). Reference contigs formatted as `TAXON|contig` are automatically grouped by taxon (or supply `--taxon-map contig_to_taxon.tsv`).

```bash
rawhash2 -x r10large -t 32 --sequence-until ref.ind pod5_files/ > mapping.paf
```

Key parameters: `--su-rel-tol` (`0.20`), `--su-min-abund` (`0.01`), `--su-alpha` (`0.05`), `--su-drift-alpha` (`0.01`), `--su-unit` (`reads` [default] or `samples` [experimental]), `--taxon-map`, `--test-frequency` (`500`), `--min-reads` (`1000`).

## Rawsamble (All-vs-All Overlapping for *De Novo* Assembly)

Rawsamble builds an index directly from raw signals and finds all-vs-all overlaps without a reference genome:

```bash
# R10.x indexing + all-vs-all overlapping (default: -I 8G index batch size)
rawhash2 -x r10ava -p extern/local_kmer_models/uncalled_r1041_model_only_means.txt \
  -d ava.ind -t 32 test/data/d5_scerevisiae_r1041/pod5_files/
rawhash2 -x r10ava -t 32 ava.ind test/data/d5_scerevisiae_r1041/pod5_files/ > ava.paf

# Construct unitig assembly graph directly with miniasm
miniasm ava.paf > ava.gfa
```

R10.x overlap presets:
* **`r10ava`** *(universal default)*: balanced accuracy and speed across low-, medium-, and high-coverage long-read and metagenomic datasets (`e=14, w=4, --probe-budget 3`).
* **`r10ava-fast`** *(alias: `r10ava-large`)*: faster, lower-memory zero-probing overlapping (`e=13, w=4, --probe-budget 0`) for very large or ultra-deep datasets.
* **`r10ava-short`** *(alias: `r10ava-viral`)*: denser seeds and lower chaining thresholds (`e=11, w=2, --min-score2 50, --min-anchors 3`) tailored for ultra-short viral / small-pool amplicon datasets (`< 1 kb`, e.g., SARS-CoV-2). For larger short-read bacterial pools (~1–2 kb), use `-x r10ava-sensitive` (higher recall) or `-x r10ava` (higher precision).

**Important Rawsamble notes:**
* **Same-strand overlapping (`~2x` total assembly length):** Because raw nanopore signals are read directionally (5'→3') without reverse-complement signals, Rawsamble finds same-strand overlaps and `miniasm` assembles forward (`+`) and reverse (`-`) strands separately (~2× genome length at full coverage). For controlled sequence-space comparisons, compare against `minimap2 -x ava-ont --for-only` (and use both-strand `minimap2 -x map-ont` for ground-truth read-to-reference evaluation).
* **Index batch size & RAM (`-I NUM`, default `8G`):** The default `8G` batch size matches `minimap2`. On memory-constrained systems, pass a smaller batch size (e.g., `-I 2G` or `-I 4G`).
* **Reproducing the published Rawsamble paper (*Bioinformatics*, 2026):** In v2.5, `-x r10ava`, `-x r10ava-large` (`r10ava-fast`), and `-x r10ava-viral` (`r10ava-short`) switched to persistence-based seeding. To reproduce the published Rawsamble paper, use RawHash2 `v2.2.x` (or see `--help-legacy`).

## Troubleshooting

* **macOS Gatekeeper on downloaded release binaries:** If macOS blocks a browser-downloaded release tarball, clear the quarantine attribute once:
  ```bash
  xattr -dr com.apple.quarantine RawHash2-<version>-macOS-arm64/
  ```
* **FAST5 VBZ compression (when HDF5 is enabled):** Install `ont_vbz_hdf_plugin` (`conda install ont_vbz_hdf_plugin`) or set `export HDF5_PLUGIN_PATH=/path/to/hdf5/plugins/lib`.
* **Preset matching:** Indexing and mapping should use the same preset family (`-x r10` or `-x r10large`).

# Reproducing the Results

See **[test/README.md](test/README.md)** for prerequisites, the 10-dataset R10.x benchmark suite ([test/data/README.md](test/data/README.md)), evaluation scripts ([test/evaluation/README.md](test/evaluation/README.md)), and the modular Dorado/Remora/RawHash2 benchmarking scripts ([test/benchmark/README.md](test/benchmark/README.md)).

# Upcoming Features

* Policy-based adaptive sampling decisions (target vs. non-target classification, abundance thresholds).
* Sequence Until + live mode integration for real-time abundance monitoring.
* Channel-subset ejection controls (e.g., even/odd channels).

# Citing RawHash, RawHash2, Rawsamble, and RawAlign

If you use RawHash or RawHash2 in your work, please cite:

```bibtex
@article{firtina_rawhash_2023,
	title = {{RawHash}: enabling fast and accurate real-time analysis of raw nanopore signals for large genomes},
	author = {Firtina, Can and Mansouri Ghiasi, Nika and Lindegger, Joel and Singh, Gagandeep and Cavlak, Meryem Banu and Mao, Haiyu and Mutlu, Onur},
	journal = {Bioinformatics},
	volume = {39},
	number = {Supplement_1},
	pages = {i297-i307},
	month = jun,
	year = {2023},
	doi = {10.1093/bioinformatics/btad272},
	issn = {1367-4811},
	url = {https://doi.org/10.1093/bioinformatics/btad272},
}

@article{firtina_rawhash2_2024,
	title = {{RawHash2}: mapping raw nanopore signals using hash-based seeding and adaptive quantization},
	volume = {40},
	issn = {1367-4811},
	url = {https://doi.org/10.1093/bioinformatics/btae478},
	doi = {10.1093/bioinformatics/btae478},
	number = {8},
	journal = {Bioinformatics},
	author = {Firtina, Can and Soysal, Melina and Lindegger, Joël and Mutlu, Onur},
	month = aug,
	year = {2024},
	pages = {btae478},
}
```

If you use Rawsamble (all-vs-all overlapping integrated in RawHash2), please also cite:

```bibtex
@article{firtina2026rawsamble,
	title = {{Rawsamble}: Overlapping Raw Nanopore Signals using a Hash-based Seeding Mechanism},
	author = {Firtina, Can and Mordig, Maximilian and Mustafa, Harun and Goswami, Sayan and Mansouri Ghiasi, Nika and Mercogliano, Stefano and Eris, Furkan and Lindegger, Joël and Kahles, Andre and Mutlu, Onur},
	journal = {Bioinformatics},
	year = {2026},
	month = feb,
	doi = {10.1093/bioinformatics/btag087},
	url = {https://doi.org/10.1093/bioinformatics/btag087},
}
```

If you use RawAlign (DTW signal alignment integrated in RawHash2), please also cite:

```bibtex
@article{lindegger_rawalign_2024,
	title = {{RawAlign}: {Accurate, Fast, and Scalable Raw Nanopore Signal Mapping via Combining Seeding and Alignment}},
	author = {Lindegger, Joël and Firtina, Can and Ghiasi, Nika Mansouri and Sadrosadati, Mohammad and Alser, Mohammed and Mutlu, Onur},
	journal = {IEEE Access},
	year = {2024},
	month = dec,
	doi = {10.1109/ACCESS.2024.3520669},
	url = {https://doi.org/10.1109/ACCESS.2024.3520669},
}
```

# Acknowledgement

The RawHash2 v2.5 R10.x mapping, seeding, and robust normalization improvements were developed as part of **RawGate** (manuscript in preparation).

RawHash2 uses [klib](https://github.com/attractivechaos/klib), code snippets from [Minimap2](https://github.com/lh3/minimap2) (pipelining, hash table usage, DP and RMQ chaining), and segmentation parameter inspiration from [Sigmap](https://github.com/haowenz/sigmap). DTW alignment follows RawAlign (see citation above).
