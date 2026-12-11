<!-- Repository continuity notice -->
> [!NOTE]
> **Active Development, Pre-Release Notice & Earlier Versions**
>
> RawHash was originally developed at [**CMU-SAFARI/RawHash**](https://github.com/CMU-SAFARI/RawHash) (v1.0 – v2.1):
>
> [![CMU-SAFARI/RawHash Stars](https://img.shields.io/github/stars/CMU-SAFARI/RawHash?style=social)](https://github.com/CMU-SAFARI/RawHash) [![CMU-SAFARI/RawHash Forks](https://img.shields.io/github/forks/CMU-SAFARI/RawHash?style=social)](https://github.com/CMU-SAFARI/RawHash/network/members) [![Earlier Releases](https://img.shields.io/github/v/release/CMU-SAFARI/RawHash?label=earlier%20releases&color=blue)](https://github.com/CMU-SAFARI/RawHash/releases)
>
> Active development now continues here in [**STORMgroup/RawHash2**](https://github.com/STORMgroup/RawHash2). The latest stable citable release is [**v2.2**](https://github.com/STORMgroup/RawHash2/releases/tag/v2.2) on `main`. This **`rawhash2.5`** branch is a **pre-release** integrating our next-generation R10.x mapping engine developed as part of **RawGate** (manuscript in preparation; do not attribute v2.5 benchmark results to the published RawHash2 v2.1 paper).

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
* **Unified presets & tiered CLI help:** `-x r10` (default, genomes `< 500 Mb`) and `-x r10large` (genomes `>= 500 Mb`, e.g., mouse/human) for read mapping, and `-x r10ava` (universal default), `-x r10ava-fast`, and `-x r10ava-short` for Rawsamble overlapping. Legacy R9.4 and R10 t-test presets are clearly separated under `--help-legacy`.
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

* **Option 1: Stable release binaries (`v2.2`)** — see [GitHub Releases](https://github.com/STORMgroup/RawHash2/releases) for portable pre-built `Linux-x86_64` and `macOS-arm64` tarballs, or the submodule-complete source tarball (GitHub's auto-generated "Source code" archives do **not** include submodules).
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

RawHash2 supports real-time adaptive sampling via the MinKNOW gRPC API (`--live`) using three signal sources: a deterministic Python POD5 replay server, the [Icarust](https://github.com/LooseLab/Icarust) simulator, or a real MinKNOW sequencer.

```bash
# 1. Install dependencies (Linux via conda; macOS: brew install grpc cmake)
conda create -n rawhash2-live cmake make cxx-compiler grpcio grpcio-tools libgrpc protobuf
conda activate rawhash2-live

# 2. Build with gRPC support
make cmake CMAKE_OPTS="-DENABLE_GRPC=ON"

# 3. Quick start with POD5 replay (Terminal 1)
pip install grpcio grpcio-tools pod5
python3 live/pod5_replay_server.py --pod5 test/data/d1_sarscov2_r1041/small_pod5_files/small.pod5 --port 10111 --mode uncalibrated

# 4. Index + map live (Terminal 2)
bin/rawhash2 -x r10 -p extern/local_kmer_models/uncalled_r1041_model_only_means.txt -d ref.ind test/data/d1_sarscov2_r1041/ref.fa
bin/rawhash2 --live --live-port 10111 --live-uncalibrated -x r10 -t 16 ref.ind > live.paf
```

For real MinKNOW (with TLS) and full architecture, validation, and troubleshooting details, see **[live/LIVE.md](live/LIVE.md)**.

# Usage

## Getting Help (Tiered CLI Help)

```bash
rawhash2 -h                # Standard usage, R10.x presets, and common parameters
rawhash2 --help-advanced   # Probing, chaining, normalization, external segmentation, debug flags
rawhash2 --help-legacy     # Legacy R9.4 presets, R10 t-test presets, and t-test detector options
rawhash2 --help-all        # Print all options together
```

## Presets at a Glance

RawHash2 v2.5 defaults to **`-x r10`** (no `-x` flag required for R10.x genomes `< 500 Mb`). Use **`-x r10large`** for genomes `>= 500 Mb` (e.g., mouse, human).

| Preset | Use Case | Key Settings |
|---|---|---|
| **`r10`** *(default)* | R10.4 / R10.4.1 genomes `< 500 Mb` (viral, bacterial, yeast, fly, plants) | `k=9, e=11, w=2`, persistence, `--probe-budget 9`, `--robust-norm` |
| **`r10large`** *(alias: `r10fast`)* | R10.4 / R10.4.1 large genomes `>= 500 Mb` (e.g., mouse, human) | `k=9, e=13, w=4` (same query parameters as `r10`) |
| **`r10ava`** | R10.x all-vs-all overlapping (Rawsamble universal default) | `k=9, e=14, w=4`, persistence, `--probe-budget 3`, `--bw 2000`, `--chain-gap-scale 0.5`, `--occ-frac 0.001` |
| **`r10ava-fast`** *(alias: `r10ava-large`)* | R10.x faster / lower-RAM overlapping for large or deep datasets | `k=9, e=13, w=4`, `--probe-budget 0`, `--min-score 30`, `--min-score2 50` |
| **`r10ava-short`** *(alias: `r10ava-viral`)* | R10.x overlapping for ultra-short viral/small-pool datasets (`< 1 kb` amplicons) | `k=9, e=11, w=2`, `--probe-budget 3`, `--min-score 20`, `--min-score2 50`, `--min-anchors 3` |

**Sensitivity / speed dial (`--probe-budget`):** Both `-x r10` and `-x r10large` default to `--probe-budget 9` (boundary-flip soft probes per query seed). Lowering toward `0` increases speed; raising to `11–13` slightly improves short-read recall at higher CPU cost.

> **Legacy R9.4 & R10 t-test presets (`--help-legacy`):**
> * Legacy R9.4 presets are explicitly named **`r9small`** (viral), **`r9`** (`< 500 Mb`), **`r9large`** (`500 Mb–5 Gb`), **`r9faster`** (`> 5 Gb`), and **`ava`** / **`ava-sensitive`** / **`ava-viral`** / **`ava-large`**.
> * Legacy R10 t-test presets are **`r10-ttest`** and **`r10large-ttest`**.
> * Old ambiguous names (`viral`, `sensitive`, `fast`, `faster`) now error with migration hints so legacy R9 scripts cannot silently build an R10 index. The deprecated `--r10` flag is ignored (with a warning) when an explicit `r10*` preset is specified.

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

# Legacy R9.4 mapping (6-mer pore model)
rawhash2 -x r9 -t 32 -p extern/kmer_models/legacy/legacy_r9.4_180mv_450bps_6mer/template_median68pA.model \
  -d ref_r9.ind ref.fa
rawhash2 -x r9 -t 32 -o mapping_r9.paf ref_r9.ind fast5_files/
```

Inputs can be directories of signal files (POD5, FAST5, SLOW5, BLOW5), individual files, or glob patterns. For large datasets (thousands of files), pass directories rather than individual file paths.

## Real-Time Throughput Reference (10k-Read Small Benchmarks, Zen CPU)

Throughput is measured as CPU ms per 4,000-sample chunk (`800 ms` at 5 kHz; `1,000 ms` at 4 kHz):

| Genome & Preset | Genome Size | CPU ms / chunk | Channels / Core | Cores for 512 Channels |
|---|---:|---:|---:|---:|
| *A. thaliana* (`d6`), `-x r10` | 120 Mb | 13.62 ms | 59 | 9 |
| *D. melanogaster* (`d7`, 4 kHz), `-x r10` | 144 Mb | 19.56 ms | 51 | 10 |
| *O. sativa* Rice (`d8`), `-x r10` | 386 Mb | 42.75 ms | 19 | 27 |
| *O. sativa* Rice (`d8`), `-x r10large` | 386 Mb | 2.00 ms | 400 | 2 |
| *H. sapiens* HG002 (`d10`), `-x r10large` | 3.12 Gb | 9.60 ms | 83 | 7 |

*(Numbers above are from the 10k-read small validation sets on branch `rawhash2.5`; full-dataset `d1`–`d10` evaluation is upcoming.)*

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

RawHash2 integrates DTW-based signal alignment ([RawAlign](https://doi.org/10.1109/ACCESS.2024.3520669)). Build the index with `--store-sig`, then enable chain evaluation and optional CIGAR output:

```bash
rawhash2 -d ref.ind -p extern/local_kmer_models/uncalled_r1041_model_only_means.txt --store-sig -t 32 ref.fa
rawhash2 -t 32 --dtw-evaluate-chains --dtw-output-cigar ref.ind pod5_files/ > mapping.paf
```

Key options: `--dtw-border-constraint` (`global`, `sparse`, `local`; default `sparse`), `--dtw-fill-method` (`full` or `banded[=FRAC]`; default `banded`), `--dtw-match-bonus` (`0.4`), `--dtw-min-score` (`20.0`).

## External & Reference-Guided Segmentation

By default in v2.5, RawHash2 segments raw signal via **TV denoising + 0D persistent extrema** (`--seg-method persistence`; legacy Welch's t-test is available via `--seg-method ttest`). You can alternatively supply pre-computed or reference-guided segmentation (e.g., Dorado move tables or Remora-refined peaks):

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

```bash
rawhash2 -t 32 --sequence-until ref.ind pod5_files/ > mapping.paf
```

Key parameters: `--threshold` (`1.5`), `--n-samples` (`5`), `--test-frequency` (`500`), `--min-reads` (`500`).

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
* **`r10ava-short`** *(alias: `r10ava-viral`)*: denser seeds and lower chaining thresholds (`e=11, w=2, --min-score2 50, --min-anchors 3`) tailored for ultra-short viral / small-pool amplicon datasets (`< 1 kb`, e.g., SARS-CoV-2). For larger short-read bacterial pools (~1–2 kb, e.g., `d4` *E. coli*), use `-x r10ava-sensitive` (high recall) or `-x r10ava` (high precision).

Legacy presets (`r10ava-ttest`, `r10ava-sensitive`, and R9.4 `ava` / `ava-sensitive` / `ava-viral` / `ava-large`) remain available under `--help-legacy`.

**Important Rawsamble notes:**
* **Same-strand overlapping (`~2x` total assembly length):** Because raw nanopore signals are read directionally (5'→3') without reverse-complement signals, Rawsamble finds same-strand overlaps and `miniasm` assembles forward (`+`) and reverse (`-`) strands separately (~2× genome length at full coverage). For controlled sequence-space comparisons, compare against `minimap2 -x ava-ont --for-only` (and use both-strand `minimap2 -x map-ont` for ground-truth read-to-reference evaluation).
* **Index batch size & RAM (`-I NUM`, default `8G`):** All-vs-all signal indexing uses roughly **9–16 GB RAM per Gbp** of indexed read signal (~70–130 GB for a full `8G` batch). On memory-constrained systems, pass a smaller batch size (e.g., `-I 2G` or `-I 4G`).
* **Reproducing the published Rawsamble paper (*Bioinformatics*, 2026):** In v2.5, `-x r10ava`, `-x r10ava-large` (`r10ava-fast`), and `-x r10ava-viral` (`r10ava-short`) switched from t-test segmentation to persistence-based seeding. To reproduce the published Rawsamble paper results, use RawHash2 `v2.2.x` (or pass `-x r10ava-ttest`).

## Troubleshooting

* **macOS Gatekeeper on downloaded release binaries:** If macOS blocks a browser-downloaded release tarball, clear the quarantine attribute once:
  ```bash
  xattr -dr com.apple.quarantine RawHash2-2.2.1-macOS-arm64/
  ```
* **FAST5 VBZ compression (when HDF5 is enabled):** Install `ont_vbz_hdf_plugin` (`conda install ont_vbz_hdf_plugin`) or set `export HDF5_PLUGIN_PATH=/path/to/hdf5/plugins/lib`.
* **Preset matching:** Indexing and mapping should use the same preset family (`-x r10` or `-x r10large`).

# Reproducing the Results

See **[test/README.md](test/README.md)** for prerequisites, the 10-dataset R10.x benchmark suite ([test/data/README.md](test/data/README.md)), evaluation scripts ([test/evaluation/README.md](test/evaluation/README.md)), and the modular Dorado/Remora/RawHash2 benchmarking scripts ([test/benchmark/README.md](test/benchmark/README.md)).

# Upcoming Features

* Policy-based adaptive sampling decisions (target vs. non-target classification, abundance thresholds).
* Sequence Until + live mode integration for real-time abundance monitoring.
* Channel-subset ejection controls (e.g., even/odd channels).
* Full-dataset `d1`–`d10` R10.x evaluation benchmarks for v2.5 / RawGate.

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

RawHash2 uses [klib](https://github.com/attractivechaos/klib), code snippets from [Minimap2](https://github.com/lh3/minimap2) (pipelining, hash table usage, DP and RMQ chaining), and legacy R9.4 segmentation parameters from [Sigmap](https://github.com/haowenz/sigmap). DTW alignment follows RawAlign (see citation above).
