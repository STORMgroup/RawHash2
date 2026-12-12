# RawHash2 Live Mode: MinKNOW Integration and Adaptive Sampling

## Overview

RawHash2 supports **real-time adaptive sampling** from Oxford Nanopore sequencers via the MinKNOW gRPC API (`--live`). Signal chunks stream in as reads are being sequenced, RawHash2 maps each chunk incrementally, and mapping decisions (keep or eject) are sent back to the sequencer — all within the time budget of active sequencing.

| Mode | Signal source | Use case |
|---|---|---|
| **Icarust simulation** | [Icarust](https://github.com/LooseLab/Icarust) synthesizes signal from a reference | End-to-end integration testing with simulated hardware |
| **Real MinKNOW** | Physical nanopore sequencer | Production adaptive sampling |

Any custom gRPC server implementing MinKNOW's `DataService.get_live_reads()` (and optionally `DeviceService.get_calibration()`) RPC is also compatible with `--live`.

---

## Table of Contents

- [Quick Reference: End-to-End Workflow](#quick-reference-end-to-end-workflow)
- [Step 1: Install Dependencies](#step-1-install-dependencies)
- [Step 2: Build RawHash2 with gRPC](#step-2-build-rawhash2-with-grpc)
- [Step 3: Build the Index (Offline)](#step-3-build-the-index-offline)
- [Step 4: Run Live Mapping (Online)](#step-4-run-live-mapping-online)
  - [Option A: Icarust Simulator](#option-a-icarust-simulator)
  - [Option B: Real MinKNOW Sequencer](#option-b-real-minknow-sequencer)
- [Automated Test Script](#automated-test-script)
- [CLI Reference](#cli-reference)
- [Architecture and Threading](#architecture-and-threading)
- [Signal Calibration](#signal-calibration)
- [Troubleshooting](#troubleshooting)
- [Icarust Configuration Reference](#icarust-configuration-reference)

---

## Quick Reference: End-to-End Workflow

```bash
# 1. Clone (with submodules)
git clone --recursive https://github.com/STORMgroup/RawHash2.git rawhash2
cd rawhash2

# 2. Set up conda environment with gRPC (macOS: brew install grpc cmake)
conda create -n rawhash2-live cmake make cxx-compiler libgrpc protobuf
conda activate rawhash2-live

# 3. Build with gRPC support
make cmake CMAKE_OPTS="-DENABLE_GRPC=ON"

# 4. Index a reference (offline, one-time; R10.x is default)
bin/rawhash2 -x r10 \
  -p extern/local_kmer_models/uncalled_r1041_model_only_means.txt \
  -d ref.idx ref.fa

# 5. Map live from MinKNOW (or run bash live/test_live.sh with Icarust)
bin/rawhash2 -x r10 --live \
  --live-host <sequencer-hostname> --live-port 8004 \
  --live-tls --live-tls-cert /path/to/ca.crt \
  -t 16 ref.idx > live.paf
```

---

## Step 1: Install Dependencies

### macOS (Homebrew)

```bash
brew install grpc cmake
```

This installs gRPC, protobuf, abseil, c-ares, and re2 — CMake detects them automatically.

### Linux (Conda — recommended)

```bash
conda create -n rawhash2-live \
  cmake make cxx-compiler \
  libgrpc protobuf
conda activate rawhash2-live
```

This provides:
- CMake 3.16+ and GCC 11+ (required for C++14 / gRPC)
- gRPC with all transitive dependencies
- `protoc` compiler and `grpc_cpp_plugin` for C++ proto code generation

> **Note:** gRPC requires C++14+. Ensure you use GCC 11+ (or Apple Clang).

---

## Step 2: Build RawHash2 with gRPC

From the RawHash2 repository root:

```bash
make cmake CMAKE_OPTS="-DENABLE_GRPC=ON"
```

With additional signal format support:

```bash
make cmake CMAKE_OPTS="-DENABLE_GRPC=ON -DENABLE_HDF5=ON -DENABLE_SLOW5=ON"
```

Or invoke CMake directly:

```bash
mkdir -p build && cd build
cmake -DENABLE_GRPC=ON ..
cmake --build . -j$(nproc)
cp src/rawhash2 ../bin/
```

**Verify the build:**

```bash
bin/rawhash2 --help-all 2>&1 | grep "live"
```

Should print the `--live` family of options.

### How gRPC compilation works

When `-DENABLE_GRPC=ON`:

1. CMake's `cmake/FetchGRPC.cmake` first tries `find_package(gRPC)` to locate a system/conda installation.
2. If not found, it falls back to `FetchContent` to build gRPC from source.
3. `generate_grpc_cpp()` in `src/CMakeLists.txt` runs `protoc` + `grpc_cpp_plugin` on the proto files under `proto/minknow_api/` to generate C++ service stubs.
4. The generated stubs are compiled into `rawhash2` alongside `src/rlive.cpp`.

If CMake cannot find gRPC, point it explicitly:

```bash
make cmake CMAKE_OPTS="-DENABLE_GRPC=ON -DCMAKE_PREFIX_PATH=$CONDA_PREFIX"
```

---

## Step 3: Build the Index (Offline)

The index is built once from a reference FASTA, identical to file-based mapping:

```bash
bin/rawhash2 -x r10 \
  -p extern/local_kmer_models/uncalled_r1041_model_only_means.txt \
  -d ref.idx -t 16 ref.fa
```

**Presets:**

| Preset | Genome size | Typical organisms |
|---|---|---|
| `r10` *(default)* | R10.x genomes `< 500 Mb` | Viral, bacterial, yeast, fly, plants |
| `r10large` | R10.x large genomes `>= 500 Mb` | Mouse, human |

> The preset family used for indexing **must match** the preset used during live mapping. (See `rawhash2 --help-legacy` for older chemistry presets.)

---

## Step 4: Run Live Mapping (Online)

### Option A: Icarust Simulator

[Icarust](https://github.com/LooseLab/Icarust) synthesizes nanopore signal from a reference genome and uses TLS by default.

**Build Icarust:**

```bash
# Install Rust (macOS: brew install rust; Linux: conda install rust)
git clone https://github.com/LooseLab/Icarust.git
cd Icarust
cargo build --release
# Binary: target/release/icarust
```

**Start Icarust** (using `live/example_config.toml` or a custom profile — see [Icarust Configuration Reference](#icarust-configuration-reference)):

```bash
cd /path/to/Icarust
./target/release/icarust \
  -s /path/to/rawhash2/live/example_config.toml \
  -c /path/to/config.ini
```

Wait ~15 seconds for Icarust to initialize, then run RawHash2:

```bash
bin/rawhash2 -x r10 --live --live-port 10001 \
  --live-tls --live-tls-cert /path/to/Icarust/static/tls_certs/ca.crt \
  --live-uncalibrated --live-no-sig-filter \
  --live-duration 60 \
  -t 16 ref.idx > live.paf
```

Key notes for Icarust:
- `--live-tls` and `--live-tls-cert` are required (Icarust uses self-signed TLS)
- `--live-duration 60` limits how long to stream
- Icarust sends UNCALIBRATED (int16 ADC) signal; when `DeviceService` calibration is unavailable, RawHash2 falls back to R10 defaults (`offset=-243.0`, `scale=0.14620706`)

### Option B: Real MinKNOW Sequencer

For production adaptive sampling on a physical nanopore sequencer:

```bash
bin/rawhash2 -x r10 --live \
  --live-host <sequencer-hostname> \
  --live-port 8004 \
  --live-tls --live-tls-cert /path/to/minknow/ca.crt \
  --live-first-channel 1 --live-last-channel 512 \
  -t 16 ref.idx > live.paf
```

Notes:
- MinKNOW's default gRPC position port is typically **8004**
- TLS certificates are typically in `/opt/ont/minknow/conf/rpc-certs/`
- Use `--live-first-channel` / `--live-last-channel` to control monitored channels
- Omit `--live-duration` to run for the full experiment
- Default CALIBRATED mode (omit `--live-uncalibrated`) is recommended for real MinKNOW
- RawHash2 sends `UnblockAction` decisions back through the bidirectional gRPC stream for mapped reads
- **PromethION (3,000+ channels):** set `--live-last-channel 3000` and increase `-t` (e.g., `-t 32`)

---

## Automated Test Script

The convenience script `live/test_live.sh` automates the full Icarust workflow:

```bash
bash live/test_live.sh
```

Customize via environment variables:

```bash
ICARUST_DIR=/path/to/Icarust LIVE_DURATION=60 CHANNELS=512 bash live/test_live.sh
```

The script builds RawHash2 with gRPC, creates an R10 index, starts Icarust, runs live mapping, and reports summary counts.

---

## CLI Reference

### Live Streaming Options

| Flag | Default | Description |
|---|---|---|
| `--live` | off | Enable real-time gRPC streaming mode |
| `--live-host STR` | `localhost` | gRPC server hostname |
| `--live-port INT` | `10001` | gRPC server port |
| `--live-first-channel INT` | `1` | First channel to monitor (1-indexed) |
| `--live-last-channel INT` | `512` | Last channel to monitor (1-indexed) |
| `--live-tls` | off | Use TLS encryption (required for Icarust and real MinKNOW) |
| `--live-tls-cert FILE` | none | Path to CA certificate for TLS verification |
| `--live-duration INT` | `0` | Run for N seconds; 0 = until experiment ends |
| `--live-debug` | off | Print chunk metadata to stderr (no mapping) |
| `--live-no-sig-filter` | off | Disable 30–200 pA signal range filter |
| `--live-uncalibrated` | off | Request UNCALIBRATED (int16 ADC) data with per-channel calibration |

### Standard Mapping Flags Used with `--live`

| Flag | Description |
|---|---|
| `-x <preset>` | Mapping preset (`r10` default `<500 Mb`, `r10large` `>=500 Mb`) |
| `-t INT` | Number of threads for parallel per-channel mapping |
| `-c INT` | Chunk size (samples per chunk; default 4000) |
| `--max-num-chunk INT` | Maximum chunks per read before declaring unmapped |

### Example Commands

```bash
# Debug mode — inspect gRPC signal without mapping
bin/rawhash2 --live --live-debug --live-port 10001 --live-tls \
  --live-tls-cert /path/to/ca.crt ref.idx 2>debug.log

# Icarust with TLS, 60-second run
bin/rawhash2 -x r10 --live --live-port 10001 --live-tls \
  --live-tls-cert /path/to/ca.crt --live-duration 60 \
  --live-uncalibrated -t 16 ref.idx > live.paf

# Real MinKNOW, PromethION full experiment
bin/rawhash2 -x r10large --live --live-host sequencer01 --live-port 8004 --live-tls \
  --live-tls-cert /opt/ont/minknow/conf/rpc-certs/ca.crt \
  --live-last-channel 3000 -t 32 ref.idx > live.paf
```

---

## Architecture and Threading

### Three-Phase Response Processing

Each gRPC response (containing up to one chunk per active channel) is processed in three phases:

```
Phase 1 (sequential):  Read boundary detection + signal extraction + calibration
Phase 2 (parallel):    kt_for() dispatches ri_map_one_chunk() across channels
Phase 3 (sequential):  Finalization + PAF output + gRPC decision feedback
```

- **Phase 1** handles protobuf deserialization, read boundary tracking, signal format conversion (int16 to float32 pA), and optional pA range filtering.
- **Phase 2** runs event detection, seeding, chaining, and optional DTW alignment across channels in parallel; each channel owns an independent `ri_reg1_t` and `ri_tbuf_t`, requiring no locks.
- **Phase 3** writes PAF output to stdout and sends `UnblockAction` decisions back over the gRPC stream.

### Thread Scaling

- `-t 1`: `kt_for()` executes sequentially.
- `-t N`: Up to `N` channels are mapped concurrently per response; effective parallelism is `min(N, active_channels_in_response)`.

---

## Signal Calibration

### Calibrated mode (default for real MinKNOW)

MinKNOW sends float32 pA values directly without conversion.

### Uncalibrated mode (`--live-uncalibrated`)

Raw int16 ADC values are converted via `pA = (ADC + offset) * scale`, obtaining calibration from:
1. `DeviceService.get_calibration()` per-channel offset and scale from the gRPC server, or
2. Icarust R10 fallback defaults (`offset=-243.0`, `scale=0.14620706`) when `DeviceService` is unavailable.

### pA range filter

By default, live mode filters samples to the 30–200 pA range (matching offline signal reading). Pass `--live-no-sig-filter` to disable it.

---

## Troubleshooting

### Build Issues

- **gRPC not found:** activate your conda environment or pass `CMAKE_OPTS="-DENABLE_GRPC=ON -DCMAKE_PREFIX_PATH=$CONDA_PREFIX"` (on macOS: `brew install grpc`).
- **C++14 errors:** ensure GCC 11+ or Apple Clang is used.

### Connection Issues

- **Connection refused / timeout:** verify the gRPC server is running and listening on the target port (`ss -tlnp` on Linux, `lsof -i :<port>` on macOS); Icarust takes ~15 seconds to initialize.
- **gRPC message too large:** RawHash2 configures a 256 MB client receive limit automatically (`SetMaxReceiveMessageSize`). Ensure your gRPC server also allows sufficiently large messages, or use `--live-uncalibrated` (half the payload size of float32).

### TLS Issues

- **Certificate verification failed:** verify `--live-tls-cert` points to the server's CA certificate and check expiration (`openssl x509 -in ca.crt -noout -dates`).
- **Expired Icarust certificates:** regenerate `ca.crt`/`server.crt` in `Icarust/static/tls_certs/`:
  ```bash
  cd /path/to/Icarust/static/tls_certs/
  openssl req -x509 -newkey rsa:4096 -keyout ca.key -out ca.crt -days 3650 -nodes -subj "/CN=IcarustCA"
  openssl req -newkey rsa:4096 -keyout server.key -out server.csr -nodes -subj "/CN=localhost"
  printf "[v3_req]\nsubjectAltName = DNS:localhost, IP:127.0.0.1\n" > ext.cnf
  openssl x509 -req -in server.csr -CA ca.crt -CAkey ca.key -CAcreateserial -out server.crt -days 3650 -extfile ext.cnf -extensions v3_req
  rm -f server.csr ext.cnf ca.srl
  ```

### Mapping Issues

- **0% mapping rate:** check that the `-x` preset matches the index, verify signal ranges with `--live-debug` (ADC values vs pA values), and confirm `--live-uncalibrated` matches the server's data type.
- **All reads unmapped after max chunks:** increase `--max-num-chunk` or chunk size (`-c`).

### Icarust Issues

- **`InvalidProbability` crash:** ensure `target_yield > global_mean_read_length * channels` in the simulation TOML.
- **Hanging on shutdown:** stop Icarust first (`pkill icarust`), then Ctrl+C RawHash2.

---

## Icarust Configuration Reference

Edit `live/example_config.toml` to customize simulation behavior:

```toml
output_path = "/tmp/icarust_test/"
target_yield = 100000000          # Must be > mean_read_length * channels
global_mean_read_length = 8000
pore_type = "R10"                 # Must match index chemistry
nucleotide_type = "DNA"
random_seed = 42

[parameters]
sample_rate = 4000                # Hz
sequencing_speed = 400            # bases/sec
experiment_duration_set = 60      # seconds

[[sample]]
name = "E_coli_CFT073"
input_genome = "/absolute/path/to/ref.fa"   # MUST be absolute
mean_read_length = 8000
weight = 1
```

Icarust also needs a `config.ini`:

```ini
[TLS]
cert-dir = /path/to/Icarust/static/tls_certs/

[PORTS]
manager = 10000
position = 10001

[SEQUENCER]
channels = 512
```

Key constraints:
- `input_genome` must be an **absolute path**
- `target_yield` must exceed `global_mean_read_length * channels`
- Icarust must be run from its own directory (to locate its `static/` k-mer models)

---

## Support

- GitHub Issues: https://github.com/STORMgroup/RawHash2/issues
- Include: OS, gRPC version (`protoc --version`), RawHash2 build log, and error output
