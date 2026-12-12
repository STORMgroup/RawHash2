# RawHash2 Benchmark Test Bench

A self-contained set of scripts for quickly building and evaluating small R10.x
datasets with RawHash2. The goal is to let you iterate on parameters, pore
models, or code changes without waiting for full-scale runs.

---

## Contents

```
benchmark/
├── README.md          ← this file
└── scripts/
    ├── 1_fast5_to_pod5.sh              Convert fast5 → pod5
    ├── 2_create_small_pod5.sh          Subset pod5 to N reads
    ├── 3_run_dorado.sh                 Basecall with Dorado (GPU or CPU, ± reference)
    ├── 4_run_minimap2.sh               Generate minimap2 PAF from basecalled reads
    ├── 5_run_rawhash2_baseline.sh      Baseline run: index + map + evaluate vs minimap2
    ├── 6_run_rawhash2_eval.sh          Iterative run: index + map + compare vs any PAF
    ├── 6.1_run_rawhash2_eval_noindex.sh Same as 6, but skips indexing (reuses pre-built .ind)
    └── 7_refine_moves_remora.sh        Refine move tables using Remora signal mapping
```

Each script is self-contained and accepts all paths as arguments — no
hard-coded paths, no assumed working directory.

---

## Prerequisites

The following tools must be available on your PATH. The recommended way is a
conda environment with the required packages installed.

| Tool | Purpose | Min version |
|---|---|---|
| `pod5` | Scripts 1 and 2 (POD5 I/O) | 0.3 |
| `dorado` | Script 3 (basecalling) | 0.9.2 |
| `samtools` | Script 3 (BAM → FASTA) | 1.10 |
| `minimap2` | Script 4 (minimap2 PAF generation) | 2.24 |
| `rawhash2` | Scripts 5, 6, and 6.1 (signal mapping) | 2.5 |
| `python3` | Scripts 5, 6, 6.1, and 7 (evaluation + refinement) | 3.10 |
| `numpy` | Scripts 5, 6, and 6.1 (`pafstats.py`) | any |
| `ont-remora` | Script 7 (signal refinement) | 3.3.0 |

### Quick install (conda)

```bash
conda create -n rawhash2-env python=3.10
conda activate rawhash2-env
conda install -c bioconda -c conda-forge minimap2 samtools pod5 numpy
```

> **Note:** `dorado` and `rawhash2` must be installed separately. Make sure
> they are on your PATH before running these scripts, or pass their paths
> explicitly via the `-b` flag.

> **Script 7 (Remora refinement)** may require a separate conda environment if
> `ont-remora` has numpy version constraints:
> ```bash
> conda create -n remora-env python=3.10
> conda activate remora-env
> pip install "ont-remora>=3.3.0" pod5 pysam tqdm
> ```

---

## Typical Workflow

There are two pipelines:

**Pipeline A — Standard (steps 1–6):** Basecall reads, map with minimap2 as
reference, then evaluate RawHash2 signal mapping accuracy. Uses unaligned
basecalling (step 3 without `-r`).

**Pipeline B — Refinement (steps 1–4, 7, 6):** Basecall reads with reference
alignment (step 3 with `-r`), refine the signal-to-base mapping using Remora
(step 7), and evaluate with the refined peaks file.

Steps 1–2 are only needed if you do not already have a small POD5 dataset.

```
           ┌────────────────────────────────────────────────────────────┐
           │  One-time data preparation (steps 1–4)                     │
           │                                                            │
           │  fast5_files/  ──[step 1]──▶  pod5_files/                 │
           │  pod5_files/   ──[step 2]──▶  small_pod5_files/           │
           │                                                            │
           │  Pipeline A (standard):                                    │
           │  pod5_files/  ──[step 3]──▶  reads.bam + reads.fasta      │
           │  reads.fasta + ref.fa  ──[step 4]──▶  true_mappings.paf   │
           │                                                            │
           │  Pipeline B (refinement):                                  │
           │  pod5_files/  ──[step 3 -r ref.fa]──▶  reads.bam (aligned)│
           │  reads.bam + pod5  ──[step 7]──▶  peaks_refined.tsv       │
           │  reads.bam  ──(samtools fasta)──[step 4]──▶ true_mappings.paf
           └────────────────────────────────────────────────────────────┘

           ┌────────────────────────────────────────────────────────────┐
           │  RawHash2 evaluation loop (steps 5–6)                      │
           │                                                            │
           │  pod5_files/ + ref.fa + pore + true_mappings.paf           │
           │    ──[step 5]──▶  baseline/  (index + paf + .results)     │
           │                                                            │
           │  Change params, re-run:                                    │
           │    ──[step 6]──▶   eval_*/  (rebuild index + map + eval)  │
           │    ──[step 6.1]──▶ eval_*/  (reuse index + map + eval)    │
           │      (compare against minimap2 PAF or baseline PAF)       │
           │                                                            │
           │  With refinement peaks:                                    │
           │    ──[step 6]──▶  pass -e "--peaks-file peaks_refined.tsv"│
           └────────────────────────────────────────────────────────────┘
```

---

## Step-by-Step Examples

The examples below use *E. coli* R10.4.1 data as a template.

> **All paths below are placeholders.** Replace them with your actual paths.
> The scripts work from any directory when given absolute paths.

### Example variable setup

```bash
# Adjust these to match your installation
RH2=/path/to/rawhash2
DORADO=/path/to/dorado-2.2.0/bin/dorado
PORE_R10=/path/to/rawhash2/extern/local_kmer_models/uncalled_r1041_model_only_means.txt

DATA=/path/to/your/data
SCRIPTS=/path/to/rawhash2/test/benchmark/scripts

# For the refinement pipeline (step 7), PORE_R10 doubles as the level table
# since it is already in 2-column format (kmer, level_mean).
```

---

### Step 1 — Convert FAST5 to POD5 *(skip if you already have `.pod5` files)*

```bash
bash ${SCRIPTS}/1_fast5_to_pod5.sh \
  -i /path/to/fast5_files \
  -t 8
# Default output: /path/to/pod5_files/ (mirrored structure)
# Use -o /path/to/pod5_files to specify the output location explicitly.
```

**What it does:** Runs `pod5 convert fast5 -r --output-one-to-one` on all FAST5 files,
mirroring the input directory structure (one `.pod5` file per `.fast5` file).

---

### Step 2 — Create a small POD5 subset

Extract the first `N` reads from the full dataset for fast iteration.

```bash
bash ${SCRIPTS}/2_create_small_pod5.sh \
  -i ${DATA}/pod5_files \
  -n 10000 \
  -t 4
# Default output: ${DATA}/small_pod5_files/small.pod5
```

**What it does:** Lists all read IDs with `pod5 view --ids`, takes the first
`-n` IDs, and creates a single `small.pod5` file via `pod5 filter`.

---

### Step 3 — Basecall with Dorado

Run on a GPU for realistic speed. Use the **SUP** model for highest basecall accuracy.

**SUP reference-aligned basecalling (recommended for the refinement pipeline):**

```bash
# R10.4.1 5 kHz (Dorado 2.2.0):
bash ${SCRIPTS}/3_run_dorado.sh \
  -b ${DORADO} \
  -m dna_r10.4.1_e8.2_400bps_sup@v5.2.0 \
  -r ${DATA}/ref.fa \
  -i ${DATA}/small_pod5_files \
  -o ${DATA}/dorado-2.2.0-small-sup \
  -t 16

# R10.4 / R10.4.1 4 kHz (Dorado 0.9.2):
bash ${SCRIPTS}/3_run_dorado.sh \
  -b /path/to/dorado-0.9.2/bin/dorado \
  -m dna_r10.4.1_e8.2_400bps_sup@v4.1.0 \
  -r ${DATA}/ref.fa \
  -i ${DATA}/small_pod5_files \
  -o ${DATA}/dorado-0.9.2-small-sup \
  -t 16
```

**HAC basecalling without reference (standard pipeline):**
```bash
bash ${SCRIPTS}/3_run_dorado.sh \
  -b ${DORADO} \
  -m hac \
  -i ${DATA}/small_pod5_files \
  -o ${DATA}/dorado_small \
  -t 16
```

> **CPU mode:** Add `-x cpu` to force CPU basecalling.

**Output:** `reads.bam`, `reads.fasta`, `basecall.time` in the output directory.

---

### Step 4 — Generate minimap2 PAF

Map the basecalled reads to the reference with `minimap2`. This produces the
`true_mappings.paf` used to score RawHash2 mapping accuracy in steps 5 and 6.

If you used reference-aligned basecalling (step 3 with `-r`), extract FASTA
from the aligned BAM first:
```bash
samtools fasta ${DATA}/dorado-2.2.0-small-sup/reads.bam > ${DATA}/dorado-2.2.0-small-sup/reads.fasta
```

Then run `minimap2`:
```bash
bash ${SCRIPTS}/4_run_minimap2.sh \
  -i ${DATA}/dorado-2.2.0-small-sup/reads.fasta \
  -r ${DATA}/ref.fa \
  -o ${DATA}/minimap2_small \
  -t 8
```

**Output:** `true_mappings.paf` and `minimap2.time` in the output directory.

---

### Step 5 — Run RawHash2 baseline

Run RawHash2 with default R10 parameters (`-x r10` for genomes `< 500 Mb`, or `-x r10large` for `>= 500 Mb`) and evaluate against the minimap2 ground truth:

```bash
bash ${SCRIPTS}/5_run_rawhash2_baseline.sh \
  -b ${RH2} \
  -i ${DATA}/small_pod5_files \
  -r ${DATA}/ref.fa \
  -p ${PORE_R10} \
  -g ${DATA}/minimap2_small/true_mappings.paf \
  -o ${DATA}/baseline \
  -x r10 -t 8
```

**What it does (4 steps):**
1. Indexes the reference genome with `rawhash2`
2. Maps raw signals from the POD5 directory to the index
3. Annotates the PAF with TP/FP/FN/TN labels (via `pafstats.py`)
4. Computes accuracy and throughput metrics (via `analyze_paf.py`)

**Output:** see [Output Files Reference](#output-files-reference).

---

### Step 6 — Iterative evaluation

Test a parameter change and compare against the minimap2 ground truth or a previous RawHash2 PAF.

**Example A — test minimizer window `-w 3` vs minimap2 ground truth:**
```bash
bash ${SCRIPTS}/6_run_rawhash2_eval.sh \
  -b ${RH2} \
  -i ${DATA}/small_pod5_files \
  -r ${DATA}/ref.fa \
  -p ${PORE_R10} \
  -g ${DATA}/minimap2_small/true_mappings.paf \
  -o ${DATA}/eval_w3 \
  -x r10 -e "-w 3" -n rawhash2_w3 -t 8
```

> **Comparing against a baseline PAF:** Pass `-g ${DATA}/baseline/rawhash2_baseline.paf` instead of the minimap2 PAF to compare read classifications directly against your baseline run.

**Example B — test the `r10large` preset:**
```bash
bash ${SCRIPTS}/6_run_rawhash2_eval.sh \
  -b ${RH2} \
  -i ${DATA}/small_pod5_files \
  -r ${DATA}/ref.fa \
  -p ${PORE_R10} \
  -g ${DATA}/minimap2_small/true_mappings.paf \
  -o ${DATA}/eval_r10large \
  -x r10large -n rawhash2_r10large -t 8
```

---

### Step 6.1 — Iterative evaluation (reuse existing index)

Same as Step 6, but **skips the indexing step** and uses a pre-built `.ind` file
via the `-I` flag. Use this when your experiment only changes mapping, chaining,
or query-time parameters — not indexing parameters.

**When to use 6.1 vs 6:**

| Change type | Script | Why |
|---|---|---|
| Mapping & chaining params (`--min-anchors`, `--min-score`, `--bw`, `--max-chunks`, `--probe-budget`, ...) | **6.1** | Index unchanged |
| Query-side segmentation/norm params (`--tv-lambda`, `--seg-delta`, `--robust-norm`, ...) | **6.1** | Index unchanged |
| Device params (`--bp-per-sec`, `--sample-rate`, `--chunk-size`) | **6.1** | Index unchanged |
| External files (`--peaks-file`, `--events-file`, `--moves-file`) | **6.1** | Index unchanged |
| Indexing params (`-w`, `-k`, `-e`, `-q`, `-x <preset>`) | **6** | Must rebuild index |
| Different pore model (`-p`) | **6** | Must rebuild index |

**Example — test `--min-anchors 5`, reusing the baseline index:**
```bash
bash ${SCRIPTS}/6.1_run_rawhash2_eval_noindex.sh \
  -b ${RH2} \
  -i ${DATA}/small_pod5_files \
  -I ${DATA}/baseline/rawhash2_baseline.ind \
  -g ${DATA}/minimap2_small/true_mappings.paf \
  -o ${DATA}/eval_min_anchors_5 \
  -x r10 \
  -e "--min-anchors 5" -n rawhash2_min_anchors_5 -t 8
```

> **Note:** The `-x` preset passed to script 6.1 must match the preset used
> when building the index.

---

### Step 7 — Refine move tables with Remora

Refine the stride-quantized move tables from Dorado using Remora's signal
mapping refinement. This produces sample-level segmentation boundaries
(`peaks_refined.tsv`) that can be passed to RawHash2 via `--peaks-file`.

**Prerequisites:**
- A reference-aligned BAM with move tables (step 3 with `-r` and `--emit-moves`)
- An environment with `ont-remora >= 3.3.0`, `pod5`, `pysam`, and `tqdm`

**Reference-anchored refinement:**
```bash
bash ${SCRIPTS}/7_refine_moves_remora.sh \
  -r -q 20 \
  -b ${DATA}/dorado-2.2.0-small-sup/reads.bam \
  -p ${DATA}/small_pod5_files \
  -l ${PORE_R10} \
  -o ${DATA}/dorado-2.2.0-small-sup
```

The `-r` flag enables reference-anchored refinement (`ref_to_signal`), which
uses the reference sequence for k-mer level lookup instead of the basecalled
query. `-q 20` filters out low-quality alignments.

**Output files:**

| File | Description |
|---|---|
| `moves_refined.tsv` | Refined move table for rawhash2 `--moves-file` |
| `peaks_refined.tsv` | Sample-level peaks for rawhash2 `--peaks-file` (with `-r`) |
| `reads_refined.bam` | BAM with refined `mv`/`ts` tags |
| `refine.time` | `/usr/bin/time -v` timing file |

**Evaluating with refined peaks (pass to step 6.1 or 6):**
```bash
bash ${SCRIPTS}/6_run_rawhash2_eval.sh \
  -b ${RH2} \
  -i ${DATA}/small_pod5_files \
  -r ${DATA}/ref.fa \
  -p ${PORE_R10} \
  -g ${DATA}/minimap2_small/true_mappings.paf \
  -o ${DATA}/eval_peaks_refined \
  -x r10 -e "--disable-adaptive --peaks-file ${DATA}/dorado-2.2.0-small-sup/peaks_refined.tsv" \
  -n rawhash2_peaks_refined -t 8
```

**K-mer level table (`-l` flag):**
- R10.4 / R10.4.1: `extern/local_kmer_models/uncalled_r1041_model_only_means.txt` (2-column format: `kmer`, `level_mean`).

---

## Script Reference

| Script | Purpose | Key inputs | Key outputs |
|---|---|---|---|
| `1_fast5_to_pod5.sh` | Convert FAST5 to POD5 | `-i fast5_dir` | `pod5_files/` (mirrored structure) |
| `2_create_small_pod5.sh` | Subset `N` reads | `-i pod5_dir -n N` | `small_pod5_files/small.pod5` |
| `3_run_dorado.sh` | Basecall signals | `-b dorado -m model -i pod5 -o out [-r ref]` | `reads.bam reads.fasta basecall.time` |
| `4_run_minimap2.sh` | minimap2 PAF generation | `-i reads.fasta -r ref.fa -o out` | `true_mappings.paf minimap2.time` |
| `5_run_rawhash2_baseline.sh` | Baseline run | `-b rh2 -i pod5 -r ref -p pore -g paf -o out` | `*.paf *_ann.paf *.results` |
| `6_run_rawhash2_eval.sh` | Iterative evaluation (rebuild index) | `-b rh2 -i pod5 -r ref -p pore -g paf -o out` | `*.ind *.paf *_ann.paf *.results` |
| `6.1_run_rawhash2_eval_noindex.sh` | Iterative evaluation (reuse index) | `-b rh2 -i pod5 -I index.ind -g paf -o out` | `*.paf *_ann.paf *.results` |
| `7_refine_moves_remora.sh` | Remora signal refinement | `-b bam -p pod5 -l level_table -o out [-r]` | `moves_refined.tsv peaks_refined.tsv reads_refined.bam` |

Run any script with `-h` for full usage information:
```bash
bash scripts/5_run_rawhash2_baseline.sh -h
```

---

## Chemistry Guide

| Chemistry | Dorado version | Dorado SUP model | Dorado HAC model | RawHash2 pore model | RawHash2 preset |
|---|---|---|---|---|---|
| R10.4.1 (5 kHz) | 2.2.0 | `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` | `dna_r10.4.1_e8.2_400bps_hac@v5.2.0` | `extern/local_kmer_models/uncalled_r1041_model_only_means.txt` | `-x r10` / `-x r10large` |
| R10.4 / R10.4.1 (4 kHz) | 0.9.2 | `dna_r10.4.1_e8.2_400bps_sup@v4.1.0` | `dna_r10.4.1_e8.2_400bps_hac@v4.1.0` | same as above | `-x r10` / `-x r10large` |

> **Note:** Use the **SUP** model for Remora refinement pipelines (higher-accuracy basecalls yield better signal-to-base alignment).

---

## Output Files Reference

Scripts 5, 6, and 6.1 produce these output files (`PREFIX` defaults to `rawhash2_baseline` or `rawhash2_eval`):

| File | Description |
|---|---|
| `PREFIX.ind` | RawHash2 binary index — scripts 5 and 6 only (not produced by 6.1) |
| `PREFIX.paf` | Raw mapping output in PAF format |
| `PREFIX_ann.paf` | PAF annotated with `rf:Z:tp/fp/fn/tn/na` accuracy labels |
| `PREFIX.throughput` | Confusion matrix rows + BP/sec speed summary |
| `PREFIX.comparison` | Detailed per-class stats: precision, recall, F1, timing |
| `PREFIX_index.time` | Full `/usr/bin/time -v` output for the indexing step (scripts 5 and 6 only) |
| `PREFIX_map.time` | Full `/usr/bin/time -v` output for the mapping step |
| `PREFIX_index.out/err` | stdout/stderr from rawhash2 indexing (scripts 5 and 6 only) |
| `PREFIX_map.out/err` | stdout/stderr from rawhash2 mapping |
| `PREFIX.results` | Combined summary file |

### Annotation labels in `_ann.paf`

Each mapped/unmapped line gets a `rf:Z:LABEL` tag appended:

| Label | Meaning |
|---|---|
| `tp` | True Positive — mapped correctly (overlaps reference position) |
| `fp` | False Positive — mapped to wrong location |
| `fn` | False Negative — unmapped in RawHash2 but mapped in reference PAF |
| `tn` | True Negative — unmapped in both RawHash2 and reference PAF |
| `na` | Mapped by RawHash2 but unmapped in reference PAF |

### `.time` file format

Generated by `/usr/bin/time -v`, reporting wall clock time (`Elapsed (wall clock) time`), peak memory (`Maximum resident set size (kbytes)`), and CPU time (`User time` / `System time`).

---

## Notes

- All scripts are designed to run from any working directory (use absolute paths).
- `-x r10` is the default preset (use `-x r10large` for genomes `>= 500 Mb`).
- Scripts 1 and 2 require `pod5` on your PATH.
- Script 3 requires `samtools` on your PATH.
- Scripts 5, 6, and 6.1 locate `pafstats.py` and `analyze_paf.py` at `../../scripts/` relative to `test/benchmark/scripts/` (i.e., `test/scripts/`).
- Script 7 uses `test/scripts/refine_moves_remora.py`.
- The `-e` flag in scripts 5/6/6.1 accepts any extra `rawhash2` parameters as a quoted string, e.g., `-e "--probe-budget 3"` or `-e "--disable-adaptive --peaks-file /path/to/peaks.tsv"`.
- Script 6.1 avoids redundant re-indexing when testing query-time options; use script 6 when changing indexing parameters (`-w`, `-k`, `-e`, `-q`, `-x <preset>`, or pore model `-p`).
