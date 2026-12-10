# Datasets for RawHash2 (R10.x, `d1`–`d10`)

We assume your current directory points to this directory ([`data`](./)).

Datasets are ordered by reference genome size from `29.9 kb` (`d1`) to `3.12 Gb` (`d10`).

| ID | Old ID | Directory | Organism | Genome Size | Chem / Rate | Dorado | Preset | Files | POD5 Size | Reads |
|---|---|---|---|---:|---|---|---|---:|---:|---:|
| `d1` | — | `d1_sarscov2_r1041` | SARS-CoV-2 | 29.9 kb | R10.4.1 / 5 kHz | `2.2.0` | `r10` | 10 | 1.14 GB | 208,408 |
| `d2` | `d7` | `d2_saureus_r104` | *S. aureus* (JKD6159) | 2.84 Mb | R10.4 / 4 kHz | `0.9.2` | `r10` | 100 | 20.62 GB | 400,000 |
| `d3` | `d6` | `d3_ecoli_r104` | *E. coli* (ERR9127552) | 5.23 Mb | R10.4 / 4 kHz | `0.9.2` | `r10` | 50 | 14.99 GB | 200,000 |
| `d4` | `d9` | `d4_ecoli_r1041` | *E. coli* (ATCC 25922) | 5.23 Mb | R10.4.1 / 5 kHz | `2.2.0` | `r10` | 50 | 2.73 GB | 200,000 |
| `d5` | — | `d5_scerevisiae_r1041` | *S. cerevisiae* (diploid NA) | 12.16 Mb | R10.4.1 / 5 kHz | `2.2.0` | `r10` | 10 | 26.24 GB | 240,000 |
| `d6` | — | `d6_arabidopsis_r1041` | *A. thaliana* (Col-0) | 119.67 Mb | R10.4.1 / 5 kHz | `2.2.0` | `r10` | 5 | 29.88 GB | 439,415 |
| `d7` | `d10` | `d7_dmelanogaster_r1041` | *D. melanogaster* (ISO1) | 143.73 Mb | R10.4.1 / 4 kHz | `0.9.2` | `r10` | 58 | 16.31 GB | 229,718 |
| `d8` | — | `d8_oryza_r1041` | *O. sativa* (Rice) | 386.34 Mb | R10.4.1 / 5 kHz | `2.2.0` | `r10` | 15 | 31.46 GB | 424,707 |
| `d9` | — | `d9_mouse_r1041` | *M. musculus* (Mouse brain) | 2.73 Gb | R10.4.1 / 5 kHz | `2.2.0` | `r10large` | 10 | 20.78 GB | 153,135 |
| `d10` | `d8` | `d10_human_hg002_r1041` | *H. sapiens* (HG002) | 3.12 Gb | R10.4.1 / 5 kHz | `2.2.0` | `r10large` | 16 | 11.07 GB | 64,000 |

## Download Scripts

```bash
bash download_d1_sarscov2_r1041.sh       # D1: SARS-CoV-2 (R10.4.1, 5 kHz)
bash download_d2_saureus_r104.sh         # D2: S. aureus (R10.4, 4 kHz)
bash download_d3_ecoli_r104.sh           # D3: E. coli (R10.4, 4 kHz)
bash download_d4_ecoli_r1041.sh          # D4: E. coli (R10.4.1, 5 kHz)
bash download_d5_scerevisiae_r1041.sh    # D5: S. cerevisiae (R10.4.1, 5 kHz)
bash download_d6_arabidopsis_r1041.sh    # D6: A. thaliana (R10.4.1, 5 kHz)
bash download_d7_dmelanogaster_r1041.sh  # D7: D. melanogaster (R10.4.1, 4 kHz)
bash download_d8_oryza_r1041.sh          # D8: O. sativa (R10.4.1, 5 kHz)
bash download_d9_mouse_r1041.sh          # D9: M. musculus (R10.4.1, 5 kHz)
bash download_d10_human_hg002_r1041.sh   # D10: H. sapiens HG002 (R10.4.1, 5 kHz)
```

## Directory Layout & Basecalling Notes

Each dataset directory (`d1_*`–`d10_*`) uses the following structure:
* `ref.fa`: Reference genome FASTA.
* `pod5_files/`: Full selected POD5 set; `small_pod5_files/small.pod5`: 10,000-read subset for fast prototyping/validation.
* `dorado-<ver>-{sup,hac}/` and `dorado-<ver>-small-{sup,hac}/`: Dorado basecalls (`reads_ref_aligned.bam`, `reads_{sup,hac}.fasta`), minimap2 ground-truth alignments (`minimap2/true_mappings.paf`), move tables (`moves.tsv`), and Remora reference-guided segment boundaries (`peaks_refined.tsv`).
* **Dorado split reads (`d2`, `d3`, `d7`):** Datasets basecalled with Dorado `2.2.0` (`d1, d4, d5, d6, d8, d9, d10`) use `--disable-read-splitting` (0% split reads). The 4 kHz datasets basecalled with Dorado `0.9.2` (`d2, d3, d7`) contain `0.6%–2.9%` split-read parents; `../scripts/eval_audit.py` automatically detects and excludes split parents via BAM `pi:Z:` tags by default (override with `--include-splits`).
