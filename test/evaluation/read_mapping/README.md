# Evaluation - Read Mapping (R10.x, `d1`–`d10`)

We assume your current directory points to this directory ([`read_mapping`](./)).

## Organization

Each dataset directory includes scripts to run RawHash2 (`run_rawhash2.sh`, `profile_rawhash2.sh`), minimap2 (`run_minimap2.sh`), and comparison (`comparison/0_run.sh`).

## Datasets

- [`d1_sarscov2_r1041`](./d1_sarscov2_r1041/) — SARS-CoV-2 (R10.4.1, 5 kHz) (`-x r10`, minimap2 `-x lr:hq`)
- [`d2_saureus_r104`](./d2_saureus_r104/) — S. aureus (R10.4, 4 kHz) (`-x r10`, minimap2 `-x map-ont`)
- [`d3_ecoli_r104`](./d3_ecoli_r104/) — E. coli (R10.4, 4 kHz) (`-x r10`, minimap2 `-x map-ont`)
- [`d4_ecoli_r1041`](./d4_ecoli_r1041/) — E. coli (R10.4.1, 5 kHz) (`-x r10`, minimap2 `-x lr:hq`)
- [`d5_scerevisiae_r1041`](./d5_scerevisiae_r1041/) — S. cerevisiae (R10.4.1, 5 kHz) (`-x r10`, minimap2 `-x lr:hq`)
- [`d6_arabidopsis_r1041`](./d6_arabidopsis_r1041/) — A. thaliana (R10.4.1, 5 kHz) (`-x r10`, minimap2 `-x lr:hq`)
- [`d7_dmelanogaster_r1041`](./d7_dmelanogaster_r1041/) — D. melanogaster (R10.4.1, 4 kHz) (`-x r10`, minimap2 `-x map-ont`)
- [`d8_oryza_r1041`](./d8_oryza_r1041/) — O. sativa Rice (R10.4.1, 5 kHz) (`-x r10`, minimap2 `-x lr:hq`)
- [`d9_mouse_r1041`](./d9_mouse_r1041/) — M. musculus Mouse (R10.4.1, 5 kHz) (`-x r10large`, minimap2 `-x lr:hq`)
- [`d10_human_hg002_r1041`](./d10_human_hg002_r1041/) — H. sapiens HG002 (R10.4.1, 5 kHz) (`-x r10large`, minimap2 `-x lr:hq`)
