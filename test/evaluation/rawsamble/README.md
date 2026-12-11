# Rawsamble Evaluation

Each dataset directory runs Rawsamble all-vs-all raw signal overlapping with RawHash2, constructs unitigs with `miniasm`, and compares against the controlled same-strand sequence-space baseline `minimap2 -x ava-ont --for-only` (matching the same-strand physical constraint of raw nanopore signals, where `+` and `-` strands are assembled separately for ~2x genome total unitig length).

* **`d5_scerevisiae_r1041/`**: Long-read *de novo* assembly evaluation (*S. cerevisiae*, R10.4.1 5 kHz, `-x r10ava` default) using Method 1 GFA read-layout scoring (`evaluate_gfa.py` against both-strand `minimap2 -x map-ont` ground truth).
* **`d4_ecoli_r1041/`**: Short-read overlap evaluation (*E. coli*, R10.4.1 5 kHz, 200k reads, N50 ~1.3 kb; `-x r10ava-sensitive` for recall or `-x r10ava` for precision).
