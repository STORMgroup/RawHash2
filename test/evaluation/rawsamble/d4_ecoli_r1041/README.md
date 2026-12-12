# Rawsamble Evaluation: `d4_ecoli_r1041`

Runs 1) RawHash2 Rawsamble (`-x r10ava-sensitive` by default; pass a second argument such as `r10ava` to override), 2) the controlled same-strand baseline `minimap2 -x ava-ont --for-only`, 3) `miniasm`, and 4) GFA read-layout evaluation (`evaluate_gfa.py`) against both-strand `minimap2 -x map-ont` ground truth.

```bash
bash run_rawhash2.sh 32
bash run_rawhash2.sh 32 r10ava
```

For long-read *de novo* assembly evaluation, see [`../d5_scerevisiae_r1041/`](../d5_scerevisiae_r1041/).
