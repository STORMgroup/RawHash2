# Rawsamble Assembly Evaluation: `d5_scerevisiae_r1041`

Runs 1) RawHash2 Rawsamble (`-x r10ava` by default; pass a second argument such as `r10ava-fast` to override), 2) the controlled same-strand sequence-space baseline `minimap2 -x ava-ont --for-only`, 3) `miniasm` unitig assembly for both outputs, and 4) Method 1 GFA read-layout evaluation (`evaluate_gfa.py --ref`) against both-strand `minimap2 -x map-ont` ground truth.

```bash
bash run_rawhash2.sh 32         # default preset: r10ava
bash run_rawhash2.sh 32 r10ava-fast
```
