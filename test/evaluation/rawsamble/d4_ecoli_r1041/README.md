# Rawsamble Evaluation: `d4_ecoli_r1041`

Note: `d4_ecoli_r1041` is a short-read R10.4.1 dataset (read N50 ~1.3 kb; below `miniasm`'s default 2 kb minimum overlap length), so it is primarily used for short-read overlap evaluation (`-x r10ava-sensitive` default here for balanced recall/precision on a 200k-read bacterial pool; use `-x r10ava-short` only on ultra-short viral/small-pool datasets `< 1 kb`). For long-read *de novo* assembly evaluation, see `../d5_scerevisiae_r1041/`.

Runs 1) RawHash2 Rawsamble (`-x r10ava-sensitive` by default), 2) the controlled same-strand baseline `minimap2 -x ava-ont --for-only`, 3) `miniasm`, and 4) overlap + Method 1 GFA metrics against both-strand `minimap2 -x map-ont` ground truth.

```bash
bash run_rawhash2.sh 32
```
