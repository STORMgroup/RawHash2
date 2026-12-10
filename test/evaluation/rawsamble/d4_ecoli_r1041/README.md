# Rawsamble - `d4_ecoli_r1041` (*E. coli* R10.4.1, 5 kHz)

We assume your current directory points to this directory ([`d4_ecoli_r1041`](./)). The script automatically uses the repository's `bin/rawhash2` binary (override with `RAWHASH2_BIN=/path/to/rawhash2`).

## Run All-vs-All Overlapping & Assembly Evaluation

The script below runs: 1) Rawsamble (`-x r10ava`) for all-vs-all raw nanopore signal overlapping, 2) `minimap2` (`-x ava-ont --for-only`) for basecalled read overlapping, 3) `miniasm` to generate assembly graphs from both outputs, and 4) GFA/overlap evaluation metrics.

Pass the desired thread count as the first argument (default: 32):

```bash
bash run_rawhash2.sh 32
```
