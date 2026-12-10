# Read Mapping - d10_human_hg002_r1041 (H. sapiens HG002 (R10.4.1, 5 kHz))

We assume your current directory points to this directory ([`d10_human_hg002_r1041`](./)).

## RawHash2

Run RawHash2 (`-x r10large`) to map the raw nanopore signals to the corresponding reference genome. This creates the `rawhash2` directory including the `PAF` output.

```bash
bash run_rawhash2.sh 32
```

## Ground truth mapping (minimap2)

Run minimap2 (`-x lr:hq`) to map the basecalled sequences to the corresponding reference genome. This creates `true_mappings.paf`.

```bash
bash run_minimap2.sh 32
```

## Comparing RawHash2 to minimap2

```bash
cd comparison
bash 0_run.sh
# To re-print the summary without regenerating evaluation files:
# bash 2_output_results.sh
cd ..
```
