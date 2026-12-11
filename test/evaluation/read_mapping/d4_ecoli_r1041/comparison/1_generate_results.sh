#!/bin/bash
set -euo pipefail

python3 ../../../../scripts/eval_audit.py "../rawhash2/d4_ecoli_r1041_rawhash2_r10.paf" -r ../true_mappings.paf -e "../rawhash2/d4_ecoli_r1041_rawhash2_r10.err" --chunk-ms 800 > "d4_ecoli_r1041_rawhash2_r10.audit"
python3 ../../../../scripts/pafstats.py -r ../true_mappings.paf --annotate "../rawhash2/d4_ecoli_r1041_rawhash2_r10.paf" > "d4_ecoli_r1041_rawhash2_r10_ann.paf" 2> "d4_ecoli_r1041_rawhash2_r10.throughput"
python3 ../../../../scripts/analyze_paf.py "d4_ecoli_r1041_rawhash2_r10_ann.paf" > "d4_ecoli_r1041_rawhash2_r10.comparison"
