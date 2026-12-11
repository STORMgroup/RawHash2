#!/bin/bash
set -euo pipefail

python3 ../../../../scripts/eval_audit.py "../rawhash2/d10_human_hg002_r1041_rawhash2_r10large.paf" -r ../true_mappings.paf -e "../rawhash2/d10_human_hg002_r1041_rawhash2_r10large.err" --chunk-ms 800 > "d10_human_hg002_r1041_rawhash2_r10large.audit"
python3 ../../../../scripts/pafstats.py -r ../true_mappings.paf --annotate "../rawhash2/d10_human_hg002_r1041_rawhash2_r10large.paf" > "d10_human_hg002_r1041_rawhash2_r10large_ann.paf" 2> "d10_human_hg002_r1041_rawhash2_r10large.throughput"
python3 ../../../../scripts/analyze_paf.py "d10_human_hg002_r1041_rawhash2_r10large_ann.paf" > "d10_human_hg002_r1041_rawhash2_r10large.comparison"
