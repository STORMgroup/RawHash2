#!/bin/bash

uncalled pafstats -r ../true_mappings.paf --annotate ../rawhash2/d2_saureus_r104_rawhash2_r10.paf > d2_saureus_r104_rawhash2_r10_ann.paf 2> d2_saureus_r104_rawhash2_r10.throughput
uncalled pafstats -r ../true_mappings.paf --annotate ../rawhash2/d2_saureus_r104_w3_rawhash2_r10.paf > d2_saureus_r104_w3_rawhash2_r10_ann.paf 2> d2_saureus_r104_w3_rawhash2_r10.throughput

python ../../../../scripts/analyze_paf.py d2_saureus_r104_rawhash2_r10_ann.paf > d2_saureus_r104_rawhash2_r10.comparison
python ../../../../scripts/analyze_paf.py d2_saureus_r104_w3_rawhash2_r10_ann.paf > d2_saureus_r104_w3_rawhash2_r10.comparison
