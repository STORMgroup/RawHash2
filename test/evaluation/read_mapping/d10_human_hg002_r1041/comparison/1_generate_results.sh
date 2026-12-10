#!/bin/bash

uncalled pafstats -r ../true_mappings.paf --annotate ../rawhash2/d10_human_hg002_r1041_rawhash2_r10large.paf > d10_human_hg002_r1041_rawhash2_r10large_ann.paf 2> d10_human_hg002_r1041_rawhash2_r10large.throughput
uncalled pafstats -r ../true_mappings.paf --annotate ../rawhash2/d10_human_hg002_r1041_w3_rawhash2_r10large.paf > d10_human_hg002_r1041_w3_rawhash2_r10large_ann.paf 2> d10_human_hg002_r1041_w3_rawhash2_r10large.throughput

python ../../../../scripts/analyze_paf.py d10_human_hg002_r1041_rawhash2_r10large_ann.paf > d10_human_hg002_r1041_rawhash2_r10large.comparison
python ../../../../scripts/analyze_paf.py d10_human_hg002_r1041_w3_rawhash2_r10large_ann.paf > d10_human_hg002_r1041_w3_rawhash2_r10large.comparison
