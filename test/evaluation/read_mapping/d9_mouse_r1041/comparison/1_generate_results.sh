#!/bin/bash

uncalled pafstats -r ../true_mappings.paf --annotate ../rawhash2/d9_mouse_r1041_rawhash2_r10large.paf > d9_mouse_r1041_rawhash2_r10large_ann.paf 2> d9_mouse_r1041_rawhash2_r10large.throughput
uncalled pafstats -r ../true_mappings.paf --annotate ../rawhash2/d9_mouse_r1041_w3_rawhash2_r10large.paf > d9_mouse_r1041_w3_rawhash2_r10large_ann.paf 2> d9_mouse_r1041_w3_rawhash2_r10large.throughput

python ../../../../scripts/analyze_paf.py d9_mouse_r1041_rawhash2_r10large_ann.paf > d9_mouse_r1041_rawhash2_r10large.comparison
python ../../../../scripts/analyze_paf.py d9_mouse_r1041_w3_rawhash2_r10large_ann.paf > d9_mouse_r1041_w3_rawhash2_r10large.comparison
