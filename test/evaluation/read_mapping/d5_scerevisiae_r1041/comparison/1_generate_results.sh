#!/bin/bash

uncalled pafstats -r ../true_mappings.paf --annotate ../rawhash2/d5_scerevisiae_r1041_rawhash2_r10.paf > d5_scerevisiae_r1041_rawhash2_r10_ann.paf 2> d5_scerevisiae_r1041_rawhash2_r10.throughput
uncalled pafstats -r ../true_mappings.paf --annotate ../rawhash2/d5_scerevisiae_r1041_w3_rawhash2_r10.paf > d5_scerevisiae_r1041_w3_rawhash2_r10_ann.paf 2> d5_scerevisiae_r1041_w3_rawhash2_r10.throughput

python ../../../../scripts/analyze_paf.py d5_scerevisiae_r1041_rawhash2_r10_ann.paf > d5_scerevisiae_r1041_rawhash2_r10.comparison
python ../../../../scripts/analyze_paf.py d5_scerevisiae_r1041_w3_rawhash2_r10_ann.paf > d5_scerevisiae_r1041_w3_rawhash2_r10.comparison
