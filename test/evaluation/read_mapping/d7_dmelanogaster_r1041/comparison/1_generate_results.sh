#!/bin/bash

uncalled pafstats -r ../true_mappings.paf --annotate ../rawhash2/d7_dmelanogaster_r1041_rawhash2_r10.paf > d7_dmelanogaster_r1041_rawhash2_r10_ann.paf 2> d7_dmelanogaster_r1041_rawhash2_r10.throughput
uncalled pafstats -r ../true_mappings.paf --annotate ../rawhash2/d7_dmelanogaster_r1041_w3_rawhash2_r10.paf > d7_dmelanogaster_r1041_w3_rawhash2_r10_ann.paf 2> d7_dmelanogaster_r1041_w3_rawhash2_r10.throughput

python ../../../../scripts/analyze_paf.py d7_dmelanogaster_r1041_rawhash2_r10_ann.paf > d7_dmelanogaster_r1041_rawhash2_r10.comparison
python ../../../../scripts/analyze_paf.py d7_dmelanogaster_r1041_w3_rawhash2_r10_ann.paf > d7_dmelanogaster_r1041_w3_rawhash2_r10.comparison
