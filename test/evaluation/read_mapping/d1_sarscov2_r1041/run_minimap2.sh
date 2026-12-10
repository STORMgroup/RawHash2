#!/bin/bash

THREAD=$1

bash ../../../scripts/run_minimap2.sh . ../../../data/d1_sarscov2_r1041/reads.fasta ../../../data/d1_sarscov2_r1041/ref.fa ${THREAD} lr:hq
