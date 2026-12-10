#!/bin/bash

THREAD=$1

bash ../../../scripts/run_minimap2.sh . ../../../data/d8_oryza_r1041/reads.fasta ../../../data/d8_oryza_r1041/ref.fa ${THREAD} lr:hq
