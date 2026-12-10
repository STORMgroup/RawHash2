#!/bin/bash

THREAD=$1

bash ../../../scripts/run_minimap2.sh . ../../../data/d2_saureus_r104/reads.fasta ../../../data/d2_saureus_r104/ref.fa ${THREAD} map-ont
