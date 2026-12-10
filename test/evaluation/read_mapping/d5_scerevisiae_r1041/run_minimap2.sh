#!/bin/bash

THREAD=$1

bash ../../../scripts/run_minimap2.sh . ../../../data/d5_scerevisiae_r1041/reads.fasta ../../../data/d5_scerevisiae_r1041/ref.fa ${THREAD} lr:hq
