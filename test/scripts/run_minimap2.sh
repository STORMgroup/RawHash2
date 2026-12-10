#!/bin/bash

OUTDIR=$1
READS=$2
REF=$3
THREAD=$4
PRESET=${5:-map-ont}

minimap2 -x ${PRESET} -t ${THREAD} -o "${OUTDIR}/true_mappings.paf" ${REF} ${READS}
