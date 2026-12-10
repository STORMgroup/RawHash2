#!/bin/bash

#Runs the indexing and mapping step of rawhash2, generates the output file as well as the corresponding .time files

OUTDIR=$1 #Path to the output directory to store all the files to be generated
PREFIX=$2 #A string prefix that you want to attach to the file names to use as an identifier for your current run (e.g., mytestrun)
SIGNALS=$3 #Path to the directory that contains the fast5 files
REF=$4 #Path to the reference genome
PORE=$5 #Path to the k-mer model file
PRESETX=$6 #Default preset of rawhash2 for the run (e.g., viral)
THREAD=$7 #Number of threads to use
PARAMS=$8 #(optional -- you can keep it empty) custom parameters to set on top of the default parameters

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_BIN="$(cd "${SCRIPT_DIR}/../.." && pwd)/bin/rawhash2"
if [ -n "${RAWHASH2_BIN:-}" ]; then
    RH2="${RAWHASH2_BIN}"
elif [ -x "${REPO_BIN}" ]; then
    RH2="${REPO_BIN}"
else
    RH2="rawhash2"
fi

/usr/bin/time -vpo "${OUTDIR}/${PREFIX}_rawhash2_index_${PRESETX}.time" "${RH2}" -x ${PRESETX} -t ${THREAD} -p "${PORE}" -d "${OUTDIR}/${PREFIX}_rawhash2_${PRESETX}.ind" ${PARAMS} ${REF}
/usr/bin/time -vpo "${OUTDIR}/${PREFIX}_rawhash2_map_${PRESETX}.time" "${RH2}" -x ${PRESETX} -t ${THREAD} -o "${OUTDIR}/${PREFIX}_rawhash2_${PRESETX}.paf" ${PARAMS} "${OUTDIR}/${PREFIX}_rawhash2_${PRESETX}.ind" ${SIGNALS}
