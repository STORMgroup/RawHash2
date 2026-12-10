#!/usr/bin/env bash
# 3_run_dorado.sh — Run Dorado basecaller on a POD5 directory with full CPU+GPU
# timing and memory profiling.
#
# Fixes over earlier versions:
#   - Continuously polls nvidia-smi (1 s) for device & Dorado-process GPU VRAM,
#     GPU utilization, and power draw (written to gpu_usage.csv, gpu_proc.csv,
#     and resource_summary.json) in addition to host Max RSS (/usr/bin/time -v).
#   - Uses clean `/usr/bin/time -v -o` (fixes `-vpo` flag conflict).
#   - Auto-detects `--disable-read-splitting` support (enabled on Dorado 1.x/2.x,
#     cleanly omitted on Dorado 0.9.2).
#   - Always passes `--min-qscore 0` so no reads are silently dropped.
#   - Extracts FASTA with `samtools fasta -F 0x900` (prevents duplicate records
#     from supplementary/secondary alignments in reference-aligned BAMs).
#   - Atomic BAM write (`.part` + `samtools quickcheck` + rename).

set -euo pipefail

DORADO_BIN=""
MODEL=""
INPUT_DIR=""
OUTPUT_DIR=""
REFERENCE=""
DEVICE="auto"
THREADS=16
EMIT_MOVES=true
DISABLE_SPLITTING=true
SAMTOOLS_BIN=""
BAM_NAME=""
FASTA_NAME="reads.fasta"
SKIP_FASTA=false

usage() {
    cat <<USAGE
Usage: $(basename "$0") -b DORADO_BIN -m MODEL -i POD5_DIR -o OUTPUT_DIR [options]

Required:
  -b PATH   Path to dorado binary
  -m STR    Model path or preset
  -i PATH   Input pod5 file or directory
  -o PATH   Output directory

Optional:
  -r PATH   Reference FASTA for aligned basecalling (--reference).
            Default BAM name becomes reads_ref_aligned.bam (otherwise reads.bam).
  -x STR    Device: auto | cpu | cuda:0 | cuda:all (default: ${DEVICE})
  -t INT    CPU threads for samtools post-processing (default: ${THREADS})
  -f STR    Output FASTA filename inside OUTPUT_DIR (default: ${FASTA_NAME})
  -B STR    Override output BAM filename inside OUTPUT_DIR
  -s PATH   Path to samtools binary (default: searches PATH)
  --no-moves               Omit --emit-moves
  --enable-read-splitting  Allow read splitting (default: disabled when supported)
  --skip-fasta             Skip BAM -> FASTA extraction
  -h                       Show this help
USAGE
}

ARGS=()
while [ $# -gt 0 ]; do
    case "$1" in
        --no-moves) EMIT_MOVES=false; shift ;;
        --enable-read-splitting) DISABLE_SPLITTING=false; shift ;;
        --skip-fasta) SKIP_FASTA=true; shift ;;
        *) ARGS+=("$1"); shift ;;
    esac
done
set -- "${ARGS[@]+"${ARGS[@]}"}"

while getopts ":b:m:i:o:r:x:t:f:B:s:h" opt "$@"; do
    case "${opt}" in
        b) DORADO_BIN="${OPTARG}" ;;
        m) MODEL="${OPTARG}" ;;
        i) INPUT_DIR="${OPTARG}" ;;
        o) OUTPUT_DIR="${OPTARG}" ;;
        r) REFERENCE="${OPTARG}" ;;
        x) DEVICE="${OPTARG}" ;;
        t) THREADS="${OPTARG}" ;;
        f) FASTA_NAME="${OPTARG}" ;;
        B) BAM_NAME="${OPTARG}" ;;
        s) SAMTOOLS_BIN="${OPTARG}" ;;
        h) usage; exit 0 ;;
        :) echo "Error: Option -${OPTARG} requires an argument." >&2; usage; exit 1 ;;
        \?) echo "Error: Unknown option -${OPTARG}." >&2; usage; exit 1 ;;
    esac
done

errors=0
[ -z "${DORADO_BIN}" ]  && echo "Error: -b DORADO_BIN is required." >&2 && errors=$((errors+1))
[ -z "${MODEL}" ]       && echo "Error: -m MODEL is required." >&2 && errors=$((errors+1))
[ -z "${INPUT_DIR}" ]   && echo "Error: -i POD5_DIR is required." >&2 && errors=$((errors+1))
[ -z "${OUTPUT_DIR}" ]  && echo "Error: -o OUTPUT_DIR is required." >&2 && errors=$((errors+1))
[ "${errors}" -gt 0 ] && usage && exit 1

[ ! -f "${DORADO_BIN}" ] && echo "Error: dorado binary not found: ${DORADO_BIN}" >&2 && exit 1
[ ! -e "${INPUT_DIR}" ]  && echo "Error: Input path not found: ${INPUT_DIR}" >&2 && exit 1
[ -n "${REFERENCE}" ] && [ ! -f "${REFERENCE}" ] && echo "Error: Reference FASTA not found: ${REFERENCE}" >&2 && exit 1

INPUT_DIR="$(realpath "${INPUT_DIR}")"
OUTPUT_DIR="$(realpath -m "${OUTPUT_DIR}")"
[ -n "${REFERENCE}" ] && REFERENCE="$(realpath "${REFERENCE}")"

if [ -z "${SAMTOOLS_BIN}" ] && command -v samtools &>/dev/null; then
    SAMTOOLS_BIN="$(command -v samtools)"
fi
if [ -z "${SAMTOOLS_BIN}" ]; then
    echo "Error: 'samtools' not found." >&2
    exit 1
fi

if [ -z "${BAM_NAME}" ]; then
    if [ -n "${REFERENCE}" ]; then
        BAM_NAME="reads_ref_aligned.bam"
    else
        BAM_NAME="reads.bam"
    fi
fi

mkdir -p "${OUTPUT_DIR}"

BAM="${OUTPUT_DIR}/${BAM_NAME}"
BAM_PART="${BAM}.part"
FASTA="${OUTPUT_DIR}/${FASTA_NAME}"
TIME_FILE="${OUTPUT_DIR}/basecall.time"
ERR_FILE="${OUTPUT_DIR}/basecall.err"
GPU_CSV="${OUTPUT_DIR}/gpu_usage.csv"
GPU_PROC_CSV="${OUTPUT_DIR}/gpu_proc.csv"
SUMMARY_JSON="${OUTPUT_DIR}/resource_summary.json"

# Auto-detect whether this dorado version supports --disable-read-splitting
SPLITTING_APPLIED=false
DORADO_CMD=("${DORADO_BIN}" basecaller)
if [ "${DEVICE}" != "auto" ]; then
    DORADO_CMD+=(-x "${DEVICE}")
fi
if [ "${EMIT_MOVES}" = "true" ]; then
    DORADO_CMD+=(--emit-moves)
fi
if [ "${DISABLE_SPLITTING}" = "true" ]; then
    HELP_TXT="$("${DORADO_BIN}" basecaller --help 2>&1 || true)"
    if grep -q -- '--disable-read-splitting' <<< "${HELP_TXT}"; then
        DORADO_CMD+=(--disable-read-splitting)
        SPLITTING_APPLIED=true
    else
        echo "Note: --disable-read-splitting is not supported by this Dorado version; omitting."
    fi
fi
DORADO_CMD+=(--min-qscore 0)
if [ -n "${REFERENCE}" ]; then
    DORADO_CMD+=(--reference "${REFERENCE}")
fi
DORADO_CMD+=("${MODEL}" "${INPUT_DIR}")

DORADO_VERSION="$("${DORADO_BIN}" --version 2>&1 | tail -n 1 || true)"

echo "=== Dorado basecalling ==="
echo "  dorado binary : ${DORADO_BIN} (${DORADO_VERSION})"
echo "  model         : ${MODEL}"
echo "  input pod5    : ${INPUT_DIR}"
echo "  output dir    : ${OUTPUT_DIR}"
echo "  bam           : ${BAM}"
echo "  reference     : ${REFERENCE:-none (unaligned)}"
echo "  device        : ${DEVICE}"
echo "  emit-moves    : ${EMIT_MOVES}"
echo "  split-disabled: ${SPLITTING_APPLIED}"
echo "  samtools      : ${SAMTOOLS_BIN}"
echo "  command       : ${DORADO_CMD[*]}"
echo ""

###############################################################################
# Background GPU VRAM / Utilization Poller (1 s interval)
###############################################################################
GPU_MON_PID=""
cleanup_gpu_mon() {
    if [ -n "${GPU_MON_PID}" ] && kill -0 "${GPU_MON_PID}" 2>/dev/null; then
        kill "${GPU_MON_PID}" 2>/dev/null || true
        wait "${GPU_MON_PID}" 2>/dev/null || true
    fi
}
trap cleanup_gpu_mon EXIT

if [ "${DEVICE}" != "cpu" ] && command -v nvidia-smi &>/dev/null; then
    echo "timestamp,index,uuid,name,memory_used_mib,memory_total_mib,util_gpu_pct,util_mem_pct,power_draw_w" > "${GPU_CSV}"
    echo "timestamp,gpu_uuid,pid,process_name,used_gpu_memory_mib" > "${GPU_PROC_CSV}"
    (
        while true; do
            nvidia-smi --query-gpu=timestamp,index,uuid,name,memory.used,memory.total,utilization.gpu,utilization.memory,power.draw \
                --format=csv,noheader,nounits >> "${GPU_CSV}" 2>/dev/null || true
            nvidia-smi --query-compute-apps=timestamp,gpu_uuid,pid,process_name,used_gpu_memory \
                --format=csv,noheader,nounits >> "${GPU_PROC_CSV}" 2>/dev/null || true
            sleep 1
        done
    ) &
    GPU_MON_PID=$!
fi

###############################################################################
# Timed Dorado Execution
###############################################################################
rm -f "${BAM_PART}" "${ERR_FILE}" "${TIME_FILE}"
echo "Running dorado basecaller..."
/usr/bin/time -v -o "${TIME_FILE}" \
    "${DORADO_CMD[@]}" \
    > "${BAM_PART}" \
    2> "${ERR_FILE}"

# Stop GPU monitor immediately after Dorado finishes
cleanup_gpu_mon
GPU_MON_PID=""

"${SAMTOOLS_BIN}" quickcheck "${BAM_PART}"
mv -f "${BAM_PART}" "${BAM}"
echo "Basecalling complete: $(ls -lh "${BAM}")"

###############################################################################
# Generate resource_summary.json (Host RAM + GPU VRAM + Timing)
###############################################################################
python3 - "${TIME_FILE}" "${ERR_FILE}" "${GPU_CSV}" "${GPU_PROC_CSV}" "${SUMMARY_JSON}" \
    "${DORADO_VERSION}" "${MODEL}" "${DEVICE}" "${REFERENCE}" "${EMIT_MOVES}" "${SPLITTING_APPLIED}" << 'PY'
import csv, json, os, re, sys

time_file, err_file, gpu_csv, gpu_proc_csv, out_json, ver, model, device, ref, moves, nosplit = sys.argv[1:]

summary = {
    "dorado_version": ver,
    "model": os.path.basename(model.rstrip("/")),
    "model_path": model,
    "device": device,
    "reference": ref or None,
    "emit_moves": moves == "true",
    "disable_read_splitting": nosplit == "true",
}

def parse_hms(s):
    parts = s.strip().split(":")
    if len(parts) == 3:
        return int(parts[0])*3600 + int(parts[1])*60 + float(parts[2])
    if len(parts) == 2:
        return int(parts[0])*60 + float(parts[1])
    return float(s)

if os.path.exists(time_file):
    txt = open(time_file).read()
    m = re.search(r"Elapsed \(wall clock\) time.*?:\s*([0-9:.]+)", txt)
    if m:
        summary["wall_time_hms"] = m.group(1)
        summary["wall_time_sec"] = round(parse_hms(m.group(1)), 2)
    m = re.search(r"User time \(seconds\):\s*([0-9.]+)", txt)
    if m: summary["cpu_user_sec"] = float(m.group(1))
    m = re.search(r"System time \(seconds\):\s*([0-9.]+)", txt)
    if m: summary["cpu_sys_sec"] = float(m.group(1))
    m = re.search(r"Percent of CPU this job got:\s*([0-9]+)%", txt)
    if m: summary["cpu_percent"] = int(m.group(1))
    m = re.search(r"Maximum resident set size \(kbytes\):\s*([0-9]+)", txt)
    if m:
        kb = int(m.group(1))
        summary["peak_host_rss_kb"] = kb
        summary["peak_host_rss_gb"] = round(kb / (1024 * 1024), 3)

if os.path.exists(err_file):
    etxt = open(err_file).read()
    m = re.search(r"Finished in \(ms\):\s*([0-9.]+)", etxt)
    if m: summary["dorado_finished_ms"] = float(m.group(1))
    m = re.search(r"Simplex reads basecalled:\s*([0-9]+)", etxt)
    if m: summary["simplex_reads_basecalled"] = int(m.group(1))
    m = re.search(r"Simplex reads filtered:\s*([0-9]+)", etxt)
    if m: summary["simplex_reads_filtered"] = int(m.group(1))
    m = re.search(r"Basecalled @ Samples/s:\s*([0-9.eE+-]+)", etxt)
    if m: summary["dorado_samples_per_sec"] = float(m.group(1))

def ffloat(v):
    try:
        return float(v.strip())
    except Exception:
        return None

if os.path.exists(gpu_csv):
    used, total, ugpu, umem, pwr = [], [], [], [], []
    gpu_names, gpu_uuids = set(), set()
    with open(gpu_csv) as f:
        for row in csv.DictReader(f):
            if row.get("name"): gpu_names.add(row["name"].strip())
            if row.get("uuid"): gpu_uuids.add(row["uuid"].strip())
            v = ffloat(row.get("memory_used_mib", ""))
            if v is not None: used.append(v)
            v = ffloat(row.get("memory_total_mib", ""))
            if v is not None: total.append(v)
            v = ffloat(row.get("util_gpu_pct", ""))
            if v is not None: ugpu.append(v)
            v = ffloat(row.get("util_mem_pct", ""))
            if v is not None: umem.append(v)
            v = ffloat(row.get("power_draw_w", ""))
            if v is not None: pwr.append(v)
    summary["gpu_names"] = sorted(gpu_names)
    summary["n_gpu_samples"] = len(used)
    if total:
        summary["gpu_total_vram_mib"] = max(total)
        summary["gpu_total_vram_gb"] = round(max(total) / 1024.0, 3)
    if used:
        summary["peak_device_vram_mib"] = max(used)
        summary["peak_device_vram_gb"] = round(max(used) / 1024.0, 3)
        summary["mean_device_vram_mib"] = round(sum(used)/len(used), 1)
    if ugpu:
        summary["mean_gpu_util_pct"] = round(sum(ugpu)/len(ugpu), 1)
        summary["peak_gpu_util_pct"] = max(ugpu)
    if pwr:
        summary["mean_power_w"] = round(sum(pwr)/len(pwr), 1)
        summary["peak_power_w"] = round(max(pwr), 1)

if os.path.exists(gpu_proc_csv):
    dorado_mem = []
    with open(gpu_proc_csv) as f:
        for row in csv.DictReader(f):
            pname = (row.get("process_name") or "").lower()
            if "dorado" in pname:
                v = ffloat(row.get("used_gpu_memory_mib", ""))
                if v is not None:
                    dorado_mem.append(v)
    if dorado_mem:
        summary["peak_dorado_vram_mib"] = max(dorado_mem)
        summary["peak_dorado_vram_gb"] = round(max(dorado_mem) / 1024.0, 3)
        summary["mean_dorado_vram_mib"] = round(sum(dorado_mem)/len(dorado_mem), 1)

with open(out_json, "w") as fh:
    json.dump(summary, fh, indent=2)
print(json.dumps(summary, indent=2))
PY

###############################################################################
# Untimed Post-Processing: BAM -> FASTA (-F 0x900 prevents supp/sec duplicates)
###############################################################################
if [ "${SKIP_FASTA}" != "true" ]; then
    echo ""
    echo "Extracting primary/unmapped FASTA via samtools fasta -F 0x900 ..."
    "${SAMTOOLS_BIN}" fasta -F 0x900 -@ "${THREADS}" "${BAM}" > "${FASTA}.part" 2> "${OUTPUT_DIR}/fasta.err"
    mv -f "${FASTA}.part" "${FASTA}"
    echo "FASTA reads: $(grep -c '^>' "${FASTA}") ($(ls -lh "${FASTA}"))"
fi

echo ""
echo "=== Done ==="
