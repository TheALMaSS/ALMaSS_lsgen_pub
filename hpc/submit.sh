#!/bin/bash
# =============================================================================
# submit.sh: build all Danish landscapes (653 cells of 10 x 10 km) on Slurm
# =============================================================================
# One array task per row of the runs csv (hpc/run_one.sh: Stages 1-3).
# Stage 0 (farm classification) must have been run first; see README.md.
#
# Usage:
#   hpc/submit.sh --data /path/to/data                 # all 653 landscapes
#   hpc/submit.sh --data /path/to/data --array 0-9     # a subset (0-based rows)
#   hpc/submit.sh --data /path/to/data --dry-run       # show what would be submitted
#
# Options:
#   --data DIR        data folder with inputs/ (see inputs/README.md); required
#   --runs CSV        landscape list (default config/dk/runs.csv)
#   --out DIR         output folder (default DIR/outputs)
#   --array RANGE     array range, 0-based rows of the runs csv (default all)
#   --concurrent N    tasks running at once (default 50)
#
# Account and partition: export SBATCH_ACCOUNT=... SBATCH_PARTITION=... first.
#
# Progress:  squeue -u $USER
# Failures:  sacct -j <jobid> --format=JobID,State,Elapsed | grep -v COMPLETED
# =============================================================================

set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA=""
RUNS_CSV="${REPO}/config/dk/runs.csv"
OUT_BASE=""
MAX_CONCURRENT=50
ARRAY_RANGE=""
DRY_RUN=0

while [[ $# -gt 0 ]]; do
    case "$1" in
        --data)        DATA="$(cd "$2" && pwd)"; shift 2 ;;
        --runs)        RUNS_CSV="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"; shift 2 ;;
        --out)         mkdir -p "$2"; OUT_BASE="$(cd "$2" && pwd)"; shift 2 ;;
        --array)       ARRAY_RANGE="$2"; shift 2 ;;
        --concurrent)  MAX_CONCURRENT="$2"; shift 2 ;;
        --dry-run)     DRY_RUN=1; shift ;;
        -h|--help)     sed -n '2,24p' "$0"; exit 0 ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

if [[ -z "${DATA}" ]]; then
    echo "ERROR: give the data folder with --data" >&2
    exit 1
fi
OUT_BASE="${OUT_BASE:-${DATA}/outputs}"

if [[ ! -f "${RUNS_CSV}" ]]; then
    echo "ERROR: ${RUNS_CSV} not found" >&2
    exit 1
fi
N_ROWS=$(( $(wc -l < "${RUNS_CSV}") - 1 ))
if [[ "${N_ROWS}" -lt 1 ]]; then
    echo "ERROR: ${RUNS_CSV} has no data rows" >&2
    exit 1
fi
if [[ -z "${ARRAY_RANGE}" ]]; then
    ARRAY_RANGE="0-$(( N_ROWS - 1 ))"
fi

echo "======================================================"
echo "Code                   : ${REPO}"
echo "Data                   : ${DATA}"
echo "Landscapes in runs csv : ${N_ROWS}  (${RUNS_CSV})"
echo "Array range            : ${ARRAY_RANGE}%${MAX_CONCURRENT}"
echo "Output                 : ${OUT_BASE}"
echo "City merge             : threshold $(grep -oP '^MERGE_CITY_THRESHOLD=\K.*' "${REPO}/hpc/run_one.sh") polygons, layers $(grep -oP '^MERGE_CITY_LAYERS="\K[^"]*' "${REPO}/hpc/run_one.sh")"
echo "======================================================"

if [[ "${DRY_RUN}" -eq 1 ]]; then
    echo "[dry run] would submit: sbatch --array=${ARRAY_RANGE}%${MAX_CONCURRENT} ${REPO}/hpc/run_one.sh"
    exit 0
fi

cd "${REPO}"
mkdir -p logs "${OUT_BASE}"
JOB_ID=$(sbatch --parsable \
    --array="${ARRAY_RANGE}%${MAX_CONCURRENT}" \
    --export=ALL,LSGEN_REPO="${REPO}",LSGEN_DATA="${DATA}",RUNS_CSV="${RUNS_CSV}",OUT_BASE="${OUT_BASE}" \
    "${REPO}/hpc/run_one.sh")

echo "Submitted array job ${JOB_ID}"
echo
echo "  watch:    squeue -j ${JOB_ID}"
echo "  failures: sacct -j ${JOB_ID} --format=JobID,State,Elapsed | grep -vE 'COMPLETED|batch|extern'"
echo "  logs:     ${REPO}/logs/lsgen_${JOB_ID}_<task>.out"
