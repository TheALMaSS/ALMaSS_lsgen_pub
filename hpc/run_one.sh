#!/bin/bash
# =============================================================================
# run_one.sh: one Slurm array task = one 10 x 10 km landscape, Stages 1-3
# =============================================================================
# Submitted by hpc/submit.sh, which sets LSGEN_REPO, LSGEN_DATA and RUNS_CSV
# (Slurm copies this script to a spool folder, so it cannot find the repository
# from its own location). Row i of RUNS_CSV is array task i.
#
#   LSGEN_REPO  this repository
#   LSGEN_DATA  data folder with inputs/ (see inputs/README.md); outputs go to
#               $LSGEN_DATA/outputs/{part1,part2,part3} unless OUT_BASE is set
#   RUNS_CSV    landscape list (default config/dk/runs.csv)
#
# Set the account and partition of your cluster with SBATCH_ACCOUNT and
# SBATCH_PARTITION (or add #SBATCH lines below).
# =============================================================================

#SBATCH --job-name=lsgen
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=logs/lsgen_%A_%a.out
#SBATCH --error=logs/lsgen_%A_%a.err

set -euo pipefail

REPO="${LSGEN_REPO:?LSGEN_REPO not set; submit with hpc/submit.sh}"
DATA="${LSGEN_DATA:?LSGEN_DATA not set; submit with hpc/submit.sh}"
CONFIG="${REPO}/config/dk"
INPUTS="${DATA}/inputs"

RUNS_CSV="${RUNS_CSV:-${CONFIG}/runs.csv}"
OUT_BASE="${OUT_BASE:-${DATA}/outputs}"

QUERIES="${CONFIG}/queries_geodanmark.csv"
RECLASS="${CONFIG}/reclass.csv"
PN_LOOKUP="${CONFIG}/pn_lookup.csv"
SOIL="${INPUTS}/USDAsoiltype.gdb"
HRL_DIR="${INPUTS}/HRL2018"
CITY_GDB="${INPUTS}/GeoDanmark.gdb"

PART1="${REPO}/lsgen/part1_rasterize.py"
PART2="${REPO}/lsgen/part2_postprocess.py"
PART3="${REPO}/lsgen/part3_reformat.py"

PT1_OUT="${OUT_BASE}/part1"
PT2_OUT="${OUT_BASE}/part2"
PT3_OUT="${OUT_BASE}/part3"

# City merge only pays off on urban landscapes; below this polygon count the
# map is left alone. Rural cells are typically 8k-45k, Copenhagen is 272k.
MERGE_CITY_THRESHOLD=50000

# Settlement layers defining the city zone. The residential pair alone
# (lavbebyggelse/hoejbebyggelse) catches only ~72% of built-up land in
# Copenhagen and leaves harbour and industrial districts fragmented; adding
# erhverv (commercial/industrial) and bykerne (city core) reaches ~91%.
MERGE_CITY_LAYERS="lavbebyggelse,hoejbebyggelse,erhverv,bykerne"

# numba (openness in Stage 3) would otherwise start one thread per core of the node
export NUMBA_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate almass_lsg

RUN_IDX="${SLURM_ARRAY_TASK_ID:?set SLURM_ARRAY_TASK_ID to the 0-based row of the runs csv}"

# runs.csv fields may be quoted, so pull columns with python rather than awk.
read LS_NAME XMN XMX YMN YMX < <(python - "$RUNS_CSV" "$RUN_IDX" <<'PY'
import csv, sys
with open(sys.argv[1], newline='', encoding='utf-8') as fh:
    rows = list(csv.DictReader(fh))
r = rows[int(sys.argv[2])]
print(r['ls_name'], r['xmn'], r['xmx'], r['ymn'], r['ymx'])
PY
)

if [[ -z "${LS_NAME}" ]]; then
    echo "ERROR: could not read row ${RUN_IDX} from ${RUNS_CSV}" >&2
    exit 1
fi

echo "======================================================"
echo "Job:        ${SLURM_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID}"
echo "Node:       $(hostname)"
echo "Code:       ${REPO} ($(git -C "${REPO}" rev-parse --short HEAD 2>/dev/null || echo 'not a git checkout'))"
echo "Landscape:  ${LS_NAME}  (row ${RUN_IDX})"
echo "Extent:     ${XMN} ${XMX} ${YMN} ${YMX}"
echo "Output:     ${OUT_BASE}"
echo "Start:      $(date)"
echo "======================================================"

# ---------------------------------------------------------------------------
# Stage 1: rasterize and stack
# ---------------------------------------------------------------------------
echo ""
echo "--- Stage 1: rasterize and stack ---"
python "${PART1}" \
    --drive   "${DATA}" \
    --queries "${QUERIES}" \
    --output  "${PT1_OUT}" \
    --runs    "${RUN_IDX}" \
    --runs-csv "${RUNS_CSV}"

PT1_DIR="${PT1_OUT}/${LS_NAME}"
if [[ ! -f "${PT1_DIR}/MapRaw.tif" ]]; then
    echo "ERROR: Stage 1 did not produce MapRaw.tif for ${LS_NAME}" >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Stage 2: post-process (with city merge)
# ---------------------------------------------------------------------------
echo ""
echo "--- Stage 2: post-process ---"

FIELDS_LOOKUP="${PT1_DIR}/fieldsLookup_${LS_NAME}.csv"
if [[ -f "${FIELDS_LOOKUP}" ]]; then
    FIELDS_ARG="--fields ${FIELDS_LOOKUP}"
    echo "Using fields lookup: ${FIELDS_LOOKUP}"
else
    echo "Warning: fields lookup not found, skipping fields"
    FIELDS_ARG=""
fi

python "${PART2}" \
    --landscape "${LS_NAME}" \
    --input     "${PT1_DIR}" \
    --output    "${PT2_OUT}" \
    --reclass   "${RECLASS}" \
    --soil      "${SOIL}" \
    --bbox      "${XMN}" "${XMX}" "${YMN}" "${YMX}" \
    --merge-city \
    --merge-city-threshold "${MERGE_CITY_THRESHOLD}" \
    --merge-city-gdb "${CITY_GDB}" \
    --merge-city-layers "${MERGE_CITY_LAYERS}" \
    ${FIELDS_ARG}

# ---------------------------------------------------------------------------
# Stage 3: ALMaSS files (compressed .lsb), soil, flower curves, openness, checks
# ---------------------------------------------------------------------------
echo ""
echo "--- Stage 3: reformat ---"
python "${PART3}" \
    --landscape         "${LS_NAME}" \
    --source            "${PT2_OUT}" \
    --output            "${PT3_OUT}" \
    --consolidate-polys \
    --remove-small-polys \
    --min-poly-area     5 \
    --compress-lsb \
    --pn-lookup         "${PN_LOOKUP}" \
    --soil              "${SOIL}" \
    --hrl-dir           "${HRL_DIR}"

if [[ ! -f "${PT3_OUT}/${LS_NAME}.lsb.gz" ]]; then
    echo "ERROR: Stage 3 did not produce ${LS_NAME}.lsb.gz" >&2
    exit 1
fi

echo ""
echo "======================================================"
echo "Landscape ${LS_NAME} complete."
echo "  $(ls -la "${PT3_OUT}/${LS_NAME}.lsb.gz" | awk '{print $5" bytes  "$9}')"
echo "End: $(date)"
echo "======================================================"
