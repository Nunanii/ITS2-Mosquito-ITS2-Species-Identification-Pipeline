#!/bin/bash
# ============================================================
# run_pipeline.sh  —  ITS2 Launcher
#
# HOW TO USE:
#   1. Drop your sequencing run folder(s) into the input_folder/
#      directory that sits next to this script.
#
#   2. Edit the RUNS variable below — list the folder name(s)
#      you placed in input_folder/, comma-separated.
#
#   3. Run:
#        chmod +x run_pipeline.sh    # first time only
#        ./run_pipeline.sh
#
#   The script auto-detects previous runs and adds -resume
#   automatically — completed steps are never repeated.
#
#   To force a clean restart (discard all cached results):
#        ./run_pipeline.sh --fresh
#
# Example input_folder layout:
#   input_folder/
#   └── LUC_MOSITSRUN1_20260424/
#       └── 20260424_1058_X3_FBA62124_ab12/
#           └── fastq_pass/
#               ├── barcode01/
#               └── barcode02/
# ============================================================

# ── EDIT THIS ────────────────────────────────────────────────────────────────
# Names of the run folders you placed inside input_folder/.
# Comma-separated — add as many as you need.

RUNS="LUC_MOSITSRUN1_20260424"

# ── OPTIONAL — only change these if you need to ───────────────────────────────

# Execution profile:
#   standard — run locally on this machine
#   slurm    — HPC with a SLURM scheduler
#   conda    — resolve tool dependencies via conda
PROFILE="standard"

# Set to false if Medaka is not installed.
# The samtools consensus draft alone is usually accurate enough for
# species-level ITS2 identification without Medaka.
USE_MEDAKA="true"

# NCBI API key — optional.  Increases the Entrez rate limit from 3 to 10
# requests/second during reference database download.  Leave blank if you
# do not have one (anonymous access works fine).
NCBI_API_KEY=""

# ── DO NOT EDIT BELOW THIS LINE ──────────────────────────────────────────────

set -euo pipefail

# Resolve the pipeline root directory from wherever this script lives.
PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# input_folder is always the sibling directory next to this script.
BASE_DIR="${PIPELINE_DIR}/input_folder"

# Results go into results/ folder next to input_folder
OUTDIR="${PIPELINE_DIR}/results"

# Strip whitespace/newlines so multiline RUNS values work cleanly
RUNS="${RUNS//[$'\t\r\n ']/}"

echo ""
echo "============================================================"
echo "  ITS2 — Mosquito ITS2 Species Identification"
echo "  Started  : $(date)"
echo "============================================================"
echo "  Input    : $BASE_DIR"
echo "  Results  : $OUTDIR"
echo "  Profile  : $PROFILE"
echo "  Medaka   : $USE_MEDAKA"
echo ""
echo "  Runs to process:"
echo "$RUNS" | tr ',' '\n' | while read -r r; do
    echo "    - $r"
done
echo "============================================================"
echo ""

# ── Pre-flight checks ─────────────────────────────────────────────────────────

if ! command -v nextflow &>/dev/null; then
    echo "ERROR: nextflow is not on your PATH."
    echo ""
    echo "  Install it with:"
    echo "    curl -s https://get.nextflow.io | bash"
    echo "    mv nextflow ~/bin/"
    echo ""
    exit 1
fi

if [ ! -d "$BASE_DIR" ]; then
    echo "ERROR: input_folder not found at: $BASE_DIR"
    echo "  This should not happen — please re-download the pipeline."
    exit 1
fi

# Warn about any run folder that does not exist
IFS=',' read -ra RUN_ARRAY <<< "$RUNS"
for run in "${RUN_ARRAY[@]}"; do
    if [ ! -d "${BASE_DIR}/${run}" ]; then
        echo "WARNING: '${run}' not found in input_folder/ — check the folder name."
    fi
done

echo ""

# ── Auto-resume if a previous run exists ─────────────────────────────────────
RESUME_FLAG=""
if [ -d "${PIPELINE_DIR}/.nextflow" ]; then
    if [[ " ${*} " == *" --fresh "* ]]; then
        echo "  --fresh flag detected — starting from scratch"
        rm -rf "${PIPELINE_DIR}/work" "${PIPELINE_DIR}/.nextflow"
    else
        RESUME_FLAG="-resume"
        echo "  Previous run detected — resuming (pass --fresh to start over)"
    fi
fi

# Forward any extra flags the user passed, minus --fresh which we handled above
EXTRA_ARGS="${*/--fresh/}"

# ── Launch ────────────────────────────────────────────────────────────────────
nextflow run "${PIPELINE_DIR}/main.nf" \
    -profile       "$PROFILE"          \
    --base_dir     "$BASE_DIR"         \
    --runs         "$RUNS"             \
    --outdir       "$OUTDIR"           \
    --use_medaka   "$USE_MEDAKA"       \
    --ncbi_api_key "$NCBI_API_KEY"     \
    -with-report   "${OUTDIR}/pipeline_info/report.html"    \
    -with-timeline "${OUTDIR}/pipeline_info/timeline.html"  \
    -with-dag      "${OUTDIR}/pipeline_info/dag.svg"        \
    $RESUME_FLAG \
    $EXTRA_ARGS

EXIT_CODE=$?

echo ""
echo "============================================================"
if [ "$EXIT_CODE" -eq 0 ]; then
    echo "  Finished successfully : $(date)"
else
    echo "  Finished with errors  : $(date)"
    echo "  See logs in: ${OUTDIR}/pipeline_info/"
fi
echo "  Results : $OUTDIR"
echo "============================================================"

exit "$EXIT_CODE"
