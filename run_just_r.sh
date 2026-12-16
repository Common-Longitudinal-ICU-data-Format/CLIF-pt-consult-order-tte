#!/usr/bin/env bash
# ════════════════════════════════════════════════════════════════════════════════
#  run_just_r.sh — Execute only the R steps of the pipeline
#
#  Steps:
#    4. R       04_table_one.R
#    5. R       05_ccw.R
#
#  Usage:  bash run_just_r.sh
#     or:  sbatch [options] run_just_r.sh   (from the repo root)
# ════════════════════════════════════════════════════════════════════════════════
set -euo pipefail

# ── colours ──────────────────────────────────────────────────────────────────
GREEN="\033[32m"; RED="\033[31m"; CYAN="\033[36m"; YELLOW="\033[33m"
BOLD="\033[1m"; RESET="\033[0m"

# ── paths ────────────────────────────────────────────────────────────────────
# The folder this script is in. When it is submitted directly with sbatch,
# Slurm runs a copy from its spool folder, so fall back to the folder the job
# was submitted from (submit from the repo root).
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ ! -d "${PROJECT_ROOT}/code" && -n "${SLURM_SUBMIT_DIR:-}" ]]; then
  PROJECT_ROOT="${SLURM_SUBMIT_DIR}"
fi
if [[ ! -d "${PROJECT_ROOT}/code" ]]; then
  echo "No code/ folder in ${PROJECT_ROOT}. Submit the job from the repo root." >&2
  exit 1
fi
TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
LOG_DIR="${PROJECT_ROOT}"
LOG_FILE="${LOG_DIR}/pipeline_${TIMESTAMP}.log"
mkdir -p "$LOG_DIR"

# ── logging ──────────────────────────────────────────────────────────────────
log() { echo -e "$1" | tee -a "$LOG_FILE"; }

log "${CYAN}${BOLD} CLIF PT Consult-order-tte Pipeline${RESET}"
log "Started: $(date)"
log "Log: ${LOG_FILE}"
log ""

# ── environment (renv) ─────────────────────────────────────────────────────────
if ! command -v Rscript >/dev/null 2>&1; then
  log "${RED}Rscript not found. Steps 4 & 5 could not be run.${RESET}"
  exit 1
else
  #Load renv
  cd "$PROJECT_ROOT"
  Rscript -e 'renv::restore(prompt = FALSE)' || { log "${RED}renv::restore failed${RESET}"; exit 1; }
  log "${CYAN}RENV Status:${RESET}"
  Rscript -e 'renv::status()'
  log "========== STARTING STEP 4: Table One =========="
  if Rscript code/4_table_one.R; then
    log "Step 4: Table One ran successfully"
  else
    log "${RED}Step 4: Table One FAILED${RESET}"
    exit 1
  fi

  log "========== STARTING STEP 5: CCW =========="
  # The bootstrap runs on SLURM_CPUS_PER_TASK cores (set with sbatch --cpus-per-task).
  # One math-library thread per R worker so the workers don't compete for cores.
  log "Bootstrap cores: CCW_CORES=${CCW_CORES:-unset}, SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-unset} (step 5 log shows the number used)"
  if OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 Rscript code/5_ccw_survival.R; then
    log "Step 5: CCW_survival ran successfully"
  else
    log "${RED}Step 5: CCW FAILED${RESET}"
    exit 1
  fi
fi

# ── output files ──────────────────────────────────────────────────────────────
log ""
log "Output files in ${PROJECT_ROOT}/output/final/:"
if [ -d "${PROJECT_ROOT}/output/final" ]; then
  # List generated files with sizes
  find "${PROJECT_ROOT}/output/final" -type f -newer "${LOG_FILE}" -exec ls -lh {} \; 2>/dev/null | \
    awk '{printf "  %-8s %s\n", $5, $NF}' | tee -a "$LOG_FILE" || true
  # If nothing newer, just list everything
  FILE_COUNT=$(find "${PROJECT_ROOT}/output/final" -type f | wc -l | tr -d ' ')
  log "  Total files: ${FILE_COUNT}"
else
  log "  (directory not yet created)"
fi

log ""
log "Full log: ${LOG_FILE}"
log "Finished: $(date)"
