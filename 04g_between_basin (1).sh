#!/bin/bash
# =============================================================================
# 04g_between_basin.sh -- SLURM job array for 04g_between_basin.R
# (between-basin tests: 7 leave-one-out, 8 east vs west).
#
# Submit from the project folder (4412_final), AFTER 02_build_panel.py:
#     mkdir -p output/logs && sbatch 04g_between_basin.sh
# Then, when every task has finished (squeue -u $USER), on the login node:
#     Rscript code/04h_between_basin_summary.R
#
# Array layout:
#   task 1        baseline (full sample) + test 8 (east vs west): 7 fits
#   task 2        test 7b, leave one border out: 2 fits per border group
#   tasks 3..N    test 7a, leave one basin out: 2 fits per basin, the basins
#                 with exposed facilities split evenly over these N-2 tasks
#
# Sizing: one fit takes about elapsed_sec of model 2 in
# output/regressions/model_log.csv (the Mundlak fit somewhat longer). With
# about B exposed basins, a basin task does ~2 x B / (N-2) fits; raise --array
# (more tasks) or --time if needed. Basin results are written after every
# basin, so a task that times out keeps what it finished, and 04h lists any
# basins that are missing.
# =============================================================================
#SBATCH --job-name=4412_between
#SBATCH --partition=day            # change to your cluster's partition
#SBATCH --array=1-22               # 1 = test 8, 2 = borders, 3-22 = 20 basin tasks
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=output/logs/between_%A_%a.out
#SBATCH --error=output/logs/between_%A_%a.err

set -euo pipefail

module purge
module load R                      # same R module as 04_regressions.sh

export PROJECT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$PROJECT_DIR"
mkdir -p output/logs output/regressions/between_basin

echo "Array task ${SLURM_ARRAY_TASK_ID:-0} of ${SLURM_ARRAY_TASK_COUNT:-0} (job ${SLURM_ARRAY_JOB_ID:-local}) on $(hostname) at $(date)"
Rscript code/04g_between_basin.R
echo "Finished at $(date)"
