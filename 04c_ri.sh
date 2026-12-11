#!/bin/bash
# =============================================================================
# 04c_ri.sh -- SLURM job array for the randomization inference (04c_ri.R).
#
# Submit from the project folder (4412_final), AFTER 02_build_panel.py:
#     mkdir -p output/logs && sbatch 04c_ri.sh
# Then, when every task has finished (check with: squeue -u $USER), and after
# 04_regressions.sh has written output/regressions/key_effects.csv, on the login node:
#     Rscript code/04d_ri_pvalues.R
#
# Total draws = (number of array tasks) x RI_DRAWS_PER_TASK = 50 x 20 = 1,000.
# Each draw re-estimates every model in RI_MODELS once.
#
# Sizing: look at elapsed_sec in output/regressions/model_log.csv. One draw
# takes about the sum of elapsed_sec over RI_MODELS (somewhat less, since SEs
# are skipped). Time per task ~ RI_DRAWS_PER_TASK x that; set --time with a
# margin. Draws are saved as they finish, so a task that times out keeps its
# completed draws, and 04d uses whatever is there.
# =============================================================================
#SBATCH --job-name=4412_ri
#SBATCH --partition=day            # change to your cluster's partition
#SBATCH --array=1-50               # 50 tasks; each with its own seed
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=output/logs/ri_%A_%a.out
#SBATCH --error=output/logs/ri_%A_%a.err

set -euo pipefail

module purge
module load R                      # same R module as 04_regressions.sh

export PROJECT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$PROJECT_DIR"
mkdir -p output/logs output/ri

# Which models to re-estimate under each placebo assignment, and draws per task.
export RI_MODELS="m2,m5,m7"      # main, stringency mechanism, both fixed effects
export RI_DRAWS_PER_TASK=20

echo "Array task ${SLURM_ARRAY_TASK_ID:-1} of job ${SLURM_ARRAY_JOB_ID:-local} on $(hostname) at $(date)"
Rscript code/04c_ri.R
echo "Finished at $(date)"
