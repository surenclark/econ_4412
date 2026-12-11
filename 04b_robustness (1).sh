#!/bin/bash
# =============================================================================
# 04b_robustness.sh -- SLURM job that runs the robustness regressions R1-R14
# (04_regressions.R with MODEL_SET=robustness), numbered as in the write-up:
#   R1-R2   Cross at 25 and 50 km in place of phi
#   R3-R6   phi with 25/100 km windows and 3/10 km buffers
#   R7      outcome in kg
#   R8      model 2 without urban wastewater treatment plants
#   R9      model 2 without Switzerland
#   R10-R12 models 2/3/7 on the border-region sample (within 100 km of a border)
#   R13-R14 model 2 with NUTS-2 x year FE, without and with basin x year FE
# Labels come from CHECKS in models_spec.R. R15 (Conley) runs in the main job,
# R16 in 04c/04d, R17-R20 in 04e; 04f_robustness_summary.R collects all of them.
#
# Submit from the project folder (4412_final):
#     sbatch 04b_robustness.sh
#
# Prerequisites: output/panel.csv from 02_build_panel.py (run on the login
# node), and R with the fixest and data.table packages.
#
# Adjust the partition, time, memory and the "module load" line to your
# cluster. Results go to output/regressions/robustness/; the job log to output/logs/.
# =============================================================================
#SBATCH --job-name=4412_robust
#SBATCH --partition=day            # change to your cluster's partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8          # fixest uses these threads (N_THREADS in the R script)
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=output/logs/robustness_%j.out
#SBATCH --error=output/logs/robustness_%j.err

set -euo pipefail

# --- Environment ------------------------------------------------------------
module purge
module load R                      # e.g. "module load R/4.4.1"; check with: module avail R

# --- Run ----------------------------------------------------------------------
export PROJECT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
export MODEL_SET=robustness
cd "$PROJECT_DIR"
mkdir -p output/logs output/regressions

echo "Job ${SLURM_JOB_ID:-local} on $(hostname) at $(date)"
echo "CPUs: ${SLURM_CPUS_PER_TASK:-1}; memory requested: ${SLURM_MEM_PER_NODE:-unknown} MB"

# GNU time (if available) records wall time and peak memory for the whole R run.
if [ -x /usr/bin/time ]; then
    /usr/bin/time -v Rscript code/04_regressions.R 2> >(tee output/logs/robustness_${SLURM_JOB_ID:-local}_time.txt >&2)
else
    Rscript code/04_regressions.R
fi

echo "Finished at $(date)"
# After the job ends, `seff <jobid>` or `sacct -j <jobid> --format=JobID,Elapsed,MaxRSS,TotalCPU`
# give SLURM's own record of run time and memory.
