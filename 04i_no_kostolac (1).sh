#!/bin/bash
# =============================================================================
# 04i_no_kostolac.sh -- SLURM job that runs the seven main fepois regressions
# on the panel WITHOUT the two Kostolac power plants (MODEL_SET=no_kostolac;
# the facility IDs are EXCLUDED_FACILITY_IDS in models_spec.R).
#
# Submit from the project folder (4412_final):
#     sbatch 04i_no_kostolac.sh
#
# Prerequisites: output/panel.csv from 02_build_panel.py (run on the login
# node), and R with the fixest and data.table packages.
#
# Adjust the partition, time, memory and the "module load" line to your
# cluster. Results go to output/regressions/no_kostolac/; the job log to output/logs/.
# =============================================================================
#SBATCH --job-name=4412_nokost
#SBATCH --partition=day            # change to your cluster's partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8          # fixest uses these threads (N_THREADS in the R script)
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=output/logs/no_kostolac_%j.out
#SBATCH --error=output/logs/no_kostolac_%j.err

set -euo pipefail

# --- Environment ------------------------------------------------------------
module purge
module load R                      # e.g. "module load R/4.4.1"; check with: module avail R

# --- Run ----------------------------------------------------------------------
export PROJECT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
export MODEL_SET=no_kostolac
cd "$PROJECT_DIR"
mkdir -p output/logs output/regressions

echo "Job ${SLURM_JOB_ID:-local} on $(hostname) at $(date)"
echo "CPUs: ${SLURM_CPUS_PER_TASK:-1}; memory requested: ${SLURM_MEM_PER_NODE:-unknown} MB"

# GNU time (if available) records wall time and peak memory for the whole R run.
if [ -x /usr/bin/time ]; then
    /usr/bin/time -v Rscript code/04_regressions.R 2> >(tee output/logs/no_kostolac_${SLURM_JOB_ID:-local}_time.txt >&2)
else
    Rscript code/04_regressions.R
fi

echo "Finished at $(date)"
# After the job ends, `seff <jobid>` or `sacct -j <jobid> --format=JobID,Elapsed,MaxRSS,TotalCPU`
# give SLURM's own record of run time and memory.
