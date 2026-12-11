#!/bin/bash
# =============================================================================
# 04l_heterogeneity.sh -- SLURM job for 04l_heterogeneity.R: where should
# free-riding be strongest? H1 persistent vs degradable pollutants (within
# facility-year), H2 commission vs no commission, H3 Rhine / Danube / Elbe /
# Meuse separately.
#
# Submit from the project folder (4412_final):
#     sbatch 04l_heterogeneity.sh                                   # full panel
#     sbatch --export=ALL,EXCLUDE_KOSTOLAC=1 04l_heterogeneity.sh   # without Kostolac
# Results go to output/regressions/heterogeneity[_no_kostolac]/.
# =============================================================================
#SBATCH --job-name=4412_hetero
#SBATCH --partition=day            # change to your cluster's partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8          # fixest uses these threads (N_THREADS in the R script)
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=output/logs/heterogeneity_%j.out
#SBATCH --error=output/logs/heterogeneity_%j.err

set -euo pipefail

# --- Environment ------------------------------------------------------------
module purge
module load R                      # e.g. "module load R/4.4.1"; check with: module avail R

# --- Run ----------------------------------------------------------------------
export PROJECT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$PROJECT_DIR"
mkdir -p output/logs output/regressions

echo "Job ${SLURM_JOB_ID:-local} on $(hostname) at $(date)"
echo "CPUs: ${SLURM_CPUS_PER_TASK:-1}; memory requested: ${SLURM_MEM_PER_NODE:-unknown} MB"

# GNU time (if available) records wall time and peak memory for the whole R run.
if [ -x /usr/bin/time ]; then
    /usr/bin/time -v Rscript code/04l_heterogeneity.R 2> >(tee output/logs/heterogeneity_${SLURM_JOB_ID:-local}_time.txt >&2)
else
    Rscript code/04l_heterogeneity.R
fi

echo "Finished at $(date)"
# After the job ends, `seff <jobid>` or `sacct -j <jobid> --format=JobID,Elapsed,MaxRSS,TotalCPU`
# give SLURM's own record of run time and memory.
