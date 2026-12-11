#!/bin/bash
# =============================================================================
# 04k_submit_all_no_kostolac.sh -- Submit EVERY regression step again on the
# panel without the two Kostolac power plants (EXCLUDED_FACILITY_IDS in
# models_spec.R). Run it ON THE LOGIN NODE from the project folder; it only
# calls sbatch (no computation here):
#     bash 04k_submit_all_no_kostolac.sh
#
# Jobs submitted, all with EXCLUDE_KOSTOLAC=1 (results go to "_no_kostolac"
# folders, so the full-panel results are untouched):
#   04i_no_kostolac.sh             main models 1-7 + Conley (R15)  -> regressions/no_kostolac/
#   04j_robustness_no_kostolac.sh  robustness R1-R14               -> regressions/robustness_no_kostolac/
#   04c_ri.sh (array)              randomization inference draws   -> ri_no_kostolac/
#   04e_basin_diagnostics.R        basin tests 1, 2, 3, 6 (R17-R20) -> regressions/basin_diagnostics_no_kostolac/
#   04g_between_basin.sh (array)   tests 7 (leave one out), 8 (east/west) -> regressions/between_basin_no_kostolac/
#   04l_heterogeneity.sh           persistent vs degradable, commissions -> regressions/heterogeneity_no_kostolac/
#
# When they have finished (squeue -u $USER), the light login-node steps:
#     EXCLUDE_KOSTOLAC=1 Rscript code/04d_ri_pvalues.R            # needs 04i and 04c  (R16)
#     EXCLUDE_KOSTOLAC=1 Rscript code/04h_between_basin_summary.R # needs 04g
#     EXCLUDE_KOSTOLAC=1 Rscript code/04f_robustness_summary.R    # needs all of the above
# =============================================================================
set -euo pipefail

PARTITION="${PARTITION:-day}"          # change (or: PARTITION=... bash 04k_submit_all_no_kostolac.sh) for your cluster
cd "$(dirname "$0")"                   # project folder (this script lives there)
mkdir -p output/logs
EXP="--export=ALL,EXCLUDE_KOSTOLAC=1"

# Check that every job script and R script is in place before submitting anything.
missing=0
for f in 04i_no_kostolac.sh 04j_robustness_no_kostolac.sh 04c_ri.sh 04g_between_basin.sh 04l_heterogeneity.sh \
         code/04_regressions.R code/04c_ri.R code/04e_basin_diagnostics.R code/04g_between_basin.R \
         code/04l_heterogeneity.R code/pollutant_persistence.csv \
         code/models_spec.R; do
    if [ ! -f "$f" ]; then echo "MISSING: $(pwd)/$f"; missing=1; fi
done
if ! grep -q "EXCLUDE_KOSTOLAC" code/models_spec.R 2>/dev/null; then
    echo "OUTDATED: code/models_spec.R has no EXCLUDE_KOSTOLAC switch (copy the new version)"; missing=1
fi
if [ "$missing" -ne 0 ]; then
    echo "Nothing submitted. The .sh files belong in $(pwd), the .R files in $(pwd)/code."
    exit 1
fi

j_main=$(sbatch --parsable $EXP 04i_no_kostolac.sh)
j_rob=$(sbatch --parsable $EXP 04j_robustness_no_kostolac.sh)
j_ri=$(sbatch --parsable $EXP --job-name=4412_ri_nok \
        --output=output/logs/ri_nok_%A_%a.out --error=output/logs/ri_nok_%A_%a.err 04c_ri.sh)
j_bas=$(sbatch --parsable $EXP --job-name=4412_basin_nok --partition="$PARTITION" \
        --cpus-per-task=8 --mem=32G --time=03:00:00 \
        --output=output/logs/basin_diag_nok_%j.out --error=output/logs/basin_diag_nok_%j.err \
        --wrap "module purge; module load R; Rscript code/04e_basin_diagnostics.R")
j_btw=$(sbatch --parsable $EXP --job-name=4412_between_nok \
        --output=output/logs/between_nok_%A_%a.out --error=output/logs/between_nok_%A_%a.err \
        04g_between_basin.sh)
j_het=$(sbatch --parsable $EXP --job-name=4412_hetero_nok \
        --output=output/logs/heterogeneity_nok_%j.out --error=output/logs/heterogeneity_nok_%j.err \
        04l_heterogeneity.sh)

cat <<EOF
Submitted (all with EXCLUDE_KOSTOLAC=1):
  main models + Conley      job $j_main
  robustness R1-R14         job $j_rob
  randomization inference   job $j_ri (array)
  basin diagnostics         job $j_bas
  between-basin tests 7-8   job $j_btw (array)
  heterogeneity (H1-H3)     job $j_het
Check with: squeue -u \$USER
When all have finished, on the login node:
  EXCLUDE_KOSTOLAC=1 Rscript code/04d_ri_pvalues.R
  EXCLUDE_KOSTOLAC=1 Rscript code/04h_between_basin_summary.R
  EXCLUDE_KOSTOLAC=1 Rscript code/04f_robustness_summary.R
EOF
