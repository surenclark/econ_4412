# =============================================================================
# 04m_moderators_subsample.R -- Models 2, 4 and 6 (the GDP-gap and stringency
# moderator models) on a restricted sample, by default WITHOUT urban
# wastewater treatment plants and WITHOUT the Kostolac plants.
#
# Why: phi x GDP gap was 1.64 (p ~ 0.055) in model 4 on the no-Kostolac panel,
# which still includes municipal wastewater plants; those plants distort the
# exposure slopes through the foreign-share / population-served mechanism, so
# the moderator models are re-estimated on industrial facilities alone.
#
# Sample: EXCLUDE_KOSTOLAC=1 (default here) drops the Kostolac plants; the
# HET_SAMPLE setting (models_spec.R; default here "no_uwwtp") drops activity
# 5(f). The moderators (gdp_gap_c, stringency_c) are re-centred on the exposed
# facilities OF THIS SAMPLE, so phi is again the slope at the average moderator
# value (the interaction coefficients are unaffected by the re-centring).
#
# Run through SLURM from the project folder (it estimates regressions):
#     sbatch --export=ALL,EXCLUDE_KOSTOLAC=1,HET_SAMPLE=no_uwwtp \
#            --partition=day --cpus-per-task=8 --mem=32G --time=02:00:00 \
#            --output=output/logs/moderators_%j.out \
#            --wrap "module purge; module load R; Rscript code/04m_moderators_subsample.R"
#
# Writes to output/regressions/moderators[_no_kostolac]_<sample>/:
#   models.txt / models.tex   etable of models 2, 4, 6
#   key_effects.csv           phi, phi x EU, EU-pair slope and the moderator
#                             interactions, with SE, t-based p-value and 95% CI
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
if (Sys.getenv("EXCLUDE_KOSTOLAC") == "") Sys.setenv(EXCLUDE_KOSTOLAC = "1")   # defaults for this script
if (Sys.getenv("HET_SAMPLE") == "")       Sys.setenv(HET_SAMPLE = "no_uwwtp")

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = normalizePath(getwd()))
source(file.path(PROJECT_DIR, "code", "models_spec.R"))
PANEL_CSV <- file.path(PROJECT_DIR, "output", "panel.csv")
OUT_DIR   <- file.path(PROJECT_DIR, "output", "regressions", paste0("moderators", NOK_SUFFIX, HET_SUFFIX))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
setFixest_nthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1")))
options(width = 200)
say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

d <- fread(PANEL_CSV, select = PANEL_COLS, na.strings = c("", "NA"))
d <- drop_excluded(d, say = say)                       # EXCLUDE_KOSTOLAC=1
prep_panel(d)
d <- d[!is.na(y_thr)]
if (!is.null(HET_SAMPLE_EXPR)) {
  n0 <- nrow(d)
  d <- d[eval(parse(text = HET_SAMPLE_EXPR))]
  say(sprintf("Sample '%s' (%s): %s of %s rows kept", HET_SAMPLE, HET_SAMPLE_EXPR,
              format(nrow(d), big.mark = ","), format(n0, big.mark = ",")))
}
# Re-centre the moderators on this sample's exposed facilities.
fac <- unique(d[phi > 0, .(facility_id, gdp_gap_c, stringency_c)])
d[phi > 0, `:=`(gdp_gap_c = gdp_gap_c - mean(fac$gdp_gap_c, na.rm = TRUE),
                stringency_c = stringency_c - mean(fac$stringency_c, na.rm = TRUE))]
make_interactions(d)
say(sprintf("Panel: %s rows, %s facilities, %s exposed; GDP gap SD among exposed %.3f",
            format(nrow(d), big.mark = ","), format(uniqueN(d$facility_id), big.mark = ","),
            uniqueN(d[phi > 0, facility_id]), sd(fac$gdp_gap_c, na.rm = TRUE)))

cl <- as.formula(paste0("~", CLUSTER_VAR))
models <- list()
for (nm in c("m2", "m4", "m6")) {
  say("Estimating ", label_of(nm), ": ", FORMULAS[[nm]])
  models[[nm]] <- fepois(as.formula(FORMULAS[[nm]]), data = d, cluster = cl)
}

# Key effects with t-based p-values and 95% CIs (clusters - 1 df).
key <- rbindlist(lapply(names(models), function(nm) {
  m <- models[[nm]]; b <- coef(m); V <- vcov(m)
  G <- uniqueN(d[[CLUSTER_VAR]][obs(m)])
  combos <- list(phi = "phi", phi_x_internal = "phi_x_internal", phi_net_EU = c("phi", "phi_x_internal"),
                 phi_x_gdpgap = "phi_x_gdpgap", phi_x_stringency = "phi_x_stringency")
  rbindlist(lapply(names(combos), function(t) {
    tt <- combos[[t]]
    if (!all(tt %in% names(b))) return(NULL)
    est <- sum(b[tt]); se <- sqrt(sum(V[tt, tt]))
    data.table(model = nm, model_label = label_of(nm), term = t, term_label = term_label(t),
               estimate = est, std_error = se, p = 2 * pt(-abs(est / se), G - 1),
               ci95_low = est - qt(0.975, G - 1) * se, ci95_high = est + qt(0.975, G - 1) * se,
               n_obs = nobs(m), n_clusters = G)
  }))
}))
fwrite(key, file.path(OUT_DIR, "key_effects.csv"))

dict <- c(phi = "Foreign share $\\varphi$", phi_x_internal = "$\\varphi \\times$ EU pair",
          phi_x_gdpgap = "$\\varphi \\times$ GDP gap", phi_x_stringency = "$\\varphi \\times$ Stringency",
          log_N = "log total downstream population", y_thr = "Threshold-normalized releases")
etable(models, dict = dict, keep = c("%^phi", "log_N"), fitstat = ~ n + pr2, headers = label_of(names(models)),
       tex = TRUE, file = file.path(OUT_DIR, "models.tex"), replace = TRUE)
sink(file.path(OUT_DIR, "models.txt"))
cat("Sample:", if (EXCLUDE_KOSTOLAC) "without Kostolac;" else "", HET_SAMPLE, "\n\n")
print(etable(models, dict = dict, keep = c("%^phi", "log_N"), fitstat = ~ n + pr2, headers = label_of(names(models))))
cat("\nKey effects (t-based p-values and 95% CIs, clusters - 1 df):\n")
print(key[, .(model = model_label, term = term_label, estimate = round(estimate, 3), se = round(std_error, 3),
              p = signif(p, 3), ci95 = sprintf("[%.3f, %.3f]", ci95_low, ci95_high))], row.names = FALSE)
sink()
cat(readLines(file.path(OUT_DIR, "models.txt")), sep = "\n")
say("Done. Results in ", OUT_DIR)
