# =============================================================================
# 04_regressions.R -- PPML models estimated with fixest::fepois.
#
# Four model sets, chosen with the environment variable MODEL_SET:
#     main         the seven main models (default)        -> output/regressions/
#     robustness   the robustness variations on model 2   -> output/regressions/robustness/
#     no_kostolac  the seven main models on the panel without the facilities in
#                  EXCLUDED_FACILITY_IDS (models_spec.R: the two Kostolac power
#                  plants)                               -> output/regressions/no_kostolac/
#     robustness_no_kostolac  the robustness models on that same reduced panel
#                                                        -> output/regressions/robustness_no_kostolac/
# Run through SLURM (04_regressions.sh runs main, 04b_robustness.sh runs
# robustness, 04i_no_kostolac.sh runs no_kostolac, 04j_robustness_no_kostolac.sh
# runs robustness_no_kostolac), or directly:
#     Rscript code/04_regressions.R
#     MODEL_SET=robustness Rscript code/04_regressions.R
#
# Model definitions live in code/models_spec.R (shared with 04c_ri.R).
#
# Reads output/panel.csv (built by 02_build_panel.py) and writes, per set:
#     models.tex            all models of the set in one LaTeX table (etable)
#     models.txt            the same table as plain text, all coefficients
#     coefficients.csv      every coefficient, SE, p-value, by model
#     key_effects.csv       border-exposure coefficients plus the net EU-internal
#                           effects (e.g. phi + phi x EUpair), with clustered SEs,
#                           95% CIs in % terms, and for phi terms the effect of
#                           +0.1; the main set's file is read by 04d_ri_pvalues.R
#                           (robustness models r_no_uwwtp and r_no_ch use a
#                           restricted sample; see ROBUST_SUBSETS in models_spec.R)
#     model_log.csv         run time, memory, observations, clusters and convergence per model
#     equivalence_tests.csv one-sided equivalence tests of the exposure slopes against
#                           EQUIV_BENCHMARKS (models_spec.R): H0 beta >= delta vs
#                           H1 beta < delta, for phi (non-EU downstream) and phi + phi x EU
#                           pair (EU downstream) in every model with a phi term; plus the
#                           one-sided upper bound (smallest effect that can be ruled out)
#                           and the TOST margin (90% CI inside -margin..+margin)
#     equivalence_tests.txt the same, printed
#
# Confidence intervals and p-values use the t distribution with (number of
# clusters - 1) degrees of freedom, as fixest does for clustered SEs (the Conley
# rows use the normal). key_effects.csv has, for every key term: 95% and 90% CIs
# on the coefficient scale, the % effect of a one-unit change with its 95% CI,
# and for phi terms the % effect of +0.1 with 95% and 90% CIs.
#     conley_main.txt       (main and no_kostolac sets) model 2 with Conley spatial SEs
#     conley_key_effects.csv (main set only) check R15: key effects of model 2
#                           with Conley SEs, same columns as key_effects.csv
#     models_panel_<A-D>.tex (robustness set only) the robustness table split by
#                           panel of the write-up table, so each fits on a page
#
# Labels: every output carries the check number and full description from
# CHECKS / MODEL_LABELS in models_spec.R (columns check_id, model_label,
# check_description, term_label; etable column headers "(R7) Outcome in kg").
# check_id is the number in the write-up table (R1-R14 here, R15 = Conley).
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = normalizePath(file.path(getwd())))
PANEL_CSV   <- file.path(PROJECT_DIR, "output", "panel.csv")
source(file.path(PROJECT_DIR, "code", "models_spec.R"))
MODEL_SET   <- Sys.getenv("MODEL_SET", unset = "main")
if (EXCLUDE_KOSTOLAC && MODEL_SET %in% c("main", "robustness"))   # see models_spec.R
  MODEL_SET <- paste0(if (MODEL_SET == "main") "" else "robustness_", "no_kostolac")
SETS <- c("main", "robustness", "no_kostolac", "robustness_no_kostolac")
if (!MODEL_SET %in% SETS) stop("MODEL_SET must be one of: ", paste(SETS, collapse = ", "))
IS_ROB      <- MODEL_SET %in% c("robustness", "robustness_no_kostolac")   # robustness models + subsets
EXCLUDE_IDS <- MODEL_SET %in% c("no_kostolac", "robustness_no_kostolac")  # drop EXCLUDED_FACILITY_IDS
MODELS_RUN  <- if (IS_ROB) ROBUST_FORMULAS else FORMULAS
OUT_DIR     <- file.path(PROJECT_DIR, "output", "regressions", if (MODEL_SET == "main") "" else MODEL_SET)

RUN_CONLEY   <- MODEL_SET %in% c("main", "no_kostolac")   # Conley SEs for model 2 (main sets only)
CONLEY_KM    <- 100          # Conley distance cutoff (km)
N_THREADS    <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
setFixest_nthreads(N_THREADS)
t_start <- Sys.time()
say <- function(...) cat(sprintf("[%7.0fs] ", as.numeric(difftime(Sys.time(), t_start, units = "secs"))),
                         ..., "\n", sep = "")

# Peak resident memory of this R process so far (Linux only), in MB.
peak_rss_mb <- function() {
  f <- "/proc/self/status"
  if (!file.exists(f)) return(NA_real_)
  line <- grep("^VmHWM:", readLines(f), value = TRUE)
  if (!length(line)) return(NA_real_)
  as.numeric(gsub("[^0-9]", "", line)) / 1024
}

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
say("Reading ", PANEL_CSV)
d <- fread(PANEL_CSV, select = PANEL_COLS, na.strings = c("", "NA"))
say(sprintf("Loaded %s rows, %s facilities, %s pollutants, years %d-%d (%.1f MB in memory)",
            format(nrow(d), big.mark = ","), format(uniqueN(d$facility_id), big.mark = ","),
            uniqueN(d$pollutant), min(d$year), max(d$year),
            as.numeric(object.size(d)) / 1024^2))
src_file <- file.path(PROJECT_DIR, "output", "data_source.txt")
if (file.exists(src_file)) say("Panel built from E-PRTR source: ", paste(readLines(src_file), collapse = ", "))
prep_panel(d)
if (EXCLUDE_IDS) {
  # Drop the facilities in EXCLUDED_FACILITY_IDS (models_spec.R) from every model.
  found <- intersect(EXCLUDED_FACILITY_IDS, unique(d$facility_id))
  if (length(found) < length(EXCLUDED_FACILITY_IDS))
    say("WARNING: not in the panel: ", paste(setdiff(EXCLUDED_FACILITY_IDS, found), collapse = ", "))
  n0 <- nrow(d); n0_thr <- sum(!is.na(d$y_thr))
  share <- d[phi > 0 & eu_pair == 0 & !is.na(y_thr), sum(y_thr[facility_id %in% found]) / sum(y_thr)]
  d <- d[!facility_id %in% found]
  say(sprintf("Excluded %d facility IDs (%s): %s rows dropped (%s with a threshold); they held %.1f%% of exposed non-EU-pair releases / threshold",
              length(found), paste(found, collapse = ", "), format(n0 - nrow(d), big.mark = ","),
              format(n0_thr - sum(!is.na(d$y_thr)), big.mark = ","), 100 * share))
}
say("Model set: ", MODEL_SET, " (", length(MODELS_RUN), " models) -> ", OUT_DIR)
say(sprintf("Outcome releases / threshold: %s rows (%.1f%%) have no water threshold and are left out",
            format(sum(is.na(d$y_thr)), big.mark = ","), 100 * mean(is.na(d$y_thr))))

# ---------------------------------------------------------------------------
# Estimation, with timing and memory for each model
# ---------------------------------------------------------------------------
models <- list()
log_rows <- list()
n_clusters <- c()                 # clusters used by each model (for t-based CIs)
for (nm in names(MODELS_RUN)) {
  say("Estimating ", label_of(nm), " [", nm, "]: ", MODELS_RUN[[nm]])
  if (IS_ROB) say("  ", label_of(nm, long = TRUE))
  # Sample restriction (robustness models listed in ROBUST_SUBSETS), else full panel.
  sub_expr <- if (IS_ROB) ROBUST_SUBSETS[[nm]] else NULL
  dm <- if (is.null(sub_expr)) d else d[eval(parse(text = sub_expr))]
  if (!is.null(sub_expr)) {
    say(sprintf("  sample: %s  (%s of %s rows, %s of %s facilities kept)", sub_expr,
                format(nrow(dm), big.mark = ","), format(nrow(d), big.mark = ","),
                format(uniqueN(dm$facility_id), big.mark = ","), format(uniqueN(d$facility_id), big.mark = ",")))
  }
  invisible(gc(reset = TRUE))
  tm <- system.time(
    m <- fepois(as.formula(MODELS_RUN[[nm]]), data = dm, cluster = as.formula(paste0("~", CLUSTER_VAR)))
  )
  g <- gc()
  models[[nm]] <- m
  n_clusters[nm] <- uniqueN(dm[[CLUSTER_VAR]][obs(m)])
  log_rows[[nm]] <- data.table(
    model           = nm,
    check_id        = check_id(nm),
    model_label     = label_of(nm),
    check_description = label_of(nm, long = TRUE),
    formula         = MODELS_RUN[[nm]],
    sample          = if (is.null(sub_expr)) "full panel" else sub_expr,
    sample_rows     = nrow(dm),
    n_obs           = nobs(m),
    n_removed       = nrow(dm) - nobs(m),                 # dropped by fepois (NA outcome, separation)
    n_clusters      = n_clusters[[nm]],
    elapsed_sec     = unname(tm["elapsed"]),
    cpu_user_sec    = unname(tm["user.self"]),
    r_max_mem_mb    = sum(g[, ncol(g)]),          # "max used" (Mb) since gc reset
    process_peak_mb = peak_rss_mb(),
    model_size_mb   = as.numeric(object.size(m)) / 1024^2,
    iterations      = m$iterations,
    converged       = isTRUE(m$convStatus),
    threads         = N_THREADS
  )
  say(sprintf("  done in %.1fs; %s obs used (%s removed); converged = %s",
              tm["elapsed"], format(nobs(m), big.mark = ","),
              format(nrow(dm) - nobs(m), big.mark = ","), isTRUE(m$convStatus)))
}

# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------
dict <- c(phi = "Foreign share $\\varphi$", phi_x_internal = "$\\varphi \\times$ EU pair",
          phi_x_gdpgap = "$\\varphi \\times$ GDP gap", phi_x_stringency = "$\\varphi \\times$ Stringency",
          cross = "Cross (25 km)", cross_x_internal = "Cross (25 km) $\\times$ EU pair",
          cross_50 = "Cross (50 km)", cross_50_x_internal = "Cross (50 km) $\\times$ EU pair",
          log_Q = "log mean discharge", log_N = "log total downstream population",
          sea_25 = "Reaches sea within 25 km", releases_kg = "Releases to water (kg)",
          y_thr = "Releases / water threshold",
          activity = "Activity", country = "Country", basin_l5 = "Basin", pollutant = "Pollutant",
          year = "Year")
for (v in PHI_VARIANTS) {
  lab <- sub("_b(.+)_w(.+)", "\\1 km buffer, \\2 km window", v)
  dict[paste0("phi", v)] <- sprintf("$\\varphi$ (%s)", lab)
  dict[paste0("phi", v, "_x_internal")] <- sprintf("$\\varphi$ (%s) $\\times$ EU pair", lab)
  dict[paste0("log_N", v)] <- sprintf("log N (%s)", lab)
}
keep_vars <- c("%^phi", "%^cross", "%^log_N", "log_Q")

headers <- label_of(names(models))        # "(R7) Outcome in kg", "(2) Baseline + log N (main)"
if (EXCLUDE_IDS) headers <- paste(headers, "[no Kostolac]")
etable(models, tex = TRUE, dict = dict, keep = keep_vars, fitstat = ~ n + pr2,
       headers = headers, file = file.path(OUT_DIR, "models.tex"), replace = TRUE)
sink(file.path(OUT_DIR, "models.txt"))
if (EXCLUDE_IDS)
  cat(if (IS_ROB) "Robustness" else "Main", " models on the panel WITHOUT these facility IDs (EXCLUDED_FACILITY_IDS in models_spec.R):\n  ",
      paste(EXCLUDED_FACILITY_IDS, collapse = "\n   "), "\n\n", sep = "")
if (IS_ROB) {
  cat("Robustness checks (numbering as in the write-up table):\n")
  for (nm in names(models)) cat(sprintf("  %-28s %s\n", paste0("[", nm, "]"), label_of(nm, long = TRUE)))
  cat("\n")
}
print(etable(models, dict = dict, fitstat = ~ n + pr2, headers = headers))
sink()
# Robustness set: one LaTeX table per panel of the write-up table (A-D).
if (IS_ROB) {
  ck <- CHECKS[CHECKS$key %in% names(models), ]
  for (pn in unique(ck$panel)) {
    keys <- ck$key[ck$panel == pn]
    tag  <- substr(pn, 1, 1)
    etable(models[keys], tex = TRUE, dict = dict, keep = keep_vars, fitstat = ~ n + pr2,
           headers = label_of(keys), title = paste("Robustness checks, panel", pn),
           file = file.path(OUT_DIR, sprintf("models_panel_%s.tex", tag)), replace = TRUE)
  }
}

# Label columns added to every CSV.
add_labels <- function(dt) {
  dt[, `:=`(check_id = check_id(model), model_label = label_of(model),
            check_description = label_of(model, long = TRUE), term_label = term_label(term))]
  setcolorder(dt, c("check_id", "model", "model_label", "check_description", "term", "term_label"))
  dt
}

coefs <- rbindlist(lapply(names(models), function(nm) {
  ct <- coeftable(models[[nm]])
  data.table(model = nm, term = rownames(ct), estimate = ct[, 1], std_error = ct[, 2],
             z_value = ct[, 3], p_value = ct[, 4], pct_effect = 100 * (exp(ct[, 1]) - 1))
}))
fwrite(add_labels(coefs), file.path(OUT_DIR, "coefficients.csv"))

# Key terms and net EU-internal effects, with clustered SEs.
key <- rbindlist(lapply(names(models), function(nm) {
  k <- key_estimates(models[[nm]], with_se = TRUE)
  if (nrow(k)) k[, `:=`(model = nm, df = n_clusters[[nm]] - 1)]
  k
}), fill = TRUE)

# p-values and confidence intervals. df = clusters - 1 (t distribution, as in
# fixest); df = Inf gives the normal (used for Conley SEs).
is_phi <- function(term) grepl("^phi", term)
add_effect_cols <- function(k) {
  t95 <- qt(0.975, k$df); t90 <- qt(0.95, k$df)
  k[, p_cluster := 2 * pt(-abs(estimate / std_error), df)]
  k[, `:=`(ci95_low = estimate - t95 * std_error, ci95_high = estimate + t95 * std_error,
           ci90_low = estimate - t90 * std_error, ci90_high = estimate + t90 * std_error)]
  # Percent effect of a one-unit change (for phi: from 0 to 1, i.e. all foreign).
  k[, pct_effect := 100 * (exp(estimate) - 1)]
  k[, ci95_pct_low  := 100 * (exp(ci95_low) - 1)]
  k[, ci95_pct_high := 100 * (exp(ci95_high) - 1)]
  # Percent effect of +0.1 of phi (phi terms only), with 95% and 90% CIs.
  per <- function(x) fifelse(is_phi(k$term), 100 * (exp(0.1 * x) - 1), NA_real_)
  k[, `:=`(pct_per_0.1 = per(estimate),
           ci95_pct_per_0.1_low = per(ci95_low), ci95_pct_per_0.1_high = per(ci95_high),
           ci90_pct_per_0.1_low = per(ci90_low), ci90_pct_per_0.1_high = per(ci90_high))]
  k
}
key <- add_labels(add_effect_cols(key))
fwrite(key, file.path(OUT_DIR, "key_effects.csv"))

# One-sided equivalence tests (EQUIV_BENCHMARKS, EQUIV_ALPHA in models_spec.R).
# For each free-riding slope -- phi (non-EU downstream) and phi_net_EU (EU
# downstream), including the phi variants of the robustness models -- and each
# benchmark delta: t = (b - delta) / se, p = Pr(T <= t); reject H0 (beta >= delta)
# when p < EQUIV_ALPHA. Also the one-sided upper bound b + t_{1-alpha} se (the
# smallest effect that can be ruled out) and the TOST margin max(|90% CI|)
# (the effect is within +-margin at the 5% level).
equivalence_tests <- function(k) {
  slopes <- k[is_phi(term) & !grepl("_x_", term)]          # phi, phi<variant>, *_net_EU
  if (!nrow(slopes)) return(NULL)
  rbindlist(lapply(seq_len(nrow(slopes)), function(i) {
    r <- slopes[i]
    tq <- qt(1 - EQUIV_ALPHA, r$df)
    ub <- r$estimate + tq * r$std_error
    margin <- max(abs(r$ci90_low), abs(r$ci90_high))
    tt <- (r$estimate - EQUIV_BENCHMARKS) / r$std_error
    data.table(model = r$model, term = r$term,
               slope = if (grepl("_net_EU$", r$term)) "EU downstream (beta1 + beta2)" else "non-EU downstream (beta1)",
               estimate = r$estimate, std_error = r$std_error, df = r$df,
               pct_per_0.1 = r$pct_per_0.1,
               upper_bound = ub, upper_bound_pct_per_0.1 = 100 * (exp(0.1 * ub) - 1),
               tost_margin = margin, tost_margin_pct_per_0.1 = 100 * (exp(0.1 * margin) - 1),
               benchmark = names(EQUIV_BENCHMARKS), delta = unname(EQUIV_BENCHMARKS),
               delta_pct_per_0.1 = 100 * (exp(0.1 * EQUIV_BENCHMARKS) - 1),
               t_stat = unname(tt), p_one_sided = pt(unname(tt), r$df),
               reject_at_alpha = pt(unname(tt), r$df) < EQUIV_ALPHA)
  }))
}
eq <- equivalence_tests(key)
if (!is.null(eq)) {
  eq <- add_labels(eq)
  fwrite(eq, file.path(OUT_DIR, "equivalence_tests.csv"))
  sink(file.path(OUT_DIR, "equivalence_tests.txt"))
  cat(sprintf("One-sided equivalence tests at alpha = %.2f: H0 beta >= delta vs H1 beta < delta.\n", EQUIV_ALPHA))
  cat("upper_bound = smallest effect ruled out (one-sided); tost_margin = effect within +-margin (90% CI).\n")
  cat("All effects also as % change in releases / threshold per +0.1 of phi.\n\n")
  print(eq[, .(model = model_label, term = term_label, estimate = round(estimate, 3),
               se = round(std_error, 3), ub_pct = round(upper_bound_pct_per_0.1, 1),
               tost_pct = round(tost_margin_pct_per_0.1, 1), benchmark,
               delta_pct = round(delta_pct_per_0.1, 1), t = round(t_stat, 2),
               p = signif(p_one_sided, 3), reject = reject_at_alpha)], nrows = 2000, row.names = FALSE)
  sink()
}

if (RUN_CONLEY) {
  say("Main model (", MAIN_MODEL, ") with Conley SEs (", CONLEY_KM, " km)")
  mm <- models[[MAIN_MODEL]]
  tm <- system.time(sc <- summary(mm, vcov = conley(CONLEY_KM)))
  sink(file.path(OUT_DIR, "conley_main.txt"))
  cat(label_of("m2_conley", long = TRUE), "(check", check_id("m2_conley"), ")\n\n")
  print(sc)
  sink()
  # Check R15: key effects (incl. net EU effect) with the Conley variance matrix.
  kc <- key_estimates(mm, vcov_mat = vcov(sc))[, `:=`(model = "m2_conley", df = Inf)]
  kc <- add_labels(add_effect_cols(kc))
  kc[, se_type := sprintf("Conley, %d km", CONLEY_KM)]
  fwrite(kc, file.path(OUT_DIR, "conley_key_effects.csv"))
  eqc <- equivalence_tests(kc)                       # equivalence tests with Conley SEs
  if (!is.null(eqc)) {
    eqc <- add_labels(eqc)[, se_type := sprintf("Conley, %d km", CONLEY_KM)]
    fwrite(eqc, file.path(OUT_DIR, "conley_equivalence_tests.csv"))
  }
  say(label_of("m2_conley", long = TRUE), ":")
  print(kc[, .(check_id, term_label, estimate = round(estimate, 3), se = round(std_error, 3),
               p = signif(p_cluster, 3))])
  log_rows[["conley"]] <- data.table(model = paste0(MAIN_MODEL, "_conley"),
                                        check_id = check_id("m2_conley"),
                                        model_label = label_of("m2_conley"),
                                        check_description = label_of("m2_conley", long = TRUE),
                                        formula = MODELS_RUN[[MAIN_MODEL]],
                                        n_obs = nobs(mm), n_removed = nrow(d) - nobs(mm),
                                        elapsed_sec = unname(tm["elapsed"]),
                                        cpu_user_sec = unname(tm["user.self"]),
                                        r_max_mem_mb = NA_real_, process_peak_mb = peak_rss_mb(),
                                        model_size_mb = NA_real_, iterations = NA_integer_,
                                        converged = NA, threads = N_THREADS)
}

model_log <- rbindlist(log_rows, fill = TRUE)
fwrite(model_log, file.path(OUT_DIR, "model_log.csv"))
print(model_log[, .(model, model_label, n_obs, n_removed, elapsed_sec, r_max_mem_mb, process_peak_mb, converged)])

# Headline: border-exposure coefficients and net EU-internal effects, as % effects with 95% CIs.
say("Key effects (clustered SEs, t with clusters - 1 df; phi terms as % per +0.1 with 95% CI):")
print(key[, .(model = model_label, term = term_label, estimate = round(estimate, 3), se = round(std_error, 3),
              p = signif(p_cluster, 3), ci95 = sprintf("[%.3f, %.3f]", ci95_low, ci95_high),
              pct_per_0.1 = round(pct_per_0.1, 1),
              ci95_pct_per_0.1 = fifelse(is.na(pct_per_0.1), "",
                                         sprintf("[%.1f, %.1f]", ci95_pct_per_0.1_low, ci95_pct_per_0.1_high)))],
      nrows = 500)
if (!is.null(eq)) {
  say("Equivalence tests (one-sided, H0: beta >= benchmark); upper bound = smallest effect ruled out:")
  print(eq[, .(model = model_label, slope, estimate = round(estimate, 3),
               ub_pct_per_0.1 = round(upper_bound_pct_per_0.1, 1), benchmark,
               p = signif(p_one_sided, 3), reject = reject_at_alpha)], nrows = 500)
}
say(sprintf("Finished. Total time %.1f min; peak memory %.0f MB.",
            as.numeric(difftime(Sys.time(), t_start, units = "mins")), peak_rss_mb()))
