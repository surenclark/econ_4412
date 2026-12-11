# =============================================================================
# 04c_ri.R -- Randomization inference (RI) for the key coefficients.
#
# Why: about 63% of crossing facilities sit in five basins, so clustered
# standard errors rest on few effective clusters and can overstate
# significance. RI gives a p-value that does not depend on the number of
# clusters: re-assign crossing status at random many times, re-estimate the
# model each time, and ask how often a placebo assignment produces a
# coefficient at least as large (in absolute value) as the real one.
#
# Permutation scheme (stratified, facility level):
#   * The unit is the facility: every row of a facility gets the same draw.
#   * Each facility's "crossing package" moves as one block to another
#     facility: phi (and its robustness versions), cross, cross_50,
#     cross_country, gdp_gap_c, stringency_c. Internal
#     and eu_pair are then recomputed year by year from EU membership
#     (output/eu_membership.csv), so Croatia 2013 / UK 2020 stay correct.
#   * Packages are shuffled only WITHIN strata RI_STRATA (default: country x
#     distance-to-border bin). Within a country the home-country side of the
#     GDP gap and Internal is the same; within a distance bin placebo crossers
#     are as close to the border as real ones, so the placebo distribution
#     respects the design rather than comparing border plants with interior ones.
#   * Everything else (outcome, controls, fixed effects) is left as it is.
#
# Sample: EXCLUDE_KOSTOLAC=1 drops the two Kostolac plants; RI_SAMPLE=no_uwwtp
# also drops urban wastewater plants (models_spec.R). Output folder
# output/ri[_no_kostolac][_no_uwwtp]/.
#
# Run as a SLURM job array (04c_ri.sh): each task does RI_DRAWS_PER_TASK
# permutations with its own seed (RI_SEED + task id) and writes
#     output/ri/draws_task_<id>.csv   (one row per draw x model x term)
# Draws are appended as they finish, so a task that hits its time limit
# keeps the draws it completed. Combine with 04d_ri_pvalues.R.
#
# Requires: output/panel.csv and output/eu_membership.csv from step 2.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})

# ---------------------------------------------------------------------------
# Settings (environment variables override, so the .sh file can set them)
# ---------------------------------------------------------------------------
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = normalizePath(getwd()))
source(file.path(PROJECT_DIR, "code", "models_spec.R"))
PANEL_CSV <- file.path(PROJECT_DIR, "output", "panel.csv")
EU_CSV    <- file.path(PROJECT_DIR, "output", "eu_membership.csv")
# ri[_no_kostolac][_<RI_SAMPLE>]: EXCLUDE_KOSTOLAC=1 and RI_SAMPLE (models_spec.R) pick the sample.
RI_DIR    <- file.path(PROJECT_DIR, "output", paste0("ri", NOK_SUFFIX, RI_SUFFIX))

RI_MODELS         <- strsplit(Sys.getenv("RI_MODELS", "m2,m5,m7"), ",")[[1]]
RI_DRAWS_PER_TASK <- as.integer(Sys.getenv("RI_DRAWS_PER_TASK", "20"))
RI_SEED           <- 4412L
RI_STRATA         <- c("country", "dist_bin")
TASK_ID           <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
N_THREADS         <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

stopifnot(all(RI_MODELS %in% names(FORMULAS)))
dir.create(RI_DIR, showWarnings = FALSE, recursive = TRUE)
setFixest_nthreads(N_THREADS)
t_start <- Sys.time()
say <- function(...) cat(sprintf("[%7.0fs] ", as.numeric(difftime(Sys.time(), t_start, units = "secs"))),
                         ..., "\n", sep = "")

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
d <- fread(PANEL_CSV, select = PANEL_COLS, na.strings = c("", "NA"))
d <- drop_excluded(d, say = function(...) cat(..., "\n", sep = ""))   # only with EXCLUDE_KOSTOLAC=1
prep_panel(d)
if (!is.null(RI_SAMPLE_EXPR)) {                      # RI_SAMPLE, e.g. no_uwwtp
  n0 <- nrow(d)
  d <- d[eval(parse(text = RI_SAMPLE_EXPR))]
  say(sprintf("RI sample '%s' (%s): %s of %s rows kept", RI_SAMPLE, RI_SAMPLE_EXPR,
              format(nrow(d), big.mark = ","), format(n0, big.mark = ",")))
}
eu <- fread(EU_CSV, na.strings = c("", "NA"))
eu_key <- paste(eu$country, eu$year)
eu_home <- eu$eu[match(paste(d$country, d$year), eu_key)]
eu_home[is.na(eu_home)] <- 0L

# Facility-level crossing package (time-invariant by construction in step 2).
# Everything that describes the facility's foreign exposure moves together.
# (log N stays with the facility: it is its own exposed population, a control.)
PKG <- c("phi", paste0("phi", PHI_VARIANTS), "cross", "cross_50", "cross_country",
         "gdp_gap_c", "stringency_c")
fac <- unique(d[, c("facility_id", RI_STRATA, PKG), with = FALSE])
fac[, dist_bin := as.character(dist_bin)]
if (anyDuplicated(fac$facility_id)) stop("Crossing package varies within a facility; check panel.csv.")
row_fac <- match(d$facility_id, fac$facility_id)       # facility row for each panel row

# Write a package onto the panel rows and rebuild everything that depends on it.
apply_package <- function(pk) {
  i <- row_fac
  for (v in PKG) set(d, j = v, value = pk[[v]][i])
  eu_cc <- eu$eu[match(paste(d$cross_country, d$year), eu_key)]
  eu_cc[is.na(eu_cc)] <- 0L
  d[, eu_pair  := as.integer(!is.na(cross_country) & eu_home == 1L & eu_cc == 1L)]
  d[, internal := cross * eu_pair]
  make_interactions(d)
}

# Check: re-applying the REAL package must reproduce step 2's Internal and eu_pair.
orig_internal <- d$internal; orig_eu_pair <- d$eu_pair
apply_package(fac)
if (!identical(as.integer(d$internal), as.integer(orig_internal)) ||
    !identical(as.integer(d$eu_pair), as.integer(orig_eu_pair))) {
  stop("Recomputed Internal / eu_pair differ from panel.csv; check eu_membership.csv.")
}
n_strata_var <- fac[, .(v = uniqueN(phi > 0) > 1), by = RI_STRATA][, sum(v)]
say(sprintf("Task %d: %s rows, %s facilities (%s with phi > 0); %d strata with both exposed and unexposed facilities",
            TASK_ID, format(nrow(d), big.mark = ","), format(nrow(fac), big.mark = ","),
            format(sum(fac$phi > 0), big.mark = ","), n_strata_var))
say("Models: ", paste(RI_MODELS, collapse = ", "), "; draws in this task: ", RI_DRAWS_PER_TASK)

# Actual estimates on this sample (task 1 only, non-default samples): the main
# runs estimate on the full panel, so 04d needs these to compare against.
if (!is.null(RI_SAMPLE_EXPR) && TASK_ID == 1) {
  act <- rbindlist(lapply(RI_MODELS, function(nm) {
    m <- fepois(as.formula(FORMULAS[[nm]]), data = d, cluster = as.formula(paste0("~", CLUSTER_VAR)))
    G <- uniqueN(d[[CLUSTER_VAR]][obs(m)])
    k <- key_estimates(m, with_se = TRUE)
    k[, `:=`(model = nm, p_cluster = 2 * pt(-abs(estimate / std_error), G - 1), n_obs = nobs(m), n_clusters = G)]
  }))
  fwrite(act, file.path(RI_DIR, "actual_key_effects.csv"))
  say("Actual estimates on the RI sample written to ", file.path(RI_DIR, "actual_key_effects.csv"))
}

# ---------------------------------------------------------------------------
# Permutations
# ---------------------------------------------------------------------------
out_file <- file.path(RI_DIR, sprintf("draws_task_%03d.csv", TASK_ID))
if (file.exists(out_file)) file.remove(out_file)
set.seed(RI_SEED + TASK_ID)

for (r in seq_len(RI_DRAWS_PER_TASK)) {
  # Shuffle donors within strata: facility i receives the package of facility src.
  perm <- fac[, .(facility_id, src = facility_id[sample.int(.N)]), by = RI_STRATA]
  pk <- fac[match(perm$src, fac$facility_id), ..PKG]
  pk <- pk[match(fac$facility_id, perm$facility_id)]   # align to fac's row order
  apply_package(pk)

  res <- list()
  for (nm in RI_MODELS) {
    tm <- system.time(
      m <- tryCatch(fepois(as.formula(FORMULAS[[nm]]), data = d, vcov = "iid",
                           notes = FALSE, warn = FALSE),
                    error = function(e) NULL)
    )
    if (is.null(m)) next
    k <- key_estimates(m, with_se = FALSE)
    if (nrow(k)) res[[nm]] <- k[, .(task = TASK_ID, draw = r, model = nm, term, estimate,
                                    converged = isTRUE(m$convStatus), sec = unname(tm["elapsed"]))]
  }
  res <- rbindlist(res)
  if (nrow(res)) fwrite(res, out_file, append = file.exists(out_file))
  say(sprintf("draw %d/%d done", r, RI_DRAWS_PER_TASK))
}
say(sprintf("Task %d finished in %.1f min -> %s", TASK_ID,
            as.numeric(difftime(Sys.time(), t_start, units = "mins")), out_file))
