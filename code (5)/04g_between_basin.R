# =============================================================================
# 04g_between_basin.R -- Is the between-basin effect driven by a few basins,
# a few borders, or one region?
#
# Follows up test 3 of 04e_basin_diagnostics.R: the between-basin effect of
# phi (Mundlak model, 6.86***) is far larger than the within-basin effect
# (0.31, n.s.). Two tests of where it comes from:
#
# TEST 7  Leave-one-out.
#   7a  Leave one basin out: for every level-5 basin with at least one exposed
#       facility (phi > 0), drop the basin and re-estimate (i) the Mundlak
#       model of test 3 and (ii) model 2.
#   7b  Leave one border out: border pair = home country and first downstream
#       foreign country, unordered (e.g. "EE-RU" covers both directions). For
#       every pair with >= BORDER_MIN_EXPOSED exposed facilities, drop ALL
#       facilities on that pair (exposed or not) and re-estimate both models;
#       the smaller pairs are dropped together as one group.
#   Reading: if dropping one basin or border removes the between effect (or the
#   phi / phi x EU pattern of model 2), the result rests on that place, and
#   local confounders (a particular industrial cluster) become the likelier
#   explanation. If it survives every drop, it is a broad pattern.
#
# TEST 8  East vs west.
#   East = facility home country in EAST_COUNTRIES (models_spec.R: 2004/2007/
#   2013 accession states and non-EU countries east of them); west = the rest.
#   8a  Model 2 with phi, phi x EU pair, phi x east and phi x EU pair x east
#       (east itself is absorbed by country x year FE): formal test of whether
#       the non-EU effect and the EU difference differ between regions.
#   8b  Model 2 and the Mundlak model estimated separately in each region
#       (country x year FE nest within regions), with an approximate z-test of
#       the east - west difference in the between effect (treats the two
#       samples as independent; basins spanning both regions make this
#       approximate).
#   8c  Exposed facilities by region and pair type (how much identifying
#       variation each region has).
#   Reading: an effect only in the east points to eastern industrial clusters
#   or enforcement capacity; one present in the west too (Norway, Switzerland,
#   UK after 2020) makes basin-level free-riding more credible.
#
# Effects reported for every model:
#   phi             non-EU downstream (beta1)
#   phi_x_internal  EU - non-EU difference (beta2)
#   phi_net_EU      EU downstream (beta1 + beta2), SE from the full vcov
#   Mundlak: within (phi), between (phi + bar_phi), difference (bar_phi), and
#   the Wald test of within = between, exactly as in test 3.
#
# Run as a SLURM array (code/04g_between_basin.sh), from the project folder:
#     mkdir -p output/logs && sbatch code/04g_between_basin.sh
#   task 1          test 8 and the full-sample baseline
#   task 2          test 7b (borders)
#   tasks 3..N      test 7a (basins), basins split evenly across these tasks
# Then, on the login node, when all tasks have finished:
#     Rscript code/04h_between_basin_summary.R
# Run without SLURM (no array), it does all parts in one go (slow).
#
# Writes to output/regressions/between_basin/:
#   baseline.csv                 model 2 and Mundlak on the full sample
#   test7_loo_border.csv         one row per dropped border x model x effect
#   test7_loo_basin_part<k>.csv  one file per basin task (combined by 04h)
#   test7_basins.csv             the exposed basins: facilities, countries, borders
#   test8_east_west.csv          8a and 8b effects
#   test8_counts.csv             8c
#   log_task<k>.txt              what each task printed
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = normalizePath(getwd()))
source(file.path(PROJECT_DIR, "code", "models_spec.R"))
# EAST_COUNTRIES and BORDER_MIN_EXPOSED are set in models_spec.R (added with this script).
if (!exists("EAST_COUNTRIES") || !exists("BORDER_MIN_EXPOSED"))
  stop("code/models_spec.R is an older version without EAST_COUNTRIES / BORDER_MIN_EXPOSED. ",
       "Replace it with the version delivered together with 04g_between_basin.R.")
PANEL_CSV <- file.path(PROJECT_DIR, "output", "panel.csv")
OUT_DIR   <- file.path(PROJECT_DIR, "output", "regressions", paste0("between_basin", NOK_SUFFIX))
N_THREADS <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
setFixest_nthreads(N_THREADS)
options(width = 200)

# Which part this task runs.
TASK   <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "0"))
NTASKS <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT", unset = "0"))
if (TASK > 0 && NTASKS == 0) {   # older SLURM: no TASK_COUNT, derive it from MIN / MAX
  NTASKS <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_MAX", "0")) - as.integer(Sys.getenv("SLURM_ARRAY_TASK_MIN", "1")) + 1L
}
if (TASK > 0 && NTASKS < 3) stop("Run 04g as an array of at least 3 tasks (see 04g_between_basin.sh).")
IN_ARRAY <- TASK > 0 && NTASKS >= 3
RUN_BASELINE_T8 <- !IN_ARRAY || TASK == 1
RUN_BORDERS     <- !IN_ARRAY || TASK == 2
RUN_BASINS      <- !IN_ARRAY || TASK >= 3
N_BASIN_TASKS   <- if (IN_ARRAY) NTASKS - 2 else 1
BASIN_PART      <- if (IN_ARRAY) TASK - 2 else 1

LOG <- file.path(OUT_DIR, sprintf("log_task%d.txt", TASK))
if (file.exists(LOG)) file.remove(LOG)
t_start <- Sys.time()
say <- function(...) {
  msg <- paste0(sprintf("[%6.0fs] ", as.numeric(difftime(Sys.time(), t_start, units = "secs"))), ...)
  cat(msg, "\n", sep = ""); cat(msg, "\n", sep = "", file = LOG, append = TRUE)
}
show <- function(x) {
  out <- capture.output(print(x, row.names = FALSE, nrows = 500))
  cat(out, sep = "\n"); cat(out, sep = "\n", file = LOG, append = TRUE)
}
cl <- as.formula(paste0("~", CLUSTER_VAR))

# ---------------------------------------------------------------------------
# Data: the model-2 estimation data (rows with a water threshold)
# ---------------------------------------------------------------------------
d <- fread(PANEL_CSV, select = PANEL_COLS, na.strings = c("", "NA"))
d <- drop_excluded(d, say = say)            # only with EXCLUDE_KOSTOLAC=1 (models_spec.R)
prep_panel(d)
d <- d[!is.na(y_thr)]
d[, exposed := phi > 0]
d[, east := country %in% EAST_COUNTRIES]
# Unordered border pair with the first downstream foreign country.
d[, border := fifelse(is.na(cross_country), NA_character_,
                      paste(pmin(country, cross_country), pmax(country, cross_country), sep = "-"))]
say(sprintf("Task %d: panel %s rows, %s facilities (%s exposed), %s basins",
            TASK, format(nrow(d), big.mark = ","), format(uniqueN(d$facility_id), big.mark = ","),
            format(uniqueN(d[exposed == TRUE, facility_id]), big.mark = ","), uniqueN(d$basin_l5)))

KEY_TERMS <- c("phi", "phi_x_internal", "phi_net_EU")
add_p <- function(k) {
  k[, `:=`(p = 2 * pnorm(-abs(estimate / std_error)), pct_per_0.1 = 100 * (exp(0.1 * estimate) - 1))]
  k
}

# Model 2: key effects (phi, phi x EU, net EU), or NULL if the fit fails.
fit_m2 <- function(dd) {
  m <- tryCatch(fepois(as.formula(FORMULAS$m2), data = dd, cluster = cl), error = function(e) NULL)
  if (is.null(m) || !all(c("phi", "phi_x_internal") %in% names(coef(m)))) return(NULL)
  k <- key_estimates(m)[term %in% KEY_TERMS]
  add_p(k[, `:=`(model = "m2", effect = "pooled", n_obs = nobs(m),
                 n_exposed_fac = uniqueN(dd$facility_id[obs(m)][dd$exposed[obs(m)]]))])
}

# Mundlak model of test 3 (04e), on any subsample: model 2 + basin means of
# every regressor, means recomputed on the subsample. Returns within, between
# and difference effects plus the Wald test, or NULL if the basin means of phi
# drop out (e.g. no variation left).
RHS_MUNDLAK <- ~ phi + phi_x_internal + dist_bin + log_Q + order_bin + sea_25 + log_N
fit_mundlak <- function(dd) {
  dd <- copy(dd)
  X <- model.matrix(RHS_MUNDLAK, data = model.frame(RHS_MUNDLAK, data = dd, na.action = na.pass))[, -1, drop = FALSE]
  colnames(X) <- make.names(colnames(X))
  X <- X[, colSums(abs(X), na.rm = TRUE) > 0, drop = FALSE]     # drop bins absent from the subsample
  xn <- colnames(X); bn <- paste0("bar_", xn)
  dd[, (xn) := as.data.table(X)]
  dd[, (bn) := lapply(.SD, mean, na.rm = TRUE), by = basin_l5, .SDcols = xn]
  f <- paste("y_thr ~", paste(c(xn, bn), collapse = " + "), "|", fe_cty)
  m <- tryCatch(fepois(as.formula(f), data = dd, cluster = cl), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  b <- coef(m); V <- vcov(m)
  need <- c("phi", "phi_x_internal", "bar_phi", "bar_phi_x_internal")
  if (!all(need %in% names(b))) return(NULL)
  lin <- function(terms) c(sum(b[terms]), sqrt(sum(V[terms, terms])))
  r <- rbind(
    c("within",  "phi",            lin("phi")),
    c("within",  "phi_x_internal", lin("phi_x_internal")),
    c("within",  "phi_net_EU",     lin(c("phi", "phi_x_internal"))),
    c("between", "phi",            lin(c("phi", "bar_phi"))),
    c("between", "phi_x_internal", lin(c("phi_x_internal", "bar_phi_x_internal"))),
    c("between", "phi_net_EU",     lin(need)),
    c("difference (between - within)", "phi",            lin("bar_phi")),
    c("difference (between - within)", "phi_x_internal", lin("bar_phi_x_internal")))
  w <- wald(m, keep = "^bar_phi", print = FALSE)
  out <- data.table(model = "mundlak", effect = r[, 1], term = r[, 2],
                    estimate = as.numeric(r[, 3]), std_error = as.numeric(r[, 4]),
                    n_obs = nobs(m), n_exposed_fac = uniqueN(dd$facility_id[obs(m)][dd$exposed[obs(m)]]),
                    wald_p = w$p)
  add_p(out)
}

# Both models on one subsample, tagged with what was dropped. Always returns
# the same columns (in the same order), so results can be appended to one CSV.
RES_COLS <- c("model", "effect", "term", "estimate", "std_error", "p", "pct_per_0.1",
              "n_obs", "n_exposed_fac", "wald_p")
fit_both <- function(dd, tags) {
  res <- rbindlist(list(fit_m2(dd), fit_mundlak(dd)), fill = TRUE)
  if (!nrow(res)) return(NULL)
  for (v in setdiff(RES_COLS, names(res))) res[, (v) := NA_real_]
  res <- res[, ..RES_COLS]
  for (nm in names(tags)) res[, (nm) := tags[[nm]]]
  res
}
brief <- function(res) {                    # one line per fit for the log
  if (is.null(res)) return("failed")
  g <- function(mo, ef, te) { r <- res[model == mo & effect == ef & term == te]
    if (!nrow(r)) "NA" else sprintf("%.2f (%.2f)", r$estimate, r$std_error) }
  sprintf("m2 phi %s, phi x EU %s | between phi %s, within phi %s",
          g("m2", "pooled", "phi"), g("m2", "pooled", "phi_x_internal"),
          g("mundlak", "between", "phi"), g("mundlak", "within", "phi"))
}

# ===========================================================================
# Baseline and TEST 8 (task 1)
# ===========================================================================
if (RUN_BASELINE_T8) {
  say("================ Baseline: full sample ================")
  base <- fit_both(d, list(sample = "full sample"))
  fwrite(base, file.path(OUT_DIR, "baseline.csv"))
  show(base[, .(model, effect, term, estimate = round(estimate, 3), se = round(std_error, 3),
                p = signif(p, 3), n_obs)])

  say("================ TEST 8: east vs west ================")
  # 8c. Identifying variation by region.
  fac <- d[, .(east = east[1], exposed = exposed[1], ever_eu_pair = max(eu_pair), border = border[1]),
           by = facility_id]
  cnt <- fac[, .(facilities = .N, exposed = sum(exposed),
                 exposed_eu_pair = sum(exposed & ever_eu_pair == 1),
                 exposed_non_eu_pair = sum(exposed & ever_eu_pair == 0)),
             by = .(region = fifelse(east, "east", "west"))]
  top_borders <- fac[exposed == TRUE, .N, by = .(region = fifelse(east, "east", "west"), border)][
    order(region, -N)][, .(top_borders = paste(head(sprintf("%s (%d)", border, N), 6), collapse = ", ")), by = region]
  cnt <- merge(cnt, top_borders, by = "region", all.x = TRUE)
  fwrite(cnt, file.path(OUT_DIR, "test8_counts.csv"))
  say("8c. Facilities by region (exposed = phi > 0; pair type ever during the panel):")
  show(cnt)

  # 8a. Pooled model with region interactions.
  d[, `:=`(phi_x_east = phi * east, phi_x_internal_x_east = phi_x_internal * east)]
  f8a <- paste("y_thr ~ phi + phi_x_internal + phi_x_east + phi_x_internal_x_east +", ctrl, "+ log_N |", fe_cty)
  m8a <- fepois(as.formula(f8a), data = d, cluster = cl)
  b <- coef(m8a); V <- vcov(m8a)
  lin <- function(terms) c(sum(b[terms]), sqrt(sum(V[terms, terms])))
  r <- rbind(
    c("west", "phi",            lin("phi")),
    c("west", "phi_x_internal", lin("phi_x_internal")),
    c("west", "phi_net_EU",     lin(c("phi", "phi_x_internal"))),
    c("east", "phi",            lin(c("phi", "phi_x_east"))),
    c("east", "phi_x_internal", lin(c("phi_x_internal", "phi_x_internal_x_east"))),
    c("east", "phi_net_EU",     lin(c("phi", "phi_x_internal", "phi_x_east", "phi_x_internal_x_east"))),
    c("east - west", "phi",            lin("phi_x_east")),
    c("east - west", "phi_x_internal", lin("phi_x_internal_x_east")))
  t8a <- add_p(data.table(part = "8a pooled with region interactions", model = "m2", region = r[, 1],
                          effect = "pooled", term = r[, 2], estimate = as.numeric(r[, 3]),
                          std_error = as.numeric(r[, 4]), n_obs = nobs(m8a)))
  w8 <- wald(m8a, keep = "_x_east$", print = FALSE)
  t8a <- rbind(t8a, data.table(part = "8a pooled with region interactions", model = "m2", region = "east - west",
                               effect = "Wald test: no regional difference (phi_x_east = phi_x_internal_x_east = 0)",
                               term = sprintf("F(%s, %s)", w8$df1, w8$df2), estimate = w8$stat, p = w8$p), fill = TRUE)
  say("8a. Model 2 with region interactions:")
  show(t8a[, .(region, effect, term, estimate = round(estimate, 3), se = round(std_error, 3), p = signif(p, 3))])

  # 8b. Each region separately.
  t8b <- list()
  for (rg in c("west", "east")) {
    say("8b. Estimating model 2 and Mundlak, ", rg, " only")
    res <- fit_both(d[east == (rg == "east")], list(region = rg))
    if (is.null(res)) { say("   ", rg, ": no estimate (too little variation)"); next }
    say("   ", rg, ": ", brief(res))
    t8b[[rg]] <- res
  }
  t8b <- rbindlist(t8b, fill = TRUE)
  t8b[, part := "8b separate regions"]
  # Approximate z-test of east - west for each effect (independent samples).
  if (all(c("east", "west") %in% t8b$region)) {
    w <- t8b[region == "west", .(model, effect, term, est_w = estimate, se_w = std_error)]
    e <- t8b[region == "east", .(model, effect, term, est_e = estimate, se_e = std_error)]
    dz <- merge(w, e, by = c("model", "effect", "term"))
    dz <- add_p(dz[, .(part = "8b separate regions", model, region = "east - west (approx., independent samples)",
                       effect, term, estimate = est_e - est_w, std_error = sqrt(se_e^2 + se_w^2))])
    t8b <- rbind(t8b, dz, fill = TRUE)
  }
  t8 <- rbind(t8a, t8b, fill = TRUE)
  setcolorder(t8, c("part", "region", "model", "effect", "term"))
  fwrite(t8, file.path(OUT_DIR, "test8_east_west.csv"))
  say("8b. Effects by region (model 2 pooled; Mundlak within / between):")
  show(t8b[, .(region, model, effect, term, estimate = round(estimate, 3), se = round(std_error, 3),
               p = signif(p, 3), n_obs, n_exposed_fac)])
}

# ===========================================================================
# TEST 7b: leave one border out (task 2)
# ===========================================================================
if (RUN_BORDERS) {
  say("================ TEST 7b: leave one border out ================")
  fac <- d[!is.na(border), .(exposed = exposed[1], ever_eu_pair = max(eu_pair), border = border[1]), by = facility_id]
  bt <- fac[, .(facilities = .N, exposed = sum(exposed), exposed_non_eu_pair = sum(exposed & ever_eu_pair == 0)),
            by = border][exposed > 0][order(-exposed)]
  big <- bt[exposed >= BORDER_MIN_EXPOSED, border]
  small <- bt[exposed < BORDER_MIN_EXPOSED, border]
  say(sprintf("%d border pairs with exposed facilities: %d dropped one at a time (>= %d exposed), %d together",
              nrow(bt), length(big), BORDER_MIN_EXPOSED, length(small)))
  show(bt)
  groups <- c(setNames(as.list(big), big),
              if (length(small)) list(`all smaller borders` = small))
  t7b <- list()
  for (g in names(groups)) {
    drop_ids <- unique(d[border %in% groups[[g]], facility_id])
    say(sprintf("Dropping %s (%d facilities)", g, length(drop_ids)))
    res <- fit_both(d[!facility_id %in% drop_ids],
                    list(dropped = g, dropped_borders = paste(groups[[g]], collapse = " "),
                         facilities_dropped = length(drop_ids),
                         exposed_dropped = bt[border %in% groups[[g]], sum(exposed)],
                         exposed_non_eu_dropped = bt[border %in% groups[[g]], sum(exposed_non_eu_pair)]))
    say("   ", brief(res))
    if (!is.null(res)) t7b[[g]] <- res
  }
  t7b <- rbindlist(t7b, fill = TRUE)
  fwrite(t7b, file.path(OUT_DIR, "test7_loo_border.csv"))
}

# ===========================================================================
# TEST 7a: leave one basin out (tasks 3..N, basins split across tasks)
# ===========================================================================
if (RUN_BASINS) {
  say("================ TEST 7a: leave one basin out ================")
  fac <- d[, .(basin_l5 = basin_l5[1], country = country[1], exposed = exposed[1],
               ever_eu_pair = max(eu_pair), border = border[1]), by = facility_id]
  basins <- fac[, .(facilities = .N, exposed = sum(exposed),
                    exposed_non_eu_pair = sum(exposed & ever_eu_pair == 0),
                    countries = paste(sort(unique(country)), collapse = " "),
                    borders = paste(sort(unique(na.omit(border[exposed]))), collapse = " ")),
                by = basin_l5][exposed > 0][order(-exposed)]
  if (BASIN_PART == 1) fwrite(basins, file.path(OUT_DIR, "test7_basins.csv"))
  mine <- basins[seq(BASIN_PART, nrow(basins), by = N_BASIN_TASKS)]
  say(sprintf("%d basins with exposed facilities; this task (part %d of %d) drops %d of them",
              nrow(basins), BASIN_PART, N_BASIN_TASKS, nrow(mine)))
  out_file <- file.path(OUT_DIR, sprintf("test7_loo_basin_part%02d.csv", BASIN_PART))
  if (file.exists(out_file)) file.remove(out_file)
  for (i in seq_len(nrow(mine))) {
    bsn <- mine$basin_l5[i]
    res <- fit_both(d[basin_l5 != bsn],
                    list(dropped_basin = bsn, basin_facilities = mine$facilities[i],
                         basin_exposed = mine$exposed[i], basin_exposed_non_eu = mine$exposed_non_eu_pair[i],
                         basin_countries = mine$countries[i], basin_borders = mine$borders[i]))
    say(sprintf("Basin %s (%d exposed, %s): %s", bsn, mine$exposed[i], mine$borders[i], brief(res)))
    # Append as we go, so a task that times out keeps what it finished.
    if (!is.null(res)) fwrite(res, out_file, append = file.exists(out_file))
  }
}

say(sprintf("Task %d finished in %.1f min.", TASK, as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
