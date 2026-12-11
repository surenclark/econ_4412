# =============================================================================
# 04l_heterogeneity.R -- Where should free-riding be strongest? Three tests.
#
# H1  Persistent vs degradable pollutants, within facility.
#     Free-riding only pays for pollutants that actually reach the downstream
#     country. Pollutants are classified in code/pollutant_persistence.csv
#     (POLLUTANT_PERSISTENCE_FILE in models_spec.R); "ambiguous" ones are left
#     out. With pers = 1 for persistent pollutants:
#       H1a  y_thr ~ phi x pers + phi x EUpair x pers
#                    | facility^year + pollutant^year
#            Facility x year FE absorb everything about the facility-year
#            (phi itself, location, technology, enforcement, output); the
#            pollutant x year FE absorb pollutant scale. The coefficients say
#            whether high-phi facilities discharge RELATIVELY MORE of their
#            persistent pollutants (beta1 for non-EU downstream; beta1 + beta2
#            for EU downstream). Free-riding predicts > 0 for non-EU.
#       H1b  the same interactions added to model 2 (country x year FE, with
#            phi, phi x EUpair and the controls), for comparison: here phi is the
#            slope for degradable pollutants and phi + phi x pers the slope for
#            persistent ones.
# H2  Commission vs no commission (pooled).
#     com = commission_any (facility's own reach is covered by an international
#     river commission). Model 2 plus com, phi x com and phi x EUpair x com.
#     Reports the four slopes (non-EU / EU downstream, without / with a
#     commission) and the commission differences.
# H3  The four largest commissions (TOP_COMMISSIONS: Rhine ICPR, Danube ICPDR,
#     Elbe ICPE, Meuse IMC).
#     H3a  model 2 estimated separately on each commission's facilities;
#     H3b  one pooled model 2 with commission-specific slopes
#          phi x c_k and phi x EUpair x c_k for the four commissions (the
#          baseline phi, phi x EUpair are the slopes outside them), plus c_k.
#     Exposed facilities per commission and pair type are reported first: a
#     commission with few exposed non-EU-pair facilities cannot identify beta1.
#     H3c  randomization inference for H3a (commissions with exposed facilities
#          in both pair types): each commission subsample has only a handful of
#          basin clusters, so clustered p-values are unreliable. Facilities'
#          exposure (phi, downstream country) is reassigned at random within
#          country x distance-to-border strata among the commission's
#          facilities, EU-pair status recomputed by year, and model 2
#          re-estimated HET_RI_DRAWS times (models_spec.R; default 499).
#          p_RI = (1 + #{|b_placebo| >= |b|}) / (1 + draws), two-sided.
# H1c Industry-mix check for H1a: the same within-facility test with
#     activity x pollutant x year FE in place of pollutant x year, so each
#     facility's persistent/degradable mix is compared with the usual mix of
#     its own industry. If H1a's coefficient reflects sector composition (e.g.
#     exposed facilities concentrated in sectors whose discharges are mostly
#     degradable), it disappears here.
# H4  East vs west (as test 8 in 04g; EAST_COUNTRIES in models_spec.R, by
#     facility home country):
#     H4a  model 2 with phi x east and phi x EUpair x east (+ joint Wald test);
#     H4b  model 2 separately in each region, with an approximate z-test of the
#          difference (independent samples);
#     H4c  H1a (persistent - degradable, within facility-year) by region.
#
# All models: PPML (fepois), outcome releases / threshold, clustered by level-5
# basin; CIs and p-values use t with (clusters - 1) df, as fixest does.
# With HET_SAMPLE=no_uwwtp urban wastewater treatment plants (activity 5(f)) are
# dropped as well; output then goes to heterogeneity[_no_kostolac]_no_uwwtp/.
# With EXCLUDE_KOSTOLAC=1 the two Kostolac plants are dropped (models_spec.R)
# and output goes to heterogeneity_no_kostolac/. Note that Kostolac lies on the
# Danube (ICPDR), so the Danube results differ most between the two runs.
#
# Run through SLURM from the project folder (estimates regressions):
#     sbatch 04l_heterogeneity.sh                                   # full panel
#     sbatch --export=ALL,EXCLUDE_KOSTOLAC=1 04l_heterogeneity.sh   # without Kostolac
#
# Writes to output/regressions/heterogeneity[_no_kostolac]/:
#   h1_persistence.csv     H1a, H1b and H1c slopes and differences
#   h1_pollutant_counts.csv rows and facilities by persistence class
#   h2_commission.csv      H2 slopes and differences
#   h3_counts.csv          facilities / exposed facilities by commission and pair type
#   h3_commissions.csv     H3a (separate) and H3b (pooled) slopes per commission
#   h3_ri.csv              H3c randomization-inference p-values per commission
#   h4_east_west.csv       H4 slopes by region and differences
#   h4_counts.csv          facilities / exposed facilities by region and pair type
#   summary.txt            everything printed below
#   regressions.txt        full etable of every model
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = normalizePath(getwd()))
source(file.path(PROJECT_DIR, "code", "models_spec.R"))
PANEL_CSV <- file.path(PROJECT_DIR, "output", "panel.csv")
PERS_CSV  <- file.path(PROJECT_DIR, "code", POLLUTANT_PERSISTENCE_FILE)
OUT_DIR   <- file.path(PROJECT_DIR, "output", "regressions", paste0("heterogeneity", NOK_SUFFIX, HET_SUFFIX))
N_THREADS <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
setFixest_nthreads(N_THREADS)
options(width = 200)

LOG <- file.path(OUT_DIR, "summary.txt")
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
# Data
# ---------------------------------------------------------------------------
extra <- c("commission", "commission_any")
hdr <- names(fread(PANEL_CSV, nrows = 0))
if (length(setdiff(extra, hdr))) stop("panel.csv lacks ", paste(setdiff(extra, hdr), collapse = ", "),
                                      "; rerun 02_build_panel.py with the current code.")
d <- fread(PANEL_CSV, select = c(PANEL_COLS, extra), na.strings = c("", "NA"))
d <- drop_excluded(d, say = say)            # only with EXCLUDE_KOSTOLAC=1
prep_panel(d)
d <- d[!is.na(y_thr)]
if (!is.null(HET_SAMPLE_EXPR)) {             # HET_SAMPLE, e.g. no_uwwtp (models_spec.R)
  n0 <- nrow(d)
  d <- d[eval(parse(text = HET_SAMPLE_EXPR))]
  say(sprintf("Sample '%s' (%s): %s of %s rows kept", HET_SAMPLE, HET_SAMPLE_EXPR,
              format(nrow(d), big.mark = ","), format(n0, big.mark = ",")))
}
d[, exposed := phi > 0]
d[, com := as.integer(commission_any %in% 1)]
say(sprintf("Panel: %s rows, %s facilities (%s exposed)%s", format(nrow(d), big.mark = ","),
            format(uniqueN(d$facility_id), big.mark = ","), format(uniqueN(d[exposed == TRUE, facility_id]), big.mark = ","),
            paste0(if (EXCLUDE_KOSTOLAC) " -- WITHOUT the Kostolac plants" else "",
                   if (HET_SAMPLE != "all") paste0(" -- sample: ", HET_SAMPLE) else "")))

all_models <- list()
fit <- function(name, fml, data) {
  say("Estimating ", name, ": ", fml)
  m <- tryCatch(fepois(as.formula(fml), data = data, cluster = cl),
                error = function(e) { say("   failed: ", conditionMessage(e)); NULL })
  if (!is.null(m)) all_models[[name]] <<- m
  m
}
# Linear combinations of coefficients with t-based p-values and 95% CIs.
# `combos` is a named list: name -> character vector of coefficient names (summed).
lincombs <- function(m, combos, data, tags = list()) {
  if (is.null(m)) return(NULL)
  b <- coef(m); V <- vcov(m)
  G <- uniqueN(data[[CLUSTER_VAR]][obs(m)]); df <- G - 1
  out <- rbindlist(lapply(names(combos), function(nm) {
    tt <- combos[[nm]]
    if (!all(tt %in% names(b))) return(data.table(effect = nm, terms = paste(tt, collapse = " + "),
                                                  estimate = NA_real_, std_error = NA_real_))
    data.table(effect = nm, terms = paste(tt, collapse = " + "), estimate = sum(b[tt]),
               std_error = sqrt(sum(V[tt, tt])))
  }))
  tq <- qt(0.975, df)
  out[, `:=`(p = 2 * pt(-abs(estimate / std_error), df), ci95_low = estimate - tq * std_error,
             ci95_high = estimate + tq * std_error, pct_per_0.1 = 100 * (exp(0.1 * estimate) - 1),
             n_obs = nobs(m), n_clusters = G,
             n_exposed_fac = uniqueN(data$facility_id[obs(m)][data$exposed[obs(m)]]))]
  for (nm in names(tags)) out[, (nm) := tags[[nm]]]
  out
}
fmt_show <- function(x) x[, .(effect, estimate = round(estimate, 3), se = round(std_error, 3), p = signif(p, 3),
                              ci95 = sprintf("[%.3f, %.3f]", ci95_low, ci95_high),
                              pct_per_0.1 = round(pct_per_0.1, 1), n_obs, n_exposed_fac)]

# ===========================================================================
# H1 -- persistent vs degradable pollutants
# ===========================================================================
say("================ H1: persistent vs degradable pollutants ================")
pers <- fread(PERS_CSV)
d[, persistence := pers$persistence[match(pollutant, pers$PollutantCode)]]
unk <- d[is.na(persistence), unique(pollutant)]
if (length(unk)) say("Pollutants with no class in ", POLLUTANT_PERSISTENCE_FILE, " (left out): ", paste(unk, collapse = ", "))
cnt1 <- d[, .(rows = .N, facilities = uniqueN(facility_id), exposed_facilities = uniqueN(facility_id[exposed]),
              pollutants = uniqueN(pollutant)), by = .(persistence = fifelse(is.na(persistence), "unclassified", persistence))]
fwrite(cnt1, file.path(OUT_DIR, "h1_pollutant_counts.csv"))
show(cnt1)

d1 <- d[persistence %in% c("persistent", "degradable")]
d1[, pers := as.integer(persistence == "persistent")]
d1[, `:=`(phi_x_pers = phi * pers, phi_x_internal_x_pers = phi_x_internal * pers)]
say(sprintf("H1 sample: %s rows, %s facilities (%s exposed), %s persistent and %s degradable pollutant rows",
            format(nrow(d1), big.mark = ","), format(uniqueN(d1$facility_id), big.mark = ","),
            uniqueN(d1[exposed == TRUE, facility_id]), format(sum(d1$pers), big.mark = ","),
            format(sum(1 - d1$pers), big.mark = ",")))

m1a <- fit("H1a facility x year FE", "y_thr ~ phi_x_pers + phi_x_internal_x_pers | facility_id^year + pollutant^year", d1)
h1a <- lincombs(m1a, list(
  "persistent - degradable, non-EU downstream (beta1)" = "phi_x_pers",
  "persistent - degradable, EU minus non-EU (beta2)"   = "phi_x_internal_x_pers",
  "persistent - degradable, EU downstream (beta1 + beta2)" = c("phi_x_pers", "phi_x_internal_x_pers")),
  d1, list(test = "H1a", model = "facility x year + pollutant x year FE"))

f1b <- paste("y_thr ~ phi + phi_x_internal + phi_x_pers + phi_x_internal_x_pers +", ctrl, "+ log_N |", fe_cty)
m1b <- fit("H1b model 2 FE", f1b, d1)
h1b <- lincombs(m1b, list(
  "degradable, non-EU downstream"            = "phi",
  "persistent, non-EU downstream"            = c("phi", "phi_x_pers"),
  "persistent - degradable, non-EU downstream" = "phi_x_pers",
  "degradable, EU downstream"                = c("phi", "phi_x_internal"),
  "persistent, EU downstream"                = c("phi", "phi_x_internal", "phi_x_pers", "phi_x_internal_x_pers"),
  "persistent - degradable, EU downstream"   = c("phi_x_pers", "phi_x_internal_x_pers")),
  d1, list(test = "H1b", model = "model 2 FE (country x year)"))
m1c <- fit("H1c facility x year + activity x pollutant x year FE",
           "y_thr ~ phi_x_pers + phi_x_internal_x_pers | facility_id^year + activity^pollutant^year", d1)
h1c <- lincombs(m1c, list(
  "persistent - degradable, non-EU pair (beta1)" = "phi_x_pers",
  "persistent - degradable, EU minus non-EU (beta2)" = "phi_x_internal_x_pers",
  "persistent - degradable, EU pair (beta1 + beta2)" = c("phi_x_pers", "phi_x_internal_x_pers")),
  d1, list(test = "H1c", model = "facility x year + activity x pollutant x year FE"))
h1 <- rbindlist(list(h1a, h1b, h1c), fill = TRUE)
fwrite(h1, file.path(OUT_DIR, "h1_persistence.csv"))
say("H1a (within facility-year): extra slope of phi for persistent pollutants")
if (!is.null(h1a)) show(fmt_show(h1a))
say("H1b (model 2 FE): slopes of phi by pollutant class")
if (!is.null(h1b)) show(fmt_show(h1b))
say("H1c (industry-mix check): as H1a, with activity x pollutant x year FE")
if (!is.null(h1c)) show(fmt_show(h1c))

# ===========================================================================
# H2 -- commission vs no commission
# ===========================================================================
say("================ H2: commission vs no commission ================")
d[, `:=`(phi_x_com = phi * com, phi_x_internal_x_com = phi_x_internal * com)]
cnt2 <- d[, .(facilities = uniqueN(facility_id), exposed = uniqueN(facility_id[exposed]),
              exposed_non_eu_pair = uniqueN(facility_id[exposed & eu_pair == 0]),
              exposed_eu_pair = uniqueN(facility_id[exposed & eu_pair == 1])),
          by = .(commission = fifelse(com == 1, "commission reach", "no commission"))]
show(cnt2)
f2 <- paste("y_thr ~ phi + phi_x_internal + phi_x_com + phi_x_internal_x_com + com +", ctrl, "+ log_N |", fe_cty)
m2c <- fit("H2 commission interactions", f2, d)
h2 <- lincombs(m2c, list(
  "no commission, non-EU downstream"   = "phi",
  "commission, non-EU downstream"      = c("phi", "phi_x_com"),
  "commission - none, non-EU downstream" = "phi_x_com",
  "no commission, EU downstream"       = c("phi", "phi_x_internal"),
  "commission, EU downstream"          = c("phi", "phi_x_internal", "phi_x_com", "phi_x_internal_x_com"),
  "commission - none, EU downstream"   = c("phi_x_com", "phi_x_internal_x_com")),
  d, list(test = "H2", model = "model 2 + commission interactions"))
if (!is.null(h2)) { fwrite(h2, file.path(OUT_DIR, "h2_commission.csv")); show(fmt_show(h2)) }

# ===========================================================================
# H3 -- the four largest commissions
# ===========================================================================
say("================ H3: Rhine, Danube, Elbe, Meuse ================")
in_com <- function(field, abbr) vapply(strsplit(ifelse(is.na(field), "", field), ";", fixed = TRUE),
                                       function(x) abbr %in% x, logical(1))
fac <- unique(d[, .(facility_id, commission)])
for (k in names(TOP_COMMISSIONS)) {
  fac[, (paste0("c_", k)) := as.integer(in_com(commission, TOP_COMMISSIONS[[k]]))]
}
d <- merge(d, fac[, c("facility_id", paste0("c_", names(TOP_COMMISSIONS))), with = FALSE], by = "facility_id")
cnt3 <- rbindlist(lapply(names(TOP_COMMISSIONS), function(k) {
  s <- d[get(paste0("c_", k)) == 1]
  data.table(commission = k, abbrev = TOP_COMMISSIONS[[k]], facilities = uniqueN(s$facility_id),
             exposed = uniqueN(s[exposed == TRUE, facility_id]),
             exposed_non_eu_pair = uniqueN(s[exposed == TRUE & eu_pair == 0, facility_id]),
             exposed_eu_pair = uniqueN(s[exposed == TRUE & eu_pair == 1, facility_id]),
             countries = paste(sort(unique(s$country)), collapse = " "))
}))
fwrite(cnt3, file.path(OUT_DIR, "h3_counts.csv"))
say("Facilities on each commission's reaches (beta1 needs exposed non-EU-pair facilities):")
show(cnt3)

# H3a: model 2 on each commission's facilities.
h3a <- rbindlist(lapply(names(TOP_COMMISSIONS), function(k) {
  s <- d[get(paste0("c_", k)) == 1]
  m <- fit(paste0("H3a model 2, ", k, " only"), FORMULAS$m2, s)
  lincombs(m, list("non-EU downstream (beta1)" = "phi", "EU minus non-EU (beta2)" = "phi_x_internal",
                   "EU downstream (beta1 + beta2)" = c("phi", "phi_x_internal")),
           s, list(test = "H3a separate", commission = k))
}), fill = TRUE)

# H3b: pooled model with commission-specific slopes.
slope_terms <- character(0)
for (k in names(TOP_COMMISSIONS)) {
  ck <- paste0("c_", k)
  d[, (paste0("phi_x_", ck)) := phi * get(ck)]
  d[, (paste0("phi_x_internal_x_", ck)) := phi_x_internal * get(ck)]
  slope_terms <- c(slope_terms, ck, paste0("phi_x_", ck), paste0("phi_x_internal_x_", ck))
}
f3b <- paste("y_thr ~ phi + phi_x_internal +", paste(slope_terms, collapse = " + "), "+", ctrl, "+ log_N |", fe_cty)
m3b <- fit("H3b pooled, commission-specific slopes", f3b, d)
combos3 <- list("outside the four: non-EU downstream" = "phi",
                "outside the four: EU downstream" = c("phi", "phi_x_internal"))
for (k in names(TOP_COMMISSIONS)) {
  ck <- paste0("c_", k)
  combos3[[paste0(k, ": non-EU downstream")]] <- c("phi", paste0("phi_x_", ck))
  combos3[[paste0(k, ": EU downstream")]] <- c("phi", "phi_x_internal", paste0("phi_x_", ck), paste0("phi_x_internal_x_", ck))
  combos3[[paste0(k, " - outside: non-EU downstream")]] <- paste0("phi_x_", ck)
}
h3b <- lincombs(m3b, combos3, d, list(test = "H3b pooled"))
h3 <- rbindlist(list(h3a, h3b), fill = TRUE)
fwrite(h3, file.path(OUT_DIR, "h3_commissions.csv"))
say("H3a: model 2 within each commission (NA = not identified, e.g. no exposed non-EU-pair facilities)")
if (nrow(h3a)) show(cbind(h3a[, .(commission)], fmt_show(h3a)))
say("H3b: pooled model with commission-specific slopes")
if (!is.null(h3b)) show(fmt_show(h3b))
if (!is.null(m3b)) {
  w <- tryCatch(wald(m3b, keep = "^phi_x_c_|^phi_x_internal_x_c_", print = FALSE), error = function(e) NULL)
  if (!is.null(w)) say(sprintf("Joint test that the four commissions' slopes equal the outside slopes: F(%s, %s) = %.2f, p = %.3g",
                               w$df1, w$df2, w$stat, w$p))
}

# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# H3c -- randomization inference for the per-commission models
# ---------------------------------------------------------------------------
say("================ H3c: randomization inference per commission ================")
EU_CSV <- file.path(PROJECT_DIR, "output", "eu_membership.csv")
eu <- fread(EU_CSV, na.strings = c("", "NA"))
eu_key <- paste(eu$country, eu$year)
ri_strata <- c("country", "dist_bin")
key3 <- c(beta1 = "phi", beta2 = "phi_x_internal")
ri_one <- function(s, k, draws) {
  s <- copy(s)
  fac <- unique(s[, .(facility_id, country, dist_bin = as.character(dist_bin), phi, cross_country)])
  if (anyDuplicated(fac$facility_id)) { say("   ", k, ": exposure varies within facility; skipped"); return(NULL) }
  row_fac <- match(s$facility_id, fac$facility_id)
  eu_home <- eu$eu[match(paste(s$country, s$year), eu_key)]; eu_home[is.na(eu_home)] <- 0L
  est <- function(dd) {
    m <- tryCatch(fepois(as.formula(FORMULAS$m2), data = dd, vcov = "iid", notes = FALSE, warn = FALSE),
                  error = function(e) NULL)
    if (is.null(m)) return(c(beta1 = NA, beta2 = NA, net = NA))
    b <- coef(m)
    b1 <- if ("phi" %in% names(b)) b[["phi"]] else NA
    b2 <- if ("phi_x_internal" %in% names(b)) b[["phi_x_internal"]] else NA
    c(beta1 = b1, beta2 = b2, net = b1 + b2)
  }
  actual <- est(s)
  set.seed(4412L + match(k, names(TOP_COMMISSIONS)))
  plac <- matrix(NA_real_, draws, 3, dimnames = list(NULL, names(actual)))
  for (r in seq_len(draws)) {
    perm <- fac[, .(facility_id, src = facility_id[sample.int(.N)]), by = ri_strata]
    src <- perm$src[match(fac$facility_id, perm$facility_id)]
    pk <- fac[match(src, fac$facility_id), .(phi, cross_country)]
    s[, phi := pk$phi[row_fac]]
    s[, cross_country := pk$cross_country[row_fac]]
    eu_cc <- eu$eu[match(paste(s$cross_country, s$year), eu_key)]; eu_cc[is.na(eu_cc)] <- 0L
    s[, eu_pair := as.integer(!is.na(cross_country) & eu_home == 1L & eu_cc == 1L)]
    s[, phi_x_internal := phi * eu_pair]
    plac[r, ] <- est(s)
  }
  rbindlist(lapply(names(actual), function(j) {
    pl <- plac[, j]; pl <- pl[is.finite(pl)]
    data.table(commission = k, term = c(beta1 = "non-EU pair (beta1)", beta2 = "EU minus non-EU (beta2)",
                                        net = "EU pair (beta1 + beta2)")[[j]],
               estimate = actual[[j]], n_draws = length(pl),
               p_ri = if (is.finite(actual[[j]]) && length(pl)) (1 + sum(abs(pl) >= abs(actual[[j]]))) / (1 + length(pl)) else NA_real_,
               null_mean = if (length(pl)) mean(pl) else NA_real_, null_median = if (length(pl)) median(pl) else NA_real_)
  }))
}
h3c <- rbindlist(lapply(names(TOP_COMMISSIONS), function(k) {
  s <- d[get(paste0("c_", k)) == 1]
  n_ne <- uniqueN(s[exposed == TRUE & eu_pair == 0, facility_id])
  n_eu <- uniqueN(s[exposed == TRUE & eu_pair == 1, facility_id])
  if (n_ne == 0 || n_eu == 0) { say("   ", k, ": skipped (needs exposed facilities in both pair types)"); return(NULL) }
  say(sprintf("   %s: %d placebo draws (%d facilities, %d basins)", k, HET_RI_DRAWS, uniqueN(s$facility_id),
              uniqueN(s[[CLUSTER_VAR]])))
  r <- ri_one(s, k, HET_RI_DRAWS)
  if (!is.null(r)) {                         # add the clustered p-values from H3a
    cp <- h3a[commission == k, .(term = effect, p_cluster = p, n_clusters)]
    cp[, term := sub(" downstream", " pair", term)]
    r <- merge(r, cp, by = "term", all.x = TRUE, sort = FALSE)
  }
  r
}), fill = TRUE)
if (nrow(h3c)) {
  fwrite(h3c, file.path(OUT_DIR, "h3_ri.csv"))
  show(h3c[, .(commission, term, estimate = round(estimate, 3), p_cluster = signif(p_cluster, 3),
               p_ri = signif(p_ri, 3), n_draws, null_mean = round(null_mean, 3), n_clusters)])
}

# ===========================================================================
# H4 -- east vs west
# ===========================================================================
say("================ H4: east vs west ================")
d[, east := as.integer(country %in% EAST_COUNTRIES)]
cnt4 <- d[, .(facilities = uniqueN(facility_id), exposed = uniqueN(facility_id[exposed]),
              exposed_non_eu_pair = uniqueN(facility_id[exposed & eu_pair == 0]),
              exposed_eu_pair = uniqueN(facility_id[exposed & eu_pair == 1])),
          by = .(region = fifelse(east == 1, "east", "west"))]
fwrite(cnt4, file.path(OUT_DIR, "h4_counts.csv"))
show(cnt4)

# H4a: pooled with region interactions.
d[, `:=`(phi_x_east = phi * east, phi_x_internal_x_east = phi_x_internal * east)]
f4a <- paste("y_thr ~ phi + phi_x_internal + phi_x_east + phi_x_internal_x_east +", ctrl, "+ log_N |", fe_cty)
m4a <- fit("H4a model 2 with region interactions", f4a, d)
h4a <- lincombs(m4a, list(
  "west: non-EU pair"           = "phi",
  "west: EU pair"               = c("phi", "phi_x_internal"),
  "east: non-EU pair"           = c("phi", "phi_x_east"),
  "east: EU pair"               = c("phi", "phi_x_internal", "phi_x_east", "phi_x_internal_x_east"),
  "east - west: non-EU pair"    = "phi_x_east",
  "east - west: EU pair"        = c("phi_x_east", "phi_x_internal_x_east")),
  d, list(test = "H4a pooled with region interactions"))
if (!is.null(h4a)) show(fmt_show(h4a))
if (!is.null(m4a)) {
  w4 <- tryCatch(wald(m4a, keep = "_x_east$", print = FALSE), error = function(e) NULL)
  if (!is.null(w4)) say(sprintf("Joint test of no regional difference: F(%s, %s) = %.2f, p = %.3g", w4$df1, w4$df2, w4$stat, w4$p))
}

# H4b: each region separately.
h4b <- rbindlist(lapply(c("west", "east"), function(rg) {
  s <- d[east == as.integer(rg == "east")]
  m <- fit(paste0("H4b model 2, ", rg, " only"), FORMULAS$m2, s)
  lincombs(m, list("non-EU pair (beta1)" = "phi", "EU minus non-EU (beta2)" = "phi_x_internal",
                   "EU pair (beta1 + beta2)" = c("phi", "phi_x_internal")),
           s, list(test = "H4b separate", region = rg))
}), fill = TRUE)
if (nrow(h4b) && all(c("west", "east") %in% h4b$region)) {
  w <- h4b[region == "west", .(effect, ew = estimate, sw = std_error)]
  e <- h4b[region == "east", .(effect, ee = estimate, se_e = std_error)]
  dz <- merge(w, e, by = "effect")
  dz <- dz[, .(effect, estimate = ee - ew, std_error = sqrt(se_e^2 + sw^2))]
  dz[, `:=`(p = 2 * pnorm(-abs(estimate / std_error)), ci95_low = estimate - 1.96 * std_error,
            ci95_high = estimate + 1.96 * std_error, pct_per_0.1 = NA_real_,
            test = "H4b separate", region = "east - west (approx., independent samples)")]
  h4b <- rbind(h4b, dz, fill = TRUE)
}
if (nrow(h4b)) show(cbind(h4b[, .(region)], h4b[, .(effect, estimate = round(estimate, 3), se = round(std_error, 3),
                                                    p = signif(p, 3), n_obs, n_exposed_fac)]))

# H4c: within-facility persistence test by region.
d1[, east := as.integer(country %in% EAST_COUNTRIES)]
d1[, `:=`(phi_x_pers_x_east = phi_x_pers * east, phi_x_internal_x_pers_x_east = phi_x_internal_x_pers * east)]
m4c <- fit("H4c H1a by region",
           "y_thr ~ phi_x_pers + phi_x_internal_x_pers + phi_x_pers_x_east + phi_x_internal_x_pers_x_east | facility_id^year + pollutant^year", d1)
h4c <- lincombs(m4c, list(
  "west: persistent - degradable, non-EU pair" = "phi_x_pers",
  "west: persistent - degradable, EU pair"     = c("phi_x_pers", "phi_x_internal_x_pers"),
  "east: persistent - degradable, non-EU pair" = c("phi_x_pers", "phi_x_pers_x_east"),
  "east: persistent - degradable, EU pair"     = c("phi_x_pers", "phi_x_internal_x_pers", "phi_x_pers_x_east",
                                                   "phi_x_internal_x_pers_x_east"),
  "east - west: non-EU pair" = "phi_x_pers_x_east"),
  d1, list(test = "H4c persistence by region"))
if (!is.null(h4c)) show(fmt_show(h4c))
fwrite(rbindlist(list(h4a, h4b, h4c), fill = TRUE), file.path(OUT_DIR, "h4_east_west.csv"))

sink(file.path(OUT_DIR, "regressions.txt"))
print(etable(all_models, keep = c("%^phi", "%^com$", "%^c_", "log_N"), fitstat = ~ n + pr2))
sink()
say("Reading guide:")
say("  H1a > 0 for non-EU downstream: high-phi facilities discharge relatively more of the pollutants")
say("      that reach the neighbour -- the within-facility signature of free-riding.")
say("  H2 commission - none < 0: commissions dampen free-riding.")
say("  H3: commission-specific slopes; read with the exposed-facility counts in h3_counts.csv;")
say("      H3c gives randomization-inference p-values, which do not rely on the few basin clusters.")
say("  H1c: if H1a's coefficient survives activity x pollutant x year FE, it is not sector composition.")
say("  H4: free-riding confined to one region shows up as a significant east - west difference.")
say(sprintf("Finished in %.1f min. Results in %s", as.numeric(difftime(Sys.time(), t_start, units = "mins")), OUT_DIR))
