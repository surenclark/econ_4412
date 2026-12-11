# =============================================================================
# 04e_basin_diagnostics.R -- Why do basin fixed effects remove the phi result?
#
# Needs a panel.csv built by the current 02_build_panel.py (with the basin_*
# characteristics columns) for test 6.
#
# Model 2 (country x year FE) shows phi > 0 and phi x EUpair < 0; adding basin x
# year FE (model 3) weakens it and adding both (model 7) reverses it. Three
# explanations, which these tests separate:
#   (A) too little variation within basins (the effect may be real, the
#       within-basin design cannot see it);
#   (B) basin-level confounding (exposed facilities sit in basins that differ
#       in other ways; the cross-basin effect is not free-riding);
#   (C) basin x year FE so demanding that little meaningful variation is left.
#
# TEST 1  Where is the variation? (descriptive)
#   1a  share of phi's variance between vs within basins (facility level, and
#       panel-row level, which is how the regression weights it)
#   1b  basins with both exposed (phi > 0) and unexposed facilities ("mixed"),
#       and how many exposed facilities sit in them; the same for basin x
#       country cells (what model 7 compares within)
#   1c  share of phi's variance left after each model's fixed effects
#   1d  exposed facilities actually used by models 2, 3 and 7 (fepois drops
#       fixed-effect groups whose outcome is always zero)
# TEST 2  Same sample, different comparison.
#   Models 2, 3 and 7 on (i) the full panel, (ii) facilities in mixed basins
#   only, (iii) facilities in non-mixed basins only (model 2 only: the others
#   have no within-basin variation there).
#   Reading: if model 2 on the mixed-basin sample already loses the effect,
#   model 2's result came from basins with no internal comparison
#   (composition). If model 2 keeps the effect on that sample and only basin
#   FE remove it, the basin FE are removing a basin-level confounder (B).
# TEST 3  Within- vs between-basin effects (correlated random effects / Mundlak).
#   Model 2 plus the basin means of every regressor (phi, phi x EUpair and the
#   controls). The phi coefficients are then the WITHIN-basin effects; within +
#   basin-mean coefficient = the BETWEEN-basin effects. A joint Wald test that
#   the basin-mean coefficients of phi and phi x EUpair are zero tests
#   "within = between". Comparator: model 2 + time-invariant basin FE, whose phi
#   coefficients the within effects should resemble.
#   Reading: a significant test is formal evidence for (B); large but
#   insignificant differences mean (A) and (B) cannot be told apart.
# TEST 6  What explains the between-basin effect? (basin characteristics)
#   The test-3 model plus basin-level characteristics built by 02
#   (output/basin_characteristics.csv), in groups:
#     commission     share of the basin's river length covered by an
#                    international river commission (river_commissions.csv)
#     international  basin spans two countries; share of its river length in
#                    international river systems
#     economy        log GDP per capita (population-weighted over the countries
#                    the basin spans); log population density
#     industry       sector shares of the basin's facilities (reference: other
#                    and unknown); log facility density
#   each group alone and all together, on one common sample (basins with every
#   characteristic available). Because the characteristics are constant within
#   a basin they can only explain between-basin differences: the within
#   effects should not move.
#   Reading: if the between effect of phi (and the between - within gap)
#   survives the characteristics, basin-level free-riding becomes more
#   plausible; if they absorb it, the between effect is confounding, and the
#   group that absorbs it says by what.
#
# Numbering in the write-up robustness table (CHECKS in models_spec.R):
#   test 1 = R17, test 2 = R18, test 3 = R19, test 6 = R20. Every CSV below has
#   check_id and check_description columns; section headers carry the number.
#
# Run through SLURM (it estimates regressions), from the project folder:
#   mkdir -p output/logs
#   sbatch --job-name=4412_basin --cpus-per-task=8 --mem=32G --time=03:00:00 \
#          --output=output/logs/basin_diag_%j.out --error=output/logs/basin_diag_%j.err \
#          --wrap "module purge; module load R; Rscript code/04e_basin_diagnostics.R"
# (add --partition=... as in 04_regressions.sh if your cluster needs it)
#
# Writes to output/regressions/basin_diagnostics/:
#   diagnostics.txt          everything printed below, in one place
#   test1_variance.csv       1a and 1c
#   test1_basins.csv         one row per basin: facilities, exposed, mixed, rows
#   test1_summary.csv        1b and 1d counts
#   test2_samples.csv        key estimates by model and sample
#   test3_mundlak.csv        within / between effects, Wald test
#   test6_basin_controls.csv between effects with and without basin characteristics
#   regressions.txt          full etable of every regression estimated here
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = normalizePath(getwd()))
source(file.path(PROJECT_DIR, "code", "models_spec.R"))
PANEL_CSV <- file.path(PROJECT_DIR, "output", "panel.csv")
OUT_DIR   <- file.path(PROJECT_DIR, "output", "regressions", paste0("basin_diagnostics", NOK_SUFFIX))
N_THREADS <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
setFixest_nthreads(N_THREADS)

LOG <- file.path(OUT_DIR, "diagnostics.txt")
if (file.exists(LOG)) file.remove(LOG)
t_start <- Sys.time()
say <- function(...) {
  msg <- paste0(sprintf("[%6.0fs] ", as.numeric(difftime(Sys.time(), t_start, units = "secs"))), ...)
  cat(msg, "\n", sep = ""); cat(msg, "\n", sep = "", file = LOG, append = TRUE)
}
show <- function(x) {                       # print a table to screen and log
  out <- capture.output(print(x, row.names = FALSE, nrows = 500))
  cat(out, sep = "\n"); cat(out, sep = "\n", file = LOG, append = TRUE)
}
cl <- as.formula(paste0("~", CLUSTER_VAR))
options(width = 200)                        # keep printed tables on one line
# Add the write-up check number and description as the first two columns.
tag_check <- function(dt, key) {
  dt <- as.data.table(dt)
  dt[, `:=`(check_id = check_id(key), check_description = label_of(key, long = TRUE))]
  setcolorder(dt, c("check_id", "check_description"))
  dt
}

# ---------------------------------------------------------------------------
# Data: the model-2 estimation data (rows with a water threshold)
# ---------------------------------------------------------------------------
# Basin characteristics for test 6, in groups (columns built by 02).
SECTORS_IN <- c("energy", "metals", "minerals", "chemicals", "waste_water", "paper_wood",
                "livestock_aquaculture", "food")          # reference: other + unknown
BASIN_GROUPS <- list(
  commission    = "basin_commission_share",
  international = c("basin_international", "basin_intl_system_share"),
  economy       = c("basin_log_gdp", "basin_log_pop_density"),
  industry      = c(paste0("basin_share_", SECTORS_IN), "basin_log_fac_density")
)
BASIN_COLS <- unique(unlist(BASIN_GROUPS))
hdr <- names(fread(PANEL_CSV, nrows = 0))
if (length(setdiff(BASIN_COLS, hdr))) {
  stop("panel.csv has no basin characteristics (", paste(setdiff(BASIN_COLS, hdr), collapse = ", "),
       "). Rerun python code/02_build_panel.py with the current code.")
}
d <- fread(PANEL_CSV, select = c(PANEL_COLS, BASIN_COLS), na.strings = c("", "NA"))
d <- drop_excluded(d, say = say)            # only with EXCLUDE_KOSTOLAC=1 (models_spec.R)
prep_panel(d)
d <- d[!is.na(y_thr)]
d[, exposed := phi > 0]
say(sprintf("Panel: %s rows, %s facilities (%s with phi > 0), %s level-5 basins",
            format(nrow(d), big.mark = ","), format(uniqueN(d$facility_id), big.mark = ","),
            format(uniqueN(d[exposed == TRUE, facility_id]), big.mark = ","),
            format(uniqueN(d$basin_l5), big.mark = ",")))

all_models <- list()
fit <- function(name, fml, data) {
  say("Estimating ", name)
  m <- fepois(as.formula(fml), data = data, cluster = cl)
  all_models[[name]] <<- m
  m
}

# ===========================================================================
# TEST 1 -- where is the variation?
# ===========================================================================
say("================ TEST 1 ", label_of("test1_variation", long = TRUE), " ================")

# 1a. Between / within decomposition of phi.
fac <- d[, .(basin_l5 = basin_l5[1], country = country[1], phi = phi[1],
             exposed = exposed[1], ever_eu_pair = max(eu_pair), rows = .N), by = facility_id]
decomp <- function(x, g, w = NULL) {
  if (is.null(w)) w <- rep(1, length(x))
  m_all <- weighted.mean(x, w)
  m_g <- ave(x * w, g, FUN = sum) / ave(w, g, FUN = sum)
  tot <- sum(w * (x - m_all)^2)
  c(total_var = tot / sum(w), between_share = sum(w * (m_g - m_all)^2) / tot,
    within_share = sum(w * (x - m_g)^2) / tot)
}
var_tab <- rbind(
  data.table(level = "facilities (unweighted)", groups = "basin",
             t(decomp(fac$phi, fac$basin_l5))),
  data.table(level = "facilities (unweighted)", groups = "basin x country",
             t(decomp(fac$phi, paste(fac$basin_l5, fac$country)))),
  data.table(level = "panel rows (as in the regression)", groups = "basin",
             t(decomp(d$phi, d$basin_l5))),
  data.table(level = "panel rows (as in the regression)", groups = "basin x country",
             t(decomp(d$phi, paste(d$basin_l5, d$country))))
)
say("1a. Variance of phi: share between groups vs within groups")
show(var_tab[, .(level, groups, total_var = signif(total_var, 3),
                 between_share = round(between_share, 3), within_share = round(within_share, 3))])

# 1b. Mixed basins (both exposed and unexposed facilities).
bas <- fac[, .(facilities = .N, exposed = sum(exposed), exposed_eu = sum(exposed & ever_eu_pair == 1),
               exposed_noneu = sum(exposed & ever_eu_pair == 0), rows = sum(rows),
               countries = uniqueN(country)), by = basin_l5]
bas[, mixed := exposed > 0 & exposed < facilities]
bas[, type := fifelse(exposed == 0, "no exposed facilities",
              fifelse(mixed, "mixed (exposed and unexposed)", "all facilities exposed"))]
setorder(bas, -exposed)
fwrite(tag_check(copy(bas), "test1_variation"), file.path(OUT_DIR, "test1_basins.csv"))
cells <- fac[, .(n = .N, ex = sum(exposed)), by = .(basin_l5, country)][, mixed := ex > 0 & ex < n]
mixed_ex <- bas[mixed == TRUE]
top5_share <- if (nrow(mixed_ex)) sum(head(sort(mixed_ex$exposed, decreasing = TRUE), 5)) / sum(mixed_ex$exposed) else NA
summ <- data.table(
  item = c("basins", "basins with any exposed facility", "mixed basins",
           "exposed facilities", "exposed facilities in mixed basins",
           "exposed facilities in all-exposed basins",
           "exposed facilities (EU pair) in mixed basins", "exposed facilities (non-EU pair) in mixed basins",
           "share of mixed-basin exposed facilities in the top 5 mixed basins",
           "basin x country cells with exposed facilities", "mixed basin x country cells",
           "exposed facilities in mixed basin x country cells"),
  value = c(nrow(bas), sum(bas$exposed > 0), sum(bas$mixed),
            sum(bas$exposed), sum(mixed_ex$exposed), sum(bas[exposed > 0 & !mixed, exposed]),
            sum(mixed_ex$exposed_eu), sum(mixed_ex$exposed_noneu), round(top5_share, 3),
            sum(cells$ex > 0), sum(cells$mixed), sum(cells[mixed == TRUE, ex])))
say("1b. Basins and exposure")
show(summ)
say("Top 10 basins by number of exposed facilities:")
show(head(bas[exposed > 0, .(basin_l5, type, facilities, exposed, exposed_eu, exposed_noneu, countries)], 10))

# 1c. Share of phi's variance left after each model's fixed effects (row level).
fe_cols <- function(fe_str) {
  parts <- trimws(strsplit(fe_str, "\\+")[[1]])
  as.data.frame(lapply(setNames(parts, parts), function(p) {
    v <- strsplit(p, "\\^")[[1]]
    do.call(paste, c(lapply(v, function(x) d[[x]]), sep = "_"))
  }))
}
resid_share <- function(fe_str) {
  r <- demean(d$phi, fe_cols(fe_str))
  sum(r^2) / sum((d$phi - mean(d$phi))^2)
}
fe_tab <- data.table(
  fixed_effects = c("model 2: activity, country, pollutant (x year)",
                    "model 3: activity, basin, pollutant (x year)",
                    "model 7: activity, country, basin, pollutant (x year)"),
  share_of_phi_variance_left = round(c(resid_share(fe_cty), resid_share(fe_bas), resid_share(fe_both)), 4))
say("1c. Share of phi's variance NOT absorbed by each model's fixed effects")
show(fe_tab)
fwrite(rbind(var_tab, data.table(level = "panel rows", groups = fe_tab$fixed_effects,
                                 total_var = NA, between_share = 1 - fe_tab$share_of_phi_variance_left,
                                 within_share = fe_tab$share_of_phi_variance_left)) |>
         tag_check("test1_variation"),
       file.path(OUT_DIR, "test1_variance.csv"))

# ===========================================================================
# TEST 2 -- same sample, different comparison
# ===========================================================================
say("================ TEST 2 ", label_of("test2_samples", long = TRUE), " ================")
mixed_ids <- fac[basin_l5 %in% bas[mixed == TRUE, basin_l5], facility_id]
d_mixed   <- d[facility_id %in% mixed_ids]
d_unmixed <- d[!facility_id %in% mixed_ids]
say(sprintf("Mixed-basin sample: %s rows, %s facilities; non-mixed: %s rows, %s facilities",
            format(nrow(d_mixed), big.mark = ","), format(uniqueN(d_mixed$facility_id), big.mark = ","),
            format(nrow(d_unmixed), big.mark = ","), format(uniqueN(d_unmixed$facility_id), big.mark = ",")))

t2 <- list()
for (s in list(list("full panel", d), list("mixed basins", d_mixed))) {
  for (mn in c("m2", "m3", "m7")) {
    m <- fit(paste0(mn, " | ", s[[1]]), FORMULAS[[mn]], s[[2]])
    t2[[length(t2) + 1]] <- {
      dd <- s[[2]]
      k <- key_estimates(m, with_se = TRUE)[term %in% c("phi", "phi_x_internal", "phi_net_EU")]
      used <- obs(m)
      k[, `:=`(model = mn, sample = s[[1]], n_obs = nobs(m),
               n_exposed_fac_used = uniqueN(dd$facility_id[used][dd$exposed[used]]))]
    }
  }
}
m <- fit("m2 | non-mixed basins", FORMULAS$m2, d_unmixed)
used <- obs(m)
t2[[length(t2) + 1]] <- key_estimates(m, with_se = TRUE)[term %in% c("phi", "phi_x_internal", "phi_net_EU")][
  , `:=`(model = "m2", sample = "non-mixed basins", n_obs = nobs(m),
         n_exposed_fac_used = uniqueN(d_unmixed$facility_id[used][d_unmixed$exposed[used]]))]
t2 <- rbindlist(t2)
t2[, `:=`(p = 2 * pnorm(-abs(estimate / std_error)), pct_per_0.1 = 100 * (exp(0.1 * estimate) - 1))]
setcolorder(t2, c("sample", "model", "term"))
t2[, `:=`(model_label = label_of(model), term_label = term_label(term))]
fwrite(tag_check(copy(t2), "test2_samples"), file.path(OUT_DIR, "test2_samples.csv"))
say("Key estimates by sample and model (model 2 = country x year FE; 3 = basin x year; 7 = both):")
show(t2[, .(sample, model, term, estimate = round(estimate, 3), se = round(std_error, 3),
            p = signif(p, 3), pct_per_0.1 = round(pct_per_0.1, 1), n_obs, n_exposed_fac_used)])

# 1d. Exposed facilities actually used by each model on the full panel.
say("1d. Exposed facilities used by each model on the full panel (fepois drops FE groups with all-zero outcomes):")
show(t2[sample == "full panel" & term == "phi", .(model, n_obs, n_exposed_fac_used)])
fwrite(rbind(summ, data.table(item = paste("exposed facilities used by", c("m2", "m3", "m7"), "(full panel)"),
                              value = t2[sample == "full panel" & term == "phi", n_exposed_fac_used])) |>
         tag_check("test1_variation"),
       file.path(OUT_DIR, "test1_summary.csv"))

# ===========================================================================
# TEST 3 -- within vs between basins (correlated random effects / Mundlak)
# ===========================================================================
say("================ TEST 3 ", label_of("test3_mundlak", long = TRUE), " ================")
# Numeric versions of every regressor in model 2, then their basin means.
rhs <- ~ phi + phi_x_internal + dist_bin + log_Q + order_bin + sea_25 + log_N
X <- model.matrix(rhs, data = model.frame(rhs, data = d, na.action = na.pass))[, -1]   # keep all rows
xn <- make.names(colnames(X))
colnames(X) <- xn
d[, (xn) := as.data.table(X)]
bar_names <- paste0("bar_", xn)
d[, (bar_names) := lapply(.SD, mean, na.rm = TRUE), by = basin_l5, .SDcols = xn]
f_mundlak <- paste("y_thr ~", paste(xn, collapse = " + "), "+", paste(bar_names, collapse = " + "), "|", fe_cty)
m_cre <- fit("m2 + basin means (Mundlak)", f_mundlak, d)
m_bfe <- fit("m2 + basin FE (time-invariant)", paste(FORMULAS$m2, "+ basin_l5"), d)
m_m2  <- all_models[["m2 | full panel"]]

b <- coef(m_cre); V <- vcov(m_cre)
if (!all(c("bar_phi", "bar_phi_x_internal") %in% names(b))) {
  stop("Basin means of phi were dropped as collinear in the Mundlak model; see regressions.txt.")
}
lin <- function(terms) {                    # estimate and SE of a sum of coefficients
  est <- sum(b[terms]); se <- sqrt(sum(V[terms, terms])); c(est, se)
}
rows3 <- list(
  c("within",  "phi",            lin("phi")),
  c("within",  "phi_x_internal", lin("phi_x_internal")),
  c("within",  "phi_net_EU",     lin(c("phi", "phi_x_internal"))),
  c("between", "phi",            lin(c("phi", "bar_phi"))),
  c("between", "phi_x_internal", lin(c("phi_x_internal", "bar_phi_x_internal"))),
  c("between", "phi_net_EU",     lin(c("phi", "phi_x_internal", "bar_phi", "bar_phi_x_internal"))),
  c("difference (between - within)", "phi",            lin("bar_phi")),
  c("difference (between - within)", "phi_x_internal", lin("bar_phi_x_internal"))
)
t3 <- rbindlist(lapply(rows3, function(r)
  data.table(effect = r[1], term = r[2], estimate = as.numeric(r[3]), std_error = as.numeric(r[4]))))
t3[, `:=`(p = 2 * pnorm(-abs(estimate / std_error)), pct_per_0.1 = 100 * (exp(0.1 * estimate) - 1))]
cmp <- rbind(
  key_estimates(m_m2)[term %in% c("phi", "phi_x_internal", "phi_net_EU")][, effect := "model 2 (pooled)"],
  key_estimates(m_bfe)[term %in% c("phi", "phi_x_internal", "phi_net_EU")][, effect := "model 2 + basin FE (comparator for 'within')"]
)[, `:=`(p = 2 * pnorm(-abs(estimate / std_error)), pct_per_0.1 = 100 * (exp(0.1 * estimate) - 1))]
t3 <- rbind(t3, cmp, use.names = TRUE)
wt <- wald(m_cre, keep = "^bar_phi", print = FALSE)
t3 <- rbind(t3, data.table(effect = "Wald test: within = between (bar_phi = bar_phi_x_internal = 0)",
                           term = sprintf("F(%s, %s)", wt$df1, wt$df2), estimate = wt$stat,
                           std_error = NA_real_, p = wt$p, pct_per_0.1 = NA_real_), fill = TRUE)
t3[, term_label := term_label(term)]
fwrite(tag_check(copy(t3), "test3_mundlak"), file.path(OUT_DIR, "test3_mundlak.csv"))
say("Within- and between-basin effects of phi (clustered by basin):")
show(t3[, .(effect, term, estimate = round(estimate, 3), se = round(std_error, 3), p = signif(p, 3),
            pct_per_0.1 = round(pct_per_0.1, 1))])

# ===========================================================================
# TEST 6 -- what explains the between-basin effect? (basin characteristics)
# ===========================================================================
say("================ TEST 6 ", label_of("test6_basin_controls", long = TRUE), " ================")
s6 <- d[complete.cases(d[, ..BASIN_COLS])]
say(sprintf("Common sample (basins with all characteristics): %s of %s rows, %s of %s basins, %s exposed facilities",
            format(nrow(s6), big.mark = ","), format(nrow(d), big.mark = ","),
            uniqueN(s6$basin_l5), uniqueN(d$basin_l5), uniqueN(s6[exposed == TRUE, facility_id])))
# Basin means were computed on the full panel; s6 drops whole basins only, so they are unchanged.

effects <- function(m) {
  bb <- coef(m); VV <- vcov(m)
  if (!all(c("bar_phi", "bar_phi_x_internal") %in% names(bb))) return(NULL)
  one <- function(terms) c(sum(bb[terms]), sqrt(sum(VV[terms, terms])))
  r <- rbind(
    c("within", "phi", one("phi")),
    c("between", "phi", one(c("phi", "bar_phi"))),
    c("between", "phi_x_internal", one(c("phi_x_internal", "bar_phi_x_internal"))),
    c("between", "phi_net_EU", one(c("phi", "phi_x_internal", "bar_phi", "bar_phi_x_internal"))),
    c("difference (between - within)", "phi", one("bar_phi")),
    c("difference (between - within)", "phi_x_internal", one("bar_phi_x_internal")))
  w <- wald(m, keep = "^bar_phi", print = FALSE)
  data.table(effect = r[, 1], term = r[, 2], estimate = as.numeric(r[, 3]), std_error = as.numeric(r[, 4]),
             n_obs = nobs(m), wald_within_eq_between_p = w$p)
}
specs6 <- c(list(none = character(0)), BASIN_GROUPS, list(all = BASIN_COLS))
t6 <- list()
for (nm in names(specs6)) {
  ctrl6 <- specs6[[nm]]
  f6 <- if (length(ctrl6)) sub(" \\| ", paste0(" + ", paste(ctrl6, collapse = " + "), " | "), f_mundlak) else f_mundlak
  m6 <- fit(paste0("Mundlak + basin controls: ", nm), f6, s6)
  e6 <- effects(m6)
  if (is.null(e6)) { say("  basin means of phi dropped as collinear with controls '", nm, "'; skipped"); next }
  t6[[nm]] <- e6[, controls := nm]
}
t6 <- rbindlist(t6)
t6[, `:=`(p = 2 * pnorm(-abs(estimate / std_error)), pct_per_0.1 = 100 * (exp(0.1 * estimate) - 1))]
# How much of the between - within gap each set of characteristics absorbs.
gap0 <- t6[controls == "none" & effect == "difference (between - within)"]
t6 <- merge(t6, gap0[, .(term, gap_none = estimate)], by = "term", all.x = TRUE)
t6[effect == "difference (between - within)", share_of_gap_absorbed := 1 - estimate / gap_none]
t6[, gap_none := NULL]
setcolorder(t6, c("controls", "effect", "term"))
t6[, controls := factor(controls, levels = names(specs6))]
setorder(t6, controls, effect, term)
t6[, term_label := term_label(term)]
fwrite(tag_check(copy(t6), "test6_basin_controls"), file.path(OUT_DIR, "test6_basin_controls.csv"))
say("Between-basin effects of phi with basin characteristics as controls (common sample):")
show(t6[, .(controls, effect, term, estimate = round(estimate, 3), se = round(std_error, 3),
            p = signif(p, 3), pct_per_0.1 = round(pct_per_0.1, 1),
            gap_absorbed = round(share_of_gap_absorbed, 2), wald_p = signif(wald_within_eq_between_p, 3))])

# ---------------------------------------------------------------------------
# All regressions in one table
# ---------------------------------------------------------------------------
sink(file.path(OUT_DIR, "regressions.txt"))
print(etable(all_models, keep = c("%^phi", "%^bar_phi", "log_N", "%^basin_"), fitstat = ~ n + pr2))
sink()
say("Reading guide:")
say("  Test 1: low within-basin shares, few mixed basins, or few exposed facilities used by")
say("          models 3/7 point to (A): too little within-basin variation.")
say("  Test 2: if m2 on 'mixed basins' already loses the effect -> model 2's result comes from")
say("          basins without an internal comparison (composition). If m2 keeps it there and")
say("          only m3/m7 remove it -> basin FE remove a basin-level confounder (B).")
say("  Test 3: significant Wald test -> within and between effects differ: evidence for (B).")
say("          Large but insignificant differences -> (A) and (B) cannot be told apart.")
say("  Test 6: between effect / gap survives the basin characteristics -> basin-level")
say("          free-riding more plausible; absorbed (gap_absorbed near 1) -> confounding, and")
say("          the group that absorbs it says by what. Within effects should not move.")
say(sprintf("Finished in %.1f min. Results in %s",
            as.numeric(difftime(Sys.time(), t_start, units = "mins")), OUT_DIR))
