# =============================================================================
# models_spec.R -- Model definitions shared by 04_regressions.R (main and
# robustness models) and 04c_ri.R (randomization inference), so all of them
# always estimate exactly the same specifications. Edit models here only.
#
# All models: PPML via fixest::fepois; SEs clustered by HydroBASINS level-5
# basin in 04_regressions.R. Facility size is in no model (size_cat stays in
# panel.csv for an optional robustness check).
#
# Outcome (all models except robustness r_kg):
#   y_thr = releases_kg / threshold_kg, releases in multiples of the pollutant's
#   E-PRTR water reporting threshold, so a few high-tonnage pollutants
#   (nitrogen, TOC, chlorides) do not dominate the fit. Pollutants with no water
#   threshold drop out.
#
# Treatment (all main models):
#   phi            foreign share of the population within 5 km of the first
#                  50 km of river (foreign residents counted from the first
#                  border event on); 0 with no border event within 50 km
#   phi_x_internal phi x EUpair_it (facility's country and first downstream
#                  foreign country both EU members in year t)
#
# Main models (7):                                               [earlier number]
#   m1  phi + phi x EUpair + G_i                          | act x yr + ctry x yr + poll x yr
#   m2  m1 + log total downstream population (log N)      <- MAIN MODEL     [2]
#   m3  m2 with basin x year in place of country x year                     [3]
#   m4  m2 + phi x GDP gap      (GDP gap demeaned over phi > 0 facilities)  [4]
#   m5  m2 + phi x Stringency   (demeaned over phi > 0 facilities)          [5]
#   m6  m2 + both interactions                                              [6]
#   m7  m2 with BOTH country x year and basin x year fixed effects          [8]
#   G_i = distance-to-border bins, log mean discharge, stream-order bins,
#         sea-within-25-km indicator.
#
# Robustness models (all variations on m2; numbered R1-R14 in the write-up,
# see CHECKS below for the full R1-R20 list and the labels on every output):
#   r_cross25  Cross (border event within 25 km) + Cross x EUpair instead of phi
#   r_cross50  the same with a 50 km threshold
#   r_kg       outcome in kg instead of threshold multiples
#   r_b5_w25   phi and log N over a 25 km window  (5 km buffer)
#   r_b5_w100  phi and log N over a 100 km window (5 km buffer)
#   r_b3_w50   phi and log N with a 3 km buffer   (50 km window)
#   r_b10_w50  phi and log N with a 10 km buffer  (50 km window)
#   (each phi version comes with the log N of the same population, so phi and
#    N always describe the same people)
#   r_no_uwwtp model 2 without urban wastewater treatment plants (E-PRTR
#              activity 5(f)): their discharges scale with the population they
#              serve, which is the population living downstream, so they may
#              drive the positive log N coefficient; they are also publicly run
#   r_no_ch    model 2 without Switzerland: drops facilities in Switzerland and
#              facilities whose first downstream foreign country is Switzerland
#              (most non-EU border exposure involves the Swiss border)
#   r_border100_m2, r_border100_m3, r_border100_m7
#              models 2, 3 and 7 on the BORDER-REGION sample: facilities within
#              100 km (straight line) of an international land border, i.e. every
#              distance bin except "100+". The comparison group is then facilities
#              near a border whose water does not go abroad; far-away facilities
#              (Sicily, Sardinia, the Spanish interior ...) leave the sample.
#   r_nuts2    model 2 with NUTS-2 region x year FE in place of country x year
#              (regions nest within countries): facilities are compared only with
#              others in the same region and year, i.e. under the same regional
#              administration (e.g. Scottish vs English regulators, Italian ARPAs)
#   r_nuts2_basin  r_nuts2 plus basin x year FE (the NUTS-2 analogue of model 7)
#   NUTS-2 codes are as reported by each facility; a facility with no code gets
#   its own "<country>_unknown" group rather than being dropped.
# =============================================================================

CLUSTER_VAR <- "basin_l5"   # HydroBASINS level-5 basin

# Between-basin tests (04g_between_basin.R).
# EAST_COUNTRIES: facility home countries counted as "east" in test 8 -- the
#   member states that joined in 2004/2007/2013 (CY and MT are not in the
#   sample) plus non-EU countries east of them. Everything else (EU-15, UK,
#   EFTA) is "west". E-PRTR country codes as in the panel (UK, EL).
EAST_COUNTRIES <- c("BG", "CZ", "EE", "HR", "HU", "LT", "LV", "PL", "RO", "SI", "SK",
                    "RS", "BA", "ME", "MK", "AL", "XK", "UA", "MD", "BY", "RU", "TR")
# BORDER_MIN_EXPOSED: in the leave-one-border-out test (7b), border pairs with at
#   least this many exposed (phi > 0) facilities are dropped one at a time; the
#   smaller ones are dropped together as one group.
BORDER_MIN_EXPOSED <- 5

# Sample for randomization inference (04c_ri.R, 04d_ri_pvalues.R), set with the
# environment variable RI_SAMPLE: "all" (default) or "no_uwwtp" (drop urban
# wastewater treatment plants, activity 5(f), as in robustness check r_no_uwwtp).
# Non-default samples write to output/ri[_no_kostolac]_<sample>/ and to
# ri_pvalues_<sample>.csv, and 04c also estimates the actual coefficients on
# that sample (actual_key_effects.csv), since the main runs use the full panel.
RI_SAMPLE <- Sys.getenv("RI_SAMPLE", unset = "all")
RI_SAMPLE_EXPR <- switch(RI_SAMPLE, all = NULL, no_uwwtp = 'activity != "5(f)"',
                         stop("RI_SAMPLE must be 'all' or 'no_uwwtp'"))
RI_SUFFIX <- if (RI_SAMPLE == "all") "" else paste0("_", RI_SAMPLE)

# Sample for the heterogeneity tests (04l_heterogeneity.R), set with the
# environment variable HET_SAMPLE: "all" (default) or "no_uwwtp" (drop urban
# wastewater treatment plants, activity 5(f)). Non-default samples write to
# output/regressions/heterogeneity[_no_kostolac]_<sample>/.
HET_SAMPLE <- Sys.getenv("HET_SAMPLE", unset = "all")
HET_SAMPLE_EXPR <- switch(HET_SAMPLE, all = NULL, no_uwwtp = 'activity != "5(f)"',
                          stop("HET_SAMPLE must be 'all' or 'no_uwwtp'"))
HET_SUFFIX <- if (HET_SAMPLE == "all") "" else paste0("_", HET_SAMPLE)

# Heterogeneity tests (04l_heterogeneity.R).
# POLLUTANT_PERSISTENCE_FILE: in code/; each E-PRTR water pollutant is
#   "persistent" (reaches the border largely undiminished: metals, conservative
#   ions, persistent organic pollutants), "degradable" (biodegrades, volatilises
#   or is taken up within tens of km: organic load, nitrogen, phenols, volatile
#   solvents, cyanides, alkylphenols) or "ambiguous" (left out of the test:
#   phosphorus, PAHs, AOX, DEHP, modern pesticides). User's choice, 6 Dec 2026.
# TOP_COMMISSIONS: the four commissions estimated separately (user's fixed list),
#   abbreviations as in river_commissions.csv. A facility belongs to one if the
#   abbreviation appears in its ';'-joined `commission` field (facility's own
#   reach); nested commissions (IKSMS in the Rhine, ISRBC in the Danube) are
#   covered by their parent's system-wide scope.
POLLUTANT_PERSISTENCE_FILE <- "pollutant_persistence.csv"
# Randomization inference for the per-commission models (H3a) in 04l: number of
# placebo draws per commission (environment variable HET_RI_DRAWS overrides).
# Exposure is reassigned among the commission's facilities within
# country x distance-to-border strata, as in 04c_ri.R.
HET_RI_DRAWS <- as.integer(Sys.getenv("HET_RI_DRAWS", unset = "499"))
TOP_COMMISSIONS <- c(Rhine = "ICPR", Danube = "ICPDR", Elbe = "ICPE", Meuse = "IMC")

# One-sided equivalence tests (04_regressions.R -> equivalence_tests.csv).
# H0: beta >= delta (free-riding at least as large as the benchmark) vs
# H1: beta < delta, for the exposure slopes phi (non-EU downstream) and
# phi + phi x EU pair (EU downstream). Benchmarks on the coefficient scale;
# an effect of +x% per 0.1 of phi is delta = 10 * log(1 + x/100).
#   - the full-sample model 2 estimate of phi (1.811, about +19.9% per 0.1)
#   - +10% and +5% per 0.1 of phi
EQUIV_BENCHMARKS <- c("full-sample model 2 estimate (1.811)" = 1.811,
                      "+10% per 0.1 of phi" = 10 * log(1.10),
                      "+5% per 0.1 of phi"  = 10 * log(1.05))
EQUIV_ALPHA <- 0.05        # one-sided level; the TOST margin uses the (1 - 2*alpha) = 90% CI

# Facilities left out of the "no_kostolac" model set (04_regressions.R with
# MODEL_SET=no_kostolac, run by 04i_no_kostolac.sh): the two lignite power plants
# at Kostolac, Serbia (activity 1(c), on the Danube upstream of the RS-RO border),
# which carry 61% of all exposed non-EU-pair releases / threshold. Each plant
# reports under an EEA ID in 2009-2017 and a Serbian registry (NRIZ) ID in
# 2018-2022, so both IDs are listed. The neighbouring opencast mine
# (RS.EEA/159622 / RS.SEPA.NRIZ/FACILITY.000000031) is NOT excluded; add its two
# IDs here to drop it as well.
EXCLUDED_FACILITY_IDS <- c(
  "RS.EEA/124105.FACILITY", "RS.SEPA.NRIZ/FACILITY.000000029",   # plant 1
  "RS.EEA/124106.FACILITY", "RS.SEPA.NRIZ/FACILITY.000000030"    # plant 2
)

# Switch for running the OTHER steps without these facilities: set the
# environment variable EXCLUDE_KOSTOLAC=1 (04k_submit_all_no_kostolac.sh does
# this for every job). Read by 04c_ri.R, 04d_ri_pvalues.R, 04e_basin_diagnostics.R,
# 04g_between_basin.R, 04h_between_basin_summary.R and 04f_robustness_summary.R,
# which then drop the facilities and write to folders ending in "_no_kostolac",
# so full-panel results are never overwritten. (04_regressions.R uses MODEL_SET;
# with EXCLUDE_KOSTOLAC=1 it switches main -> no_kostolac and robustness ->
# robustness_no_kostolac.)
EXCLUDE_KOSTOLAC <- tolower(Sys.getenv("EXCLUDE_KOSTOLAC", unset = "0")) %in% c("1", "true", "yes")
NOK_SUFFIX <- if (EXCLUDE_KOSTOLAC) "_no_kostolac" else ""
# Drop EXCLUDED_FACILITY_IDS from a panel data.table when EXCLUDE_KOSTOLAC is on
# (or always, with force = TRUE); reports what it dropped through `say`.
drop_excluded <- function(d, say = function(...) message(...), force = FALSE) {
  if (!(EXCLUDE_KOSTOLAC || force)) return(d)
  found <- intersect(EXCLUDED_FACILITY_IDS, unique(d$facility_id))
  if (length(found) < length(EXCLUDED_FACILITY_IDS))
    say("WARNING: not in the panel: ", paste(setdiff(EXCLUDED_FACILITY_IDS, found), collapse = ", "))
  n0 <- nrow(d)
  d <- d[!facility_id %in% found]
  say(sprintf("Kostolac exclusion: dropped %d facility IDs, %s rows", length(found),
              format(n0 - nrow(d), big.mark = ",")))
  d
}

# Reference categories for the binned controls.
REF_DIST  <- "100+"   # facilities more than 100 km from any border
REF_ORDER <- "1-3"

# Robustness versions of phi built by 02 (suffix _b<buffer km>_w<window km>).
# Must match PHI_ROBUST_SPECS in config.py.
PHI_VARIANTS <- c("_b5_w25", "_b5_w100", "_b3_w50", "_b10_w50")

# Columns of output/panel.csv that the models need.
PANEL_COLS <- c("facility_id", "pollutant", "year", "releases_kg", "threshold_kg",
                "activity", "internal", "eu_pair", "country", "cross_country", "basin_l5",
                "lat", "lon", "cross", "cross_50", "dist_bin", "log_Q", "order_bin", "sea_25",
                "log_N", "gdp_gap_c", "stringency_c", "phi", "nuts2",
                paste0("phi", PHI_VARIANTS), paste0("log_N", PHI_VARIANTS))

# Interaction terms, built from the facility-level border variables. Called
# once on the real data, and again after every permutation in 04c_ri.R.
# eu_pair, gdp_gap_c and stringency_c are 0 where there is no foreign exposure.
make_interactions <- function(d) {
  d[, phi_x_internal     := phi * eu_pair]
  d[, phi_x_gdpgap       := phi * gdp_gap_c]
  d[, phi_x_stringency   := phi * stringency_c]
  d[, cross_x_internal   := cross * eu_pair]      # identical to cross * internal
  d[, cross_50_x_internal := cross_50 * eu_pair]
  for (v in PHI_VARIANTS) {
    d[, (paste0("phi", v, "_x_internal")) := get(paste0("phi", v)) * eu_pair]
  }
  invisible(d)
}

# One-time preparation: outcome, factor reference levels, interactions.
prep_panel <- function(d) {
  d[, y_thr := releases_kg / threshold_kg]          # NA where no water threshold
  d[, dist_bin  := relevel(factor(dist_bin),  ref = REF_DIST)]
  d[, order_bin := relevel(factor(order_bin), ref = REF_ORDER)]
  d[, nuts2_fe := fifelse(is.na(nuts2) | nuts2 == "", paste0(country, "_unknown"), nuts2)]
  make_interactions(d)
}

ctrl    <- "dist_bin + log_Q + order_bin + sea_25"          # G_i
treat   <- "phi + phi_x_internal"
fe_cty  <- "activity^year + country^year + pollutant^year"
fe_bas  <- "activity^year + basin_l5^year + pollutant^year"
fe_both <- "activity^year + country^year + basin_l5^year + pollutant^year"
f <- function(...) paste(...)

FORMULAS <- list(
  m1 = f("y_thr ~", treat, "+", ctrl, "|", fe_cty),
  m2 = f("y_thr ~", treat, "+", ctrl, "+ log_N |", fe_cty),
  m3 = f("y_thr ~", treat, "+", ctrl, "+ log_N |", fe_bas),
  m4 = f("y_thr ~", treat, "+ phi_x_gdpgap +", ctrl, "+ log_N |", fe_cty),
  m5 = f("y_thr ~", treat, "+ phi_x_stringency +", ctrl, "+ log_N |", fe_cty),
  m6 = f("y_thr ~", treat, "+ phi_x_gdpgap + phi_x_stringency +", ctrl, "+ log_N |", fe_cty),
  m7 = f("y_thr ~", treat, "+", ctrl, "+ log_N |", fe_both)
)

fe_nuts      <- "activity^year + nuts2_fe^year + pollutant^year"
fe_nuts_bas  <- "activity^year + nuts2_fe^year + basin_l5^year + pollutant^year"
phi_variant <- function(v)
  f(paste0("y_thr ~ phi", v, " + phi", v, "_x_internal +"), ctrl, paste0("+ log_N", v, " |"), fe_cty)

# Robustness models, in the order of the write-up table (R1-R14).
ROBUST_FORMULAS <- list(
  r_cross25      = f("y_thr ~ cross + cross_x_internal +", ctrl, "+ log_N |", fe_cty),        # R1
  r_cross50      = f("y_thr ~ cross_50 + cross_50_x_internal +", ctrl, "+ log_N |", fe_cty),  # R2
  r_b5_w25       = phi_variant("_b5_w25"),                                                     # R3
  r_b5_w100      = phi_variant("_b5_w100"),                                                    # R4
  r_b3_w50       = phi_variant("_b3_w50"),                                                     # R5
  r_b10_w50      = phi_variant("_b10_w50"),                                                    # R6
  r_kg           = f("releases_kg ~", treat, "+", ctrl, "+ log_N |", fe_cty),                 # R7
  r_no_uwwtp     = FORMULAS$m2,                                                                # R8
  r_no_ch        = FORMULAS$m2,                                                                # R9
  r_border100_m2 = FORMULAS$m2,                                                                # R10
  r_border100_m3 = FORMULAS$m3,                                                                # R11
  r_border100_m7 = FORMULAS$m7,                                                                # R12
  r_nuts2        = f("y_thr ~", treat, "+", ctrl, "+ log_N |", fe_nuts),                      # R13
  r_nuts2_basin  = f("y_thr ~", treat, "+", ctrl, "+ log_N |", fe_nuts_bas)                   # R14
)
stopifnot(all(paste0("r", PHI_VARIANTS) %in% names(ROBUST_FORMULAS)))

# Sample restrictions for robustness models (rows KEPT), as R expressions
# evaluated in the panel; models not listed use the full sample.
ROBUST_SUBSETS <- list(
  r_no_uwwtp = 'activity != "5(f)"',
  r_no_ch    = 'country != "CH" & (is.na(cross_country) | cross_country != "CH")',
  # Border region: within 100 km of a land border (every distance bin except "100+").
  r_border100_m2 = 'dist_bin != "100+"',
  r_border100_m3 = 'dist_bin != "100+"',
  r_border100_m7 = 'dist_bin != "100+"'
)

# ---------------------------------------------------------------------------
# Labels used on every output file (tables, CSVs, logs).
#   MODEL_LABELS  the seven main models
#   CHECKS        every robustness check R1-R20, numbered as in the write-up
#                 table (latex/writeup_tables.tex, tab:robustness):
#                   R1-R14   04_regressions.R, MODEL_SET=robustness
#                   R15      04_regressions.R, MODEL_SET=main (Conley SEs, model 2)
#                   R16      04c_ri.R + 04d_ri_pvalues.R (randomization inference)
#                   R17-R20  04e_basin_diagnostics.R (tests 1, 2, 3, 6)
#                 Columns: id, key (model name or output key), short (column
#                 header), label (full description), panel, script.
# ---------------------------------------------------------------------------
MODEL_LABELS <- c(
  m1 = "(1) Baseline",
  m2 = "(2) Baseline + log N (main)",
  m3 = "(3) Basin x year FE",
  m4 = "(4) + phi x GDP gap",
  m5 = "(5) + phi x Stringency",
  m6 = "(6) + both moderators",
  m7 = "(7) Country and basin x year FE"
)

CHECKS <- data.frame(
  id = paste0("R", 1:20),
  key = c(names(ROBUST_FORMULAS), "m2_conley", "ri",
          "test1_variation", "test2_samples", "test3_mundlak", "test6_basin_controls"),
  short = c("Cross 25 km", "Cross 50 km", "phi 25 km window", "phi 100 km window",
            "phi 3 km buffer", "phi 10 km buffer", "Outcome in kg", "No UWWTPs",
            "No Switzerland", "Border region (m2)", "Border region (m3)", "Border region (m7)",
            "NUTS-2 x year FE", "NUTS-2 + basin x year FE",
            "Conley SEs", "Randomization inference",
            "Variance decomposition", "Sample comparison", "Within vs between", "Basin characteristics"),
  label = c(
    "25 km crossing indicator in place of phi",
    "50 km crossing indicator in place of phi",
    "phi and N over a 25 km window (5 km buffer)",
    "phi and N over a 100 km window (5 km buffer)",
    "phi and N with a 3 km buffer (50 km window)",
    "phi and N with a 10 km buffer (50 km window)",
    "Outcome in kilograms in place of releases / threshold",
    "Excluding urban wastewater treatment plants (activity 5(f))",
    "Excluding Switzerland and facilities whose first downstream foreign country is Switzerland",
    "Border region only (within 100 km of a land border), model 2",
    "Model 3 (basin x year FE), border region only",
    "Model 7 (country and basin x year FE), border region only",
    "NUTS-2 region x year FE in place of country x year",
    "NUTS-2 region x year and basin x year FE",
    "Model 2 with Conley standard errors (100 km cutoff) in place of basin clustering",
    "Randomization inference for models 2, 5 and 7 (permutation within country x distance bin)",
    "Variance of phi within vs between basins; exposed facilities in mixed basins",
    "Models 2, 3 and 7 on the full panel, mixed-basin and non-mixed-basin samples",
    "Mundlak decomposition into within- and between-basin effects, Wald test of equality",
    "Mundlak model plus basin characteristics (commissions, international, economy, industry)"),
  panel = c(rep("A. Measurement of foreign exposure", 6), "B. Outcome",
            rep("C. Sample", 3), rep("D. Fixed effects", 4), rep("E. Inference", 2),
            rep("F. Within- vs between-basin diagnostics", 4)),
  script = c(rep("04_regressions.R (robustness)", 14), "04_regressions.R (main)",
             "04c_ri.R / 04d_ri_pvalues.R", rep("04e_basin_diagnostics.R", 4)),
  stringsAsFactors = FALSE
)
stopifnot(!anyDuplicated(CHECKS$key))

# "R1 Cross 25 km"-style label for a model or check key (main models get MODEL_LABELS).
label_of <- function(key, long = FALSE) {
  i <- match(key, CHECKS$key)
  out <- ifelse(!is.na(i),
                paste0("(", CHECKS$id[i], ") ", if (long) CHECKS$label[i] else CHECKS$short[i]),
                ifelse(key %in% names(MODEL_LABELS), MODEL_LABELS[key], key))
  unname(out)
}
check_id <- function(key) { i <- match(key, CHECKS$key); ifelse(is.na(i), NA_character_, CHECKS$id[i]) }

# Readable names for the coefficient terms in CSV output.
TERM_LABELS <- c(
  phi = "phi (non-EU downstream)", phi_x_internal = "phi x EU pair (difference EU - non-EU)",
  phi_net_EU = "phi + phi x EU pair (EU downstream)",
  cross = "Cross 25 km (non-EU downstream)", cross_x_internal = "Cross 25 km x EU pair",
  cross_net_EU = "Cross 25 km + interaction (EU downstream)",
  cross_50 = "Cross 50 km (non-EU downstream)", cross_50_x_internal = "Cross 50 km x EU pair",
  cross_50_net_EU = "Cross 50 km + interaction (EU downstream)",
  phi_x_gdpgap = "phi x GDP gap", phi_x_stringency = "phi x Stringency")
for (v in PHI_VARIANTS) {
  TERM_LABELS[paste0("phi", v)]               <- paste0("phi", v, " (non-EU downstream)")
  TERM_LABELS[paste0("phi", v, "_x_internal")] <- paste0("phi", v, " x EU pair")
  TERM_LABELS[paste0("phi", v, "_net_EU")]     <- paste0("phi", v, " + interaction (EU downstream)")
}
term_label <- function(t) unname(ifelse(t %in% names(TERM_LABELS), TERM_LABELS[t], t))

MAIN_MODEL <- "m2"   # used for the Conley robustness check

# Coefficients of interest: every border-exposure term (phi..., cross...).
# Net effect for EU-internal borders: a treatment term plus its _x_internal
# partner, e.g. phi + phi_x_internal, reported as "<term>_net_EU".
KEY_PATTERN <- "^(phi|cross)"

# Estimates (and, if vcov available, SEs) for the key terms and net EU effects of one model.
# vcov_mat: optional variance matrix to use instead of the model's own (e.g. Conley).
key_estimates <- function(m, with_se = TRUE, vcov_mat = NULL) {
  b <- coef(m)
  V <- if (!with_se) NULL else if (!is.null(vcov_mat)) vcov_mat else vcov(m)
  terms <- grep(KEY_PATTERN, names(b), value = TRUE)
  rows <- lapply(terms, function(t)
    data.table::data.table(term = t, estimate = unname(b[t]),
                           std_error = if (with_se) sqrt(V[t, t]) else NA_real_))
  for (t in terms[!grepl("_x_", terms)]) {
    partner <- paste0(t, "_x_internal")
    if (partner %in% names(b)) {
      tt <- c(t, partner)
      rows[[length(rows) + 1]] <- data.table::data.table(
        term = paste0(t, "_net_EU"), estimate = sum(b[tt]),
        std_error = if (with_se) sqrt(sum(V[tt, tt])) else NA_real_)   # Var(b1+b2) = V11 + V22 + 2 V12
    }
  }
  data.table::rbindlist(rows)
}
