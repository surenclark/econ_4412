# =============================================================================
# 04f_robustness_summary.R -- One labelled summary of every robustness check
# (R1-R20, numbered as in the write-up table, latex/writeup_tables.tex).
#
# Light (no estimation): reads result files the other steps have written and
# collects the headline numbers for each check. Run on the LOGIN NODE, after
# whichever of these have finished (missing ones are listed as "not run yet"):
#     04_regressions.sh  (main)        -> R15 Conley SEs
#     04b_robustness.sh                -> R1-R14
#     04c_ri.sh + 04d_ri_pvalues.R     -> R16 randomization inference
#     04e_basin_diagnostics.R          -> R17-R20 basin diagnostics
# Command, from the project folder:
#     Rscript code/04f_robustness_summary.R
#
# For each regression check it reports three effects of foreign exposure:
#     non-EU downstream   the exposure coefficient (phi, Cross, ...)    beta1
#     EU - non-EU         the EU-pair interaction                       beta2
#     EU downstream       beta1 + beta2, SE from the full variance matrix
#                         (Var = V11 + V22 + 2 V12, computed in 04 and 04e)
# For the diagnostics (R17-R20) it reports the key statistic of each test.
#
# Writes to output/regressions/:
#     robustness_summary.csv   long format: one row per check x model x statistic,
#                              with check_id, panel, check, description, statistic,
#                              estimate, std_error, p_value, p_ri, pct_per_0.1,
#                              n_obs, source
#     robustness_summary.txt   the same, printed by panel
#     robustness_summary.tex   results table: R1-R16 coefficients (SE) with stars,
#                              R16 RI p-values in brackets, R17-R20 key statistics
# Labels come from CHECKS in models_spec.R, so they always match the other outputs.
# =============================================================================

suppressPackageStartupMessages(library(data.table))

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = normalizePath(getwd()))
source(file.path(PROJECT_DIR, "code", "models_spec.R"))   # CHECKS, labels; no estimation
# SUMMARY_SET=no_kostolac (or EXCLUDE_KOSTOLAC=1) summarises the runs without
# the Kostolac plants: R1-R14 from robustness_no_kostolac/ (04j), R15 and the
# model-2 sample size from no_kostolac/ (04i), R16 from no_kostolac/ri_pvalues.csv
# (04c + 04d with EXCLUDE_KOSTOLAC=1), R17-R20 from basin_diagnostics_no_kostolac/
# (04e with EXCLUDE_KOSTOLAC=1). Full-panel results are never mixed in.
SUMMARY_SET <- Sys.getenv("SUMMARY_SET", unset = if (EXCLUDE_KOSTOLAC) "no_kostolac" else "full")
if (!SUMMARY_SET %in% c("full", "no_kostolac")) stop("SUMMARY_SET must be 'full' or 'no_kostolac'")
NOK  <- SUMMARY_SET == "no_kostolac"
REG  <- file.path(PROJECT_DIR, "output", "regressions")
REGM <- if (NOK) file.path(REG, "no_kostolac") else REG          # main-set results (R15, R16, model-2 N)
ROB  <- file.path(REG, if (NOK) "robustness_no_kostolac" else "robustness")
BAS  <- file.path(REG, if (NOK) "basin_diagnostics_no_kostolac" else "basin_diagnostics")
SUFFIX  <- if (NOK) "_no_kostolac" else ""
OUT_CSV <- file.path(REG, paste0("robustness_summary", SUFFIX, ".csv"))
OUT_TXT <- file.path(REG, paste0("robustness_summary", SUFFIX, ".txt"))
OUT_TEX <- file.path(REG, paste0("robustness_summary", SUFFIX, ".tex"))

read_if <- function(path) if (file.exists(path)) fread(path) else NULL
ck <- as.data.table(CHECKS)

# Which of the three effects a key term is, from its name.
effect_of <- function(term) fifelse(grepl("_net_EU$", term), "EU downstream (beta1 + beta2)",
                         fifelse(grepl("_x_internal$", term), "EU - non-EU (beta2)",
                                 "non-EU downstream (beta1)"))
EFFECT_ORDER <- c("non-EU downstream (beta1)", "EU - non-EU (beta2)", "EU downstream (beta1 + beta2)")
# Exposure terms only (not the moderator interactions of models 4-6).
is_exposure <- function(term) grepl("^(phi|cross)", term) & !grepl("_x_(gdpgap|stringency)$", term)

rows <- list()
add <- function(dt) rows[[length(rows) + 1]] <<- dt

# ---------------------------------------------------------------------------
# R1-R14: robustness regressions
# ---------------------------------------------------------------------------
key_r <- read_if(file.path(ROB, "key_effects.csv"))
log_r <- read_if(file.path(ROB, "model_log.csv"))
if (!is.null(key_r)) {
  k <- key_r[is_exposure(term)]
  if (!is.null(log_r)) k <- merge(k, log_r[, .(model, n_obs)], by = "model", all.x = TRUE)
  else k[, n_obs := NA_integer_]
  add(k[, .(ckey = model, model, statistic = effect_of(term), term, estimate, std_error,
            p_value = p_cluster, pct_per_0.1, n_obs, source = "robustness/key_effects.csv")])
}

# ---------------------------------------------------------------------------
# R15: Conley SEs (model 2)
# ---------------------------------------------------------------------------
kc <- read_if(file.path(REGM, "conley_key_effects.csv"))
log_m <- read_if(file.path(REGM, "model_log.csv"))
if (!is.null(kc)) {
  n2 <- if (!is.null(log_m)) log_m[model == MAIN_MODEL, n_obs][1] else NA_integer_
  add(kc[is_exposure(term), .(ckey = "m2_conley", model = MAIN_MODEL, statistic = effect_of(term), term,
                              estimate, std_error, p_value = p_cluster, pct_per_0.1, n_obs = n2,
                              source = "conley_key_effects.csv")])
}

# ---------------------------------------------------------------------------
# R16: randomization inference (models 2, 5, 7)
# ---------------------------------------------------------------------------
ri <- read_if(file.path(REGM, "ri_pvalues.csv"))
if (!is.null(ri)) {
  add(ri[is_exposure(term), .(ckey = "ri", model, statistic = effect_of(term), term, estimate, std_error,
                              p_value = p_cluster, p_ri, pct_per_0.1 = 100 * (exp(0.1 * estimate) - 1),
                              n_obs = NA_integer_,
                              note = sprintf("%d placebo draws", n_draws), source = "ri_pvalues.csv")])
  # Moderator interactions of model 5 (stringency) also have RI p-values.
  add(ri[grepl("_x_(gdpgap|stringency)$", term),
         .(ckey = "ri", model, statistic = term_label(term), term, estimate, std_error,
           p_value = p_cluster, p_ri, n_obs = NA_integer_,
           note = sprintf("%d placebo draws", n_draws), source = "ri_pvalues.csv")])
}

# ---------------------------------------------------------------------------
# R17: test 1, where is the variation?
# ---------------------------------------------------------------------------
t1v <- read_if(file.path(BAS, "test1_variance.csv"))
t1s <- read_if(file.path(BAS, "test1_summary.csv"))
if (!is.null(t1v)) {
  w <- t1v[level == "panel rows (as in the regression)" & groups == "basin"]
  wf <- t1v[level == "facilities (unweighted)" & groups == "basin"]
  add(data.table(ckey = "test1_variation", model = "",
                 statistic = c("share of phi variance within basins (panel rows)",
                               "share of phi variance within basins (facilities)"),
                 estimate = c(w$within_share[1], wf$within_share[1]), source = "test1_variance.csv"))
}
if (!is.null(t1s)) {
  get_item <- function(x) suppressWarnings(as.numeric(t1s[item == x, value][1]))
  add(data.table(ckey = "test1_variation", model = "",
                 statistic = c("exposed facilities", "exposed facilities in mixed basins",
                               "exposed facilities used by m3 (full panel)",
                               "exposed facilities used by m7 (full panel)"),
                 estimate = c(get_item("exposed facilities"), get_item("exposed facilities in mixed basins"),
                              get_item("exposed facilities used by m3 (full panel)"),
                              get_item("exposed facilities used by m7 (full panel)")),
                 source = "test1_summary.csv"))
}

# ---------------------------------------------------------------------------
# R18: test 2, same models on different samples
# ---------------------------------------------------------------------------
t2 <- read_if(file.path(BAS, "test2_samples.csv"))
if (!is.null(t2)) {
  add(t2[, .(ckey = "test2_samples", model = paste0(model, " | ", sample),
             statistic = effect_of(term), term, estimate, std_error, p_value = p, pct_per_0.1, n_obs,
             source = "test2_samples.csv")])
}

# ---------------------------------------------------------------------------
# R19: test 3, within vs between (Mundlak)
# ---------------------------------------------------------------------------
t3 <- read_if(file.path(BAS, "test3_mundlak.csv"))
if (!is.null(t3)) {
  e <- t3[effect %in% c("within", "between", "difference (between - within)")]
  add(e[, .(ckey = "test3_mundlak", model = "m2 + basin means",
            statistic = paste0(effect, ": ", effect_of(term)), term, estimate, std_error, p_value = p,
            pct_per_0.1, source = "test3_mundlak.csv")])
  wt <- t3[grepl("^Wald", effect)]
  if (nrow(wt)) add(data.table(ckey = "test3_mundlak", model = "m2 + basin means",
                               statistic = "Wald test within = between (F statistic)", term = wt$term[1],
                               estimate = wt$estimate[1], p_value = wt$p[1], source = "test3_mundlak.csv"))
}

# ---------------------------------------------------------------------------
# R20: test 6, basin characteristics
# ---------------------------------------------------------------------------
t6 <- read_if(file.path(BAS, "test6_basin_controls.csv"))
if (!is.null(t6)) {
  e <- t6[effect %in% c("between", "difference (between - within)") & term == "phi"]
  add(e[, .(ckey = "test6_basin_controls", model = paste("controls:", controls),
            statistic = paste0(effect, ": phi"), term, estimate, std_error, p_value = p, pct_per_0.1, n_obs,
            note = fifelse(is.na(share_of_gap_absorbed), "",
                           sprintf("share of gap absorbed = %.2f; Wald p = %.3g",
                                   share_of_gap_absorbed, wald_within_eq_between_p)),
            source = "test6_basin_controls.csv")])
}

# ---------------------------------------------------------------------------
# Assemble, label, write
# ---------------------------------------------------------------------------
res <- rbindlist(rows, fill = TRUE)
if (!nrow(res)) stop("No result files found yet; run 04_regressions.sh / 04b / 04c+04d / 04e first.")
for (v in c("p_ri", "note", "term", "std_error", "p_value", "pct_per_0.1", "n_obs"))
  if (!v %in% names(res)) res[, (v) := NA]
res <- merge(res, ck[, .(ckey = key, check_id = id, panel, check = short, description = label)], by = "ckey")
res[, model_label := fifelse(model %in% names(MODEL_LABELS), unname(MODEL_LABELS[model]), model)]
res[, ord := match(check_id, ck$id)]
res[, eff_ord := match(statistic, EFFECT_ORDER)]
setorder(res, ord, model, eff_ord)
missing <- ck[!id %in% res$check_id]
out <- res[, .(check_id, panel, check, description, model = model_label, statistic, term,
               estimate, std_error, p_value, p_ri, pct_per_0.1, n_obs, note, source)]
fwrite(out, OUT_CSV)

# ---- plain-text report ------------------------------------------------------
fmt <- function(x, d = 3) ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
options(width = 220)
sink(OUT_TXT)
cat("Robustness checks R1-R20 (numbering as in the write-up table)\n")
if (NOK) cat("Panel WITHOUT the Kostolac plants (EXCLUDED_FACILITY_IDS in models_spec.R).\n")
cat("Effects: non-EU downstream = beta1; EU - non-EU = beta2; EU downstream = beta1 + beta2.\n")
cat("p = normal p-value with basin-clustered SEs (R15: Conley); p_RI = randomization inference.\n\n")
for (pn in unique(ck$panel)) {
  cat(strrep("=", 100), "\n", pn, "\n", strrep("=", 100), "\n", sep = "")
  for (cid in ck[panel == pn, id]) {
    cat(sprintf("\n(%s) %s\n", cid, ck[id == cid, label]))
    sub <- out[check_id == cid]
    if (!nrow(sub)) { cat("    not run yet (", ck[id == cid, script], ")\n", sep = ""); next }
    print(sub[, .(model, statistic, estimate = fmt(estimate), se = fmt(std_error),
                  p = fmt(p_value, 4), p_RI = fmt(p_ri, 4), pct_per_0.1 = fmt(pct_per_0.1, 1),
                  n_obs = fifelse(is.na(n_obs), "", formatC(as.numeric(n_obs), format = "d", big.mark = ",")),
                  note = fifelse(is.na(note), "", as.character(note)))], row.names = FALSE)
  }
  cat("\n")
}
sink()

# ---- LaTeX table ----------------------------------------------------------------
stars <- function(p) ifelse(is.na(p), "", ifelse(p < 0.01, "^{***}", ifelse(p < 0.05, "^{**}",
                     ifelse(p < 0.1, "^{*}", ""))))
coef_cell <- function(b, p) ifelse(is.na(b), "--", sprintf("$%s%s$", fmt(b), stars(p)))
se_cell   <- function(se) ifelse(is.na(se), "", sprintf("(%s)", fmt(se)))
tex_escape <- function(x)
  gsub(" x ", " $\\\\times$ ", gsub("phi", "$\\\\varphi$", gsub("%", "\\\\%", gsub("_", "\\\\_", x))))
star_txt <- function(p) { s <- stars(p); ifelse(s == "", "", paste0("$", s, "$")) }   # stars in text mode

lines <- c(
  "\\begin{table}[htbp]", "\\centering",
  sprintf("\\caption{Robustness checks: estimates (variations on model 2 unless stated)%s}",
          if (NOK) ", without the Kostolac plants" else ""),
  sprintf("\\label{tab:robustness_results%s}", SUFFIX), "\\small", "\\resizebox{\\textwidth}{!}{%",
  "\\begin{tabular}{llcccc}", "\\toprule",
  " & Check & Non-EU downstream & EU $-$ non-EU & EU downstream & Observations \\\\",
  " &       & $\\beta_1$ & $\\beta_2$ & $\\beta_1+\\beta_2$ & \\\\", "\\midrule")
for (pn in unique(ck$panel)) {
  lines <- c(lines, sprintf("\\multicolumn{6}{l}{\\textit{Panel %s}} \\\\", pn))
  for (cid in ck[panel == pn, id]) {
    nm <- tex_escape(ck[id == cid, short])
    sub <- out[check_id == cid]
    if (cid %in% paste0("R", 1:15)) {
      g <- function(s) sub[statistic == s][1]
      a <- g(EFFECT_ORDER[1]); b <- g(EFFECT_ORDER[2]); n <- g(EFFECT_ORDER[3])
      lines <- c(lines,
        sprintf("(%s) & %s & %s & %s & %s & %s \\\\", cid, nm,
                coef_cell(a$estimate, a$p_value), coef_cell(b$estimate, b$p_value), coef_cell(n$estimate, n$p_value),
                ifelse(is.na(a$n_obs), "", formatC(as.numeric(a$n_obs), format = "d", big.mark = ","))),
        sprintf(" & & %s & %s & %s & \\\\", se_cell(a$std_error), se_cell(b$std_error), se_cell(n$std_error)))
    } else if (cid == "R16") {
      if (!nrow(sub)) { lines <- c(lines, sprintf("(%s) & %s & \\multicolumn{4}{l}{not run yet} \\\\", cid, nm)); next }
      for (mdl in unique(sub$model)) {
        s <- sub[model == mdl]
        pr <- function(st) { r <- s[statistic == st][1]; ifelse(is.na(r$p_ri), "--", sprintf("$[%s]$", fmt(r$p_ri)))}
        lines <- c(lines, sprintf("(%s) & %s, %s & %s & %s & %s & \\\\", cid, nm, tex_escape(mdl),
                                  pr(EFFECT_ORDER[1]), pr(EFFECT_ORDER[2]), pr(EFFECT_ORDER[3])))
      }
    } else {
      txt <- if (!nrow(sub)) "not run yet" else switch(cid,
        R17 = {
          w <- sub[statistic == "share of phi variance within basins (panel rows)", estimate][1]
          e <- sub[statistic == "exposed facilities", estimate][1]
          m <- sub[statistic == "exposed facilities in mixed basins", estimate][1]
          sprintf("within-basin share of $\\varphi$ variance %s; %s of %s exposed facilities in mixed basins",
                  fmt(w, 2), fmt(m, 0), fmt(e, 0))
        },
        R18 = {
          r <- sub[model == "m2 | mixed basins" & statistic == EFFECT_ORDER[1]][1]
          sprintf("model 2 on mixed-basin sample: $\\beta_1$ = %s (%s)", fmt(r$estimate), fmt(r$std_error))
        },
        R19 = {
          wi <- sub[statistic == paste0("within: ", EFFECT_ORDER[1])][1]
          be <- sub[statistic == paste0("between: ", EFFECT_ORDER[1])][1]
          wt <- sub[grepl("^Wald", statistic)][1]
          sprintf("within %s%s (%s); between %s%s (%s); Wald $p$ = %s",
                  fmt(wi$estimate), star_txt(wi$p_value), fmt(wi$std_error),
                  fmt(be$estimate), star_txt(be$p_value), fmt(be$std_error), fmt(wt$p_value, 4))
        },
        R20 = {
          be <- sub[model == "controls: all" & statistic == "between: phi"][1]
          gp <- sub[model == "controls: all" & grepl("^difference", statistic)][1]
          sprintf("all characteristics: between %s%s (%s); %s",
                  fmt(be$estimate), star_txt(be$p_value), fmt(be$std_error),
                  gsub("Wald p", "Wald $p$", gp$note))
        })
      lines <- c(lines, sprintf("(%s) & %s & \\multicolumn{4}{l}{%s} \\\\", cid, nm, txt))
    }
  }
  lines <- c(lines, "\\addlinespace")
}
lines <- c(lines[-length(lines)], "\\bottomrule", "\\end{tabular}%", "}",
           "% Notes (optional): PPML; standard errors clustered by level-5 basin in parentheses",
           "% (R15: Conley, 100 km). R16 reports randomization-inference p-values in brackets.",
           "% * p<0.1, ** p<0.05, *** p<0.01.",
           "\\end{table}")
writeLines(lines, OUT_TEX)

cat(sprintf("Collected %d of %d checks. Wrote:\n  %s\n  %s\n  %s\n", uniqueN(out$check_id), nrow(ck),
            OUT_CSV, OUT_TXT, OUT_TEX))
if (nrow(missing)) {
  cat("Not run yet:\n")
  print(missing[, .(check_id = id, check = short, script)], row.names = FALSE)
}
