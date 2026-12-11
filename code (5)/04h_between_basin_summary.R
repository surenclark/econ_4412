# =============================================================================
# 04h_between_basin_summary.R -- Collect and summarise tests 7 and 8
# (04g_between_basin.R). Light: no estimation. Run on the LOGIN NODE after all
# tasks of 04g_between_basin.sh have finished:
#     Rscript code/04h_between_basin_summary.R
#
# For every leave-one-out sample it compares four numbers with the full sample:
#     model 2:  phi (non-EU downstream) and phi x EU pair
#     Mundlak:  between-basin and within-basin effect of phi
# and flags drops after which one of them loses significance at 5% or the
# between effect moves by more than 25%.
#
# Writes to output/regressions/between_basin/:
#   test7_loo_basin.csv      all basin parts combined (long format)
#   test7_loo_wide.csv       one row per dropped basin / border: the four numbers,
#                            their p-values, changes vs the full sample, flags
#   summary.txt              headline results for tests 7 and 8
#   loo_basins.png           between effect and model-2 phi after dropping each basin
#   loo_borders.png          the same for each border
#   table_loo_borders.tex    LaTeX: leave-one-border-out
#   table_east_west.tex      LaTeX: east vs west
# =============================================================================

suppressPackageStartupMessages(library(data.table))

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = normalizePath(getwd()))
NOK <- tolower(Sys.getenv("EXCLUDE_KOSTOLAC", unset = "0")) %in% c("1", "true", "yes")
DIR <- file.path(PROJECT_DIR, "output", "regressions", paste0("between_basin", if (NOK) "_no_kostolac" else ""))
read_if <- function(f) { p <- file.path(DIR, f); if (file.exists(p)) fread(p) else NULL }
options(width = 200)

SIG <- 0.05            # significance level for the flags
MOVE <- 0.25           # flag a between effect that moves by more than this share

base <- read_if("baseline.csv")
if (is.null(base)) stop("baseline.csv missing: task 1 of 04g_between_basin.sh has not finished.")

# The four headline numbers of one fit, as a one-row table.
KEYS <- list(m2_phi = c("m2", "pooled", "phi"), m2_phi_x_eu = c("m2", "pooled", "phi_x_internal"),
             between_phi = c("mundlak", "between", "phi"), within_phi = c("mundlak", "within", "phi"))
headline <- function(res) {
  out <- list()
  for (k in names(KEYS)) {
    r <- res[model == KEYS[[k]][1] & effect == KEYS[[k]][2] & term == KEYS[[k]][3]]
    out[[k]] <- if (nrow(r)) r$estimate[1] else NA_real_
    out[[paste0(k, "_se")]] <- if (nrow(r)) r$std_error[1] else NA_real_
    out[[paste0(k, "_p")]] <- if (nrow(r)) r$p[1] else NA_real_
  }
  w <- res[model == "mundlak" & !is.na(wald_p), wald_p]
  out$wald_p <- if (length(w)) w[1] else NA_real_
  as.data.table(out)
}
B <- headline(base)

# Wide table for a long leave-one-out file, one row per value of `by`.
widen <- function(long, by, kind) {
  if (is.null(long) || !nrow(long)) return(NULL)
  ic <- setdiff(names(long), c(by, "model", "effect", "term", "estimate", "std_error", "p",
                                      "pct_per_0.1", "n_obs", "n_exposed_fac", "wald_p"))
  w <- long[, cbind(headline(.SD), .SD[1, ic, with = FALSE]), by = by, .SDcols = setdiff(names(long), by)]
  w[, kind := kind]
  w[, between_change := between_phi / B$between_phi - 1]
  w[, `:=`(
    flag_between_insig = between_phi_p >= SIG & B$between_phi_p < SIG,
    flag_between_moves = abs(between_change) > MOVE,
    flag_m2_phi_insig  = m2_phi_p >= SIG & B$m2_phi_p < SIG,
    flag_m2_eu_insig   = m2_phi_x_eu_p >= SIG & B$m2_phi_x_eu_p < SIG)]
  w[, any_flag := flag_between_insig | flag_between_moves | flag_m2_phi_insig | flag_m2_eu_insig]
  w
}

# ---- combine basin parts -------------------------------------------------------
parts <- list.files(DIR, pattern = "^test7_loo_basin_part\\d+\\.csv$", full.names = TRUE)
loo_basin <- if (length(parts)) rbindlist(lapply(parts, fread), fill = TRUE) else NULL
if (!is.null(loo_basin)) fwrite(loo_basin, file.path(DIR, "test7_loo_basin.csv"))
basins <- read_if("test7_basins.csv")
loo_border <- read_if("test7_loo_border.csv")
t8 <- read_if("test8_east_west.csv")
t8c <- read_if("test8_counts.csv")

wb <- widen(loo_basin, "dropped_basin", "basin")
wd <- widen(loo_border, "dropped", "border")
wide <- rbindlist(list(wb, wd), fill = TRUE)
if (nrow(wide)) fwrite(wide, file.path(DIR, "test7_loo_wide.csv"))

# ---- summary text ---------------------------------------------------------------
fmt <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))
est <- function(b, se, p) sprintf("%s (%s)%s", fmt(b), fmt(se),
                                  ifelse(is.na(p), "", ifelse(p < .001, "***", ifelse(p < .01, "**",
                                         ifelse(p < .05, "*", ifelse(p < .1, ".", ""))))))
sink(file.path(DIR, "summary.txt"))
cat("Between-basin tests (04g / 04h)", if (NOK) "-- panel WITHOUT the Kostolac plants" else "", "\n\n")
cat("Full sample:\n")
cat(sprintf("  model 2: phi %s, phi x EU %s\n", est(B$m2_phi, B$m2_phi_se, B$m2_phi_p),
            est(B$m2_phi_x_eu, B$m2_phi_x_eu_se, B$m2_phi_x_eu_p)))
cat(sprintf("  Mundlak: between phi %s, within phi %s, Wald p (within = between) %s\n\n",
            est(B$between_phi, B$between_phi_se, B$between_phi_p),
            est(B$within_phi, B$within_phi_se, B$within_phi_p), fmt(B$wald_p, 4)))

report_loo <- function(w, label, id_col, desc_cols) {
  cat(strrep("=", 90), "\n", label, "\n", strrep("=", 90), "\n", sep = "")
  if (is.null(w) || !nrow(w)) { cat("  not run yet\n\n"); return(invisible()) }
  cat(sprintf("  %d samples. Between phi ranges from %s to %s (full sample %s).\n", nrow(w),
              fmt(min(w$between_phi, na.rm = TRUE)), fmt(max(w$between_phi, na.rm = TRUE)), fmt(B$between_phi)))
  cat(sprintf("  Model-2 phi ranges from %s to %s (full sample %s); phi x EU from %s to %s (full %s).\n",
              fmt(min(w$m2_phi, na.rm = TRUE)), fmt(max(w$m2_phi, na.rm = TRUE)), fmt(B$m2_phi),
              fmt(min(w$m2_phi_x_eu, na.rm = TRUE)), fmt(max(w$m2_phi_x_eu, na.rm = TRUE)), fmt(B$m2_phi_x_eu)))
  cat(sprintf("  Drops after which (at %.0f%%): between phi insignificant %d; between phi moves > %.0f%% %d;\n",
              100 * SIG, sum(w$flag_between_insig, na.rm = TRUE), 100 * MOVE, sum(w$flag_between_moves, na.rm = TRUE)))
  cat(sprintf("    model-2 phi insignificant %d; model-2 phi x EU insignificant %d.\n",
              sum(w$flag_m2_phi_insig, na.rm = TRUE), sum(w$flag_m2_eu_insig, na.rm = TRUE)))
  w <- copy(w)[order(between_phi)]
  cols <- c(id_col, desc_cols, "between_phi", "between_phi_p", "between_change", "within_phi",
            "m2_phi", "m2_phi_p", "m2_phi_x_eu", "m2_phi_x_eu_p", "wald_p", "any_flag")
  show_dt <- function(x) {
    x <- x[, ..cols]
    for (v in names(x)) if (is.numeric(x[[v]]) && !is.integer(x[[v]]))
      set(x, j = v, value = if (grepl("_p$", v)) signif(x[[v]], 3) else round(x[[v]], 3))
    print(x, row.names = FALSE)
  }
  if (nrow(w) <= 40) { cat("\n  All samples, sorted by the between effect:\n"); show_dt(w) }
  else {
    cat("\n  10 samples with the smallest between effect:\n"); show_dt(head(w, 10))
    cat("\n  10 samples with the largest between effect:\n"); show_dt(tail(w, 10))
    if (any(w$any_flag, na.rm = TRUE)) { cat("\n  All flagged samples:\n"); show_dt(w[any_flag == TRUE]) }
  }
  cat("\n")
}
report_loo(wd, "TEST 7b: leave one border out", "dropped", c("facilities_dropped", "exposed_dropped", "exposed_non_eu_dropped"))
report_loo(wb, "TEST 7a: leave one basin out", "dropped_basin", c("basin_exposed", "basin_exposed_non_eu", "basin_countries", "basin_borders"))
if (!is.null(basins) && !is.null(wb)) {
  miss <- setdiff(basins$basin_l5, wb$dropped_basin)
  if (length(miss)) cat(sprintf("  %d basins not estimated yet (tasks unfinished or fits failed): %s\n\n",
                                length(miss), paste(head(miss, 30), collapse = ", ")))
}

cat(strrep("=", 90), "\nTEST 8: east vs west\n", strrep("=", 90), "\n", sep = "")
if (is.null(t8)) cat("  not run yet\n") else {
  if (!is.null(t8c)) { cat("Exposed facilities by region:\n"); print(t8c, row.names = FALSE) }
  cat("\n8a. Model 2 with region interactions:\n")
  print(t8[part == "8a pooled with region interactions",
           .(region, effect, term, estimate = round(estimate, 3), se = round(std_error, 3), p = signif(p, 3))],
        row.names = FALSE)
  cat("\n8b. Separate regions:\n")
  print(t8[part == "8b separate regions",
           .(region, model, effect, term, estimate = round(estimate, 3), se = round(std_error, 3), p = signif(p, 3),
             n_obs, n_exposed_fac)], row.names = FALSE)
}
sink()

# ---- figures --------------------------------------------------------------------
INK <- "#191919"; INK2 <- "#666666"; MARK <- "#257de0"; FLAG <- "#d03b3b"; BAND <- "#e8eef7"
loo_plot <- function(w, file, labels = NULL, title) {
  if (is.null(w) || !nrow(w)) return(invisible())
  w <- copy(w)[order(between_phi)]
  n <- nrow(w)
  png(file.path(DIR, file), width = 1800, height = 900 + 18 * max(0, n - 40), res = 170)
  par(mfrow = c(1, 2), mar = c(3, if (is.null(labels)) 3 else 9, 3.2, 1), oma = c(1.6, 0, 0, 0), family = "sans",
      col.axis = INK2, fg = "#bbbbbb")
  for (k in c("between_phi", "m2_phi")) {
    b <- w[[k]]; se <- w[[paste0(k, "_se")]]; b0 <- B[[k]]; se0 <- B[[paste0(k, "_se")]]
    lo <- b - 1.96 * se; hi <- b + 1.96 * se
    xl <- range(c(lo, hi, 0, b0 - 1.96 * se0, b0 + 1.96 * se0), na.rm = TRUE)
    plot(NA, xlim = xl, ylim = c(0.5, n + 0.5), yaxt = "n", xlab = "", ylab = "", bty = "n")
    rect(b0 - 1.96 * se0, 0, b0 + 1.96 * se0, n + 1, col = BAND, border = NA)
    abline(v = b0, col = INK2, lwd = 1.2); abline(v = 0, col = INK, lwd = 0.8, lty = 2)
    col <- ifelse(w$any_flag %in% TRUE, FLAG, MARK)
    segments(lo, seq_len(n), hi, seq_len(n), col = col, lwd = 1.2)
    points(b, seq_len(n), pch = 19, cex = 0.7, col = col)
    if (!is.null(labels)) axis(2, at = seq_len(n), labels = w[[labels]], las = 1, cex.axis = 0.75, tick = FALSE)
    title(main = if (k == "between_phi") "Between-basin effect of phi (Mundlak)" else "Model 2: phi (non-EU downstream)",
          cex.main = 0.95, font.main = 1, col.main = INK, line = 1.6)
    mtext("estimate with 95% CI; line and band = full sample", side = 3, line = 0.5, cex = 0.7, col = INK2)
  }
  mtext(title, side = 1, outer = TRUE, line = 0.4, cex = 0.8, col = INK2)
  dev.off()
}
loo_plot(wb, "loo_basins.png", NULL, "Each row drops one basin with exposed facilities; red = flagged")
loo_plot(wd, "loo_borders.png", "dropped", "Each row drops one border pair (all its facilities); red = flagged")

# ---- LaTeX tables ---------------------------------------------------------------
stars <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "^{***}", ifelse(p < .01, "^{**}",
                     ifelse(p < .05, "^{*}", ifelse(p < .1, "^{\\dagger}", "")))))
cc <- function(b, p) ifelse(is.na(b), "--", sprintf("$%s%s$", fmt(b), stars(p)))
sc <- function(se) ifelse(is.na(se), "", sprintf("(%s)", fmt(se)))
pfmt <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "$<$0.001", fmt(p)))
row2 <- function(lab, h) c(
  sprintf("%s & %s & %s & %s & %s & %s \\\\", lab, cc(h$m2_phi, h$m2_phi_p), cc(h$m2_phi_x_eu, h$m2_phi_x_eu_p),
          cc(h$between_phi, h$between_phi_p), cc(h$within_phi, h$within_phi_p), pfmt(h$wald_p)),
  sprintf(" & %s & %s & %s & %s & \\\\", sc(h$m2_phi_se), sc(h$m2_phi_x_eu_se), sc(h$between_phi_se), sc(h$within_phi_se)))
head_tex <- function(caption, label) c(
  "\\begin{table}[htbp]", "\\centering", sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
  "\\small", "\\begin{tabular}{lccccc}", "\\toprule",
  " & \\multicolumn{2}{c}{Model 2} & \\multicolumn{2}{c}{Mundlak} & Wald $p$ \\\\",
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
  "Sample & $\\varphi$ & $\\varphi \\times$ EU pair & Between $\\varphi$ & Within $\\varphi$ & (within = between) \\\\",
  "\\midrule")
foot_tex <- c("\\bottomrule", "\\end{tabular}",
  "% Notes (optional): PPML, standard errors clustered by level-5 basin in parentheses.",
  "% dagger p<0.1, * p<0.05, ** p<0.01, *** p<0.001.", "\\end{table}")
tex_safe <- function(x) gsub("_", "\\\\_", x)

if (!is.null(wd) && nrow(wd)) {
  L <- c(head_tex("Leave one border out", "tab:loo_borders"), row2("Full sample", B), "\\addlinespace")
  for (i in seq_len(nrow(wd))) L <- c(L, row2(paste("Without", tex_safe(wd$dropped[i])), wd[i]))
  writeLines(c(L, foot_tex), file.path(DIR, "table_loo_borders.tex"))
}
if (!is.null(t8)) {
  h8 <- function(rg) {
    s <- t8[part == "8b separate regions" & region == rg]
    if (!nrow(s)) return(NULL)
    headline(s)
  }
  L <- c(head_tex("Free-riding by region", "tab:east_west"), row2("Full sample", B), "\\addlinespace")
  for (rg in c("west", "east")) { h <- h8(rg); if (!is.null(h)) L <- c(L, row2(tools::toTitleCase(rg), h)) }
  dz <- t8[part == "8b separate regions" & grepl("^east - west", region)]
  if (nrow(dz)) {
    hd <- headline(dz)
    hd$wald_p <- NA
    L <- c(L, "\\addlinespace", row2("East $-$ west", hd))
  }
  wt <- t8[part == "8a pooled with region interactions" & grepl("^Wald", effect)]
  if (nrow(wt)) L <- c(L, "\\addlinespace",
    sprintf("\\multicolumn{6}{l}{\\footnotesize Model 2 with region interactions: joint test of no regional difference, $p$ = %s} \\\\",
            fmt(wt$p[1], 4)))
  writeLines(c(L, foot_tex), file.path(DIR, "table_east_west.tex"))
}

cat(readLines(file.path(DIR, "summary.txt")), sep = "\n")
cat("\nWrote to", DIR, ":\n  test7_loo_basin.csv, test7_loo_wide.csv, summary.txt, loo_basins.png, loo_borders.png,",
    "table_loo_borders.tex, table_east_west.tex\n")
