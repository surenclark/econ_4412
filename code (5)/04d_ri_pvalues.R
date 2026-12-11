# =============================================================================
# 04d_ri_pvalues.R -- Combine the randomization-inference draws into p-values.
#
# Light (no estimation): run on the login node after the 04c_ri.sh array
# has finished and after 04_regressions.R has written key_effects.csv:
#     Rscript code/04d_ri_pvalues.R
#
# For each model and key term:
#     p_RI = (1 + #{draws with |b_placebo| >= |b_actual|}) / (1 + #draws)
# i.e. the two-sided share of placebo assignments that produce a coefficient
# at least as large as the real one (the +1 counts the actual assignment, the
# usual finite-sample correction). Shown next to the clustered p-value.
#
# This is check R16 of the write-up table (labels from CHECKS in models_spec.R).
#
# Writes output/regressions/ri_pvalues.csv (with check_id, model_label and
# term_label columns) and, per model, output/regressions/ri_null_<model>.png
# (placebo distribution vs actual estimate, titled with the model label).
# =============================================================================

suppressPackageStartupMessages(library(data.table))

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = normalizePath(getwd()))
source(file.path(PROJECT_DIR, "code", "models_spec.R"))   # labels only; no estimation
# With EXCLUDE_KOSTOLAC=1: draws from output/ri_no_kostolac, actual estimates and
# output in output/regressions/no_kostolac (written by 04i_no_kostolac.sh).
RI_DIR  <- file.path(PROJECT_DIR, "output", paste0("ri", NOK_SUFFIX, RI_SUFFIX))
REG_DIR <- file.path(PROJECT_DIR, "output", "regressions", if (EXCLUDE_KOSTOLAC) "no_kostolac" else "")

files <- list.files(RI_DIR, pattern = "^draws_task_\\d+\\.csv$", full.names = TRUE)
if (!length(files)) stop("No draw files in ", RI_DIR, "; run 04c_ri.sh first",
                         if (EXCLUDE_KOSTOLAC) " (with EXCLUDE_KOSTOLAC=1)" else "", ".")
draws <- rbindlist(lapply(files, fread))
# Actual estimates: from the main run, or (RI_SAMPLE other than "all") from the
# same restricted sample, estimated by task 1 of 04c.
key <- if (RI_SAMPLE == "all") fread(file.path(REG_DIR, "key_effects.csv")) else {
  f <- file.path(RI_DIR, "actual_key_effects.csv")
  if (!file.exists(f)) stop(f, " missing: task 1 of the 04c run with RI_SAMPLE=", RI_SAMPLE, " has not finished.")
  fread(f)
}
if (RI_SAMPLE != "all") cat("RI sample:", RI_SAMPLE, "(", RI_SAMPLE_EXPR, ")\n")

cat(sprintf("Read %d task files: %s draws per model (unconverged draws kept; %d flagged)\n",
            length(files), paste(draws[, uniqueN(paste(task, draw)), by = model][, paste(model, V1, sep = "=")],
                                 collapse = ", "),
            draws[converged == FALSE, uniqueN(paste(task, draw, model))]))

ri <- draws[, .(n_draws = .N, null_mean = mean(estimate), null_median = median(estimate), null_sd = sd(estimate),
                null_q025 = quantile(estimate, 0.025), null_q975 = quantile(estimate, 0.975),
                placebo = list(estimate)), by = .(model, term)]
ri <- merge(key[, .(model, term, estimate, std_error, p_cluster)], ri, by = c("model", "term"))
ri[, n_as_large := mapply(function(b, pl) sum(abs(pl) >= abs(b)), estimate, placebo)]
ri[, p_ri := (1 + n_as_large) / (1 + n_draws)]
out <- ri[, .(check_id = check_id("ri"), check_description = label_of("ri", long = TRUE),
              model, model_label = label_of(model), term, term_label = term_label(term), estimate, pct_effect = 100 * (exp(estimate) - 1), std_error, p_cluster,
              p_ri, n_draws, n_as_large, null_mean, null_median, null_sd, null_q025, null_q975)]
setorder(out, model, term)
fwrite(out, file.path(REG_DIR, paste0("ri_pvalues", RI_SUFFIX, ".csv")))
cat("\n", label_of("ri", long = TRUE), "\n", sep = "")
print(out[, .(model = model_label, term = term_label, estimate = round(estimate, 3), p_cluster = signif(p_cluster, 3),
              p_ri = signif(p_ri, 3), n_draws, null_mean = round(null_mean, 3))])

# Placebo distributions, one figure per model, one panel per term.
for (mdl in unique(ri$model)) {
  sub <- ri[model == mdl]
  png(file.path(REG_DIR, sprintf("ri_null_%s%s.png", mdl, RI_SUFFIX)),
      width = 520 * nrow(sub), height = 460, res = 110)
  par(mfrow = c(1, nrow(sub)), mar = c(4.2, 3.2, 5.2, 1), oma = c(0, 0, 1.6, 0), family = "sans")
  for (i in seq_len(nrow(sub))) {
    pl <- sub$placebo[[i]]; b <- sub$estimate[i]
    rng <- range(c(pl, b, -b))
    hist(pl, breaks = 40, xlim = rng, col = "#c9d6e3", border = "white",
         main = "", xlab = sprintf("placebo estimates (n = %d)", length(pl)), ylab = "")
    abline(v = b, col = "#b5532a", lwd = 2.5)
    abline(v = -b, col = "#b5532a", lwd = 1.2, lty = 2)
    title(main = sprintf("%s\n%s", label_of(mdl), term_label(sub$term[i])), line = 1.8, cex.main = 0.85)
    mtext(sprintf("actual = %.3f   p_RI = %.3f   p_cluster = %.3f", b, sub$p_ri[i], sub$p_cluster[i]),
          side = 3, line = 0.5, cex = 0.72)
  }
  mtext(sprintf("(%s) Randomization inference: %s", check_id("ri"), label_of(mdl)),
        outer = TRUE, side = 3, line = 0.2, cex = 0.9, font = 2)
  dev.off()
}
cat(sprintf("Wrote ri_pvalues%s.csv and ri_null_<model>%s.png to %s\n", RI_SUFFIX, RI_SUFFIX, REG_DIR))
