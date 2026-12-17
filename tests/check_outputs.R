# ============================================================================
# tests/check_outputs.R
# Lightweight sanity checks for the generated outputs (reads CSV files only;
# does not re-fit any model).
# Run from the repository root:   Rscript tests/check_outputs.R
# ============================================================================

ok <- TRUE
check <- function(desc, cond) {
  passed <- isTRUE(cond)
  cat(sprintf("[%s] %s\n", if (passed) "PASS" else "FAIL", desc))
  if (!passed) ok <<- FALSE
}
near <- function(a, b, tol = 1e-3) abs(a - b) <= tol

tdir <- file.path("outputs", "tables")
rd <- function(f) read.csv(file.path(tdir, f), stringsAsFactors = FALSE)

## --- Study-level effect sizes ------------------------------------------------
es <- rd("effect_sizes.csv")
check("13 trials are present", nrow(es) == 13)
check("Risk ratios and CIs are positive and ordered",
      all(es$rr_low < es$rr & es$rr < es$rr_high, na.rm = TRUE))
check("log RR equals log(RR)", all(near(es$log_rr, log(es$rr))))
check("Variances of log RR are positive", all(es$var_log_rr > 0))
check("Random-effects weights sum to 100%", near(sum(es$weight_pct), 100, tol = 1e-2))
check("No missing values in effect sizes", all(stats::complete.cases(es)))

## --- Main pooled results ------------------------------------------------------
main <- rd("main_results.csv")
check("Main table has 4 pooled estimates", nrow(main) == 4)
rr <- main[1, ]   # RR, REML + Knapp-Hartung
check("Pooled RR is 0.49 (0.33-0.73)", near(rr$estimate, 0.489, 0.005) &&
        near(rr$ci_low, 0.330, 0.005) && near(rr$ci_high, 0.726, 0.005))
check("Pooled RR CI excludes the null", rr$ci_high < 1)
check("Prediction interval is wider than the CI and includes the null",
      rr$pi_low < rr$ci_low && rr$pi_high > rr$ci_high && rr$pi_low < 1 && rr$pi_high > 1)
check("Heterogeneity is high (I^2 > 90%, tau^2 > 0.2)",
      rr$I2 > 90 && rr$tau2 > 0.2)
check("Cochran's Q is significant (p < 0.001)", rr$Q_p < 0.001 && rr$Q_df == 12)
check("All p-values are probabilities", all(main$Q_p >= 0 & main$Q_p <= 1))
check("OR < 1 and RD < 0, in line with the RR",
      main$measure[3] == "Odds ratio (REML + Knapp-Hartung)" &&
        main$estimate[3] < 1 && main$estimate[3] > main$ci_high[3] * 0 &&
        main$estimate[4] < 0 && main$ci_high[4] < 0)

## --- Leave-one-out ------------------------------------------------------------
loo <- rd("leave_one_out.csv")
check("Leave-one-out has 13 rows", nrow(loo) == 13)
check("Leave-one-out RR stays between 0.40 and 0.60", all(loo$rr > 0.40 & loo$rr < 0.60))
check("Leave-one-out CI excludes the null for every omitted study",
      all(loo$ci_low < loo$rr & loo$rr < loo$ci_high) && all(loo$ci_high < 1))
check("Heterogeneity never drops below 85%", all(loo$I2 > 85))

## --- Meta-regression on absolute latitude ------------------------------------
coef_ab <- rd("meta_regression_coefficients.csv")
fit_ab  <- rd("meta_regression_fit.csv")
fv <- setNames(fit_ab$value, fit_ab$metric)
slope1  <- coef_ab[coef_ab$term == "Absolute latitude (per 1 degree)", ]
slope10 <- coef_ab[coef_ab$term == "Absolute latitude (per 10 degrees)", ]
check("Meta-regression coefficient table has 3 rows", nrow(coef_ab) == 3)
check("Per-10-degree log RR is 10 x per-degree log RR", near(slope10$log_rr, 10 * slope1$log_rr))
check("Latitude slope is negative and significant (p < 0.01)",
      slope1$log_rr < 0 && slope1$p < 0.01)
check("RR ratio per 10 degrees is 0.75 (0.62-0.90)",
      near(slope10$rr_ratio, 0.748, 0.005) &&
        near(slope10$rr_ratio_low, 0.624, 0.005) && near(slope10$rr_ratio_high, 0.895, 0.005))
check("Latitude explains most of the heterogeneity (R^2 > 70%)",
      fv[["R^2 (% of heterogeneity explained)"]] > 70)
check("Residual tau^2 is smaller than the overall tau^2",
      fv[["Residual tau^2"]] < rr$tau2 && fv[["Residual I^2 (%)"]] < rr$I2)
check("Knapp-Hartung F test agrees with the coefficient p-value",
      near(fv[["F p (Knapp-Hartung)"]], slope1$p, 1e-6))

lat <- rd("latitude_predictions.csv")
check("Latitude predictions cover 10-60 degrees in steps of 10",
      all(lat$ablat == seq(10, 60, 10)))
check("Predicted RR decreases monotonically with latitude",
      all(diff(lat$pred_rr) < 0))
check("Prediction CIs contain the fitted values",
      all(lat$ci_low < lat$pred_rr & lat$pred_rr < lat$ci_high))

## --- Subgroup analysis -------------------------------------------------------
sub <- rd("subgroup_alloc.csv")
sub_t <- rd("subgroup_alloc_test.csv")
check("Subgroup table has 3 allocation methods, k sums to 13",
      nrow(sub) == 3 && sum(sub$k) == 13)
check("Subgroup RRs fall inside their CIs",
      all(sub$ci_low < sub$rr & sub$rr < sub$ci_high))
check("Subgroup difference test is a 2-df chi-square test",
      sub_t$df == 2 && sub_t$p >= 0 && sub_t$p <= 1)

## --- Small-study effects -----------------------------------------------------
small <- rd("small_study_tests.csv")
egger <- small$p_value[grepl("Egger", small$test)]
begg  <- small$p_value[grepl("Begg", small$test)]
check("Egger's test p-value is in (0, 1)", length(egger) == 1 && egger > 0 && egger < 1)
check("Begg's test p-value is in (0, 1)", length(begg) == 1 && begg > 0 && begg < 1)
check("No strong evidence of small-study effects (both p > 0.05)",
      egger > 0.05 && begg > 0.05)
tf <- small[grepl("Trim-and-fill", small$test), ]
check("Trim-and-fill reports imputed studies and an adjusted RR",
      nrow(tf) == 1 && tf$value >= 0 && grepl("Adjusted pooled RR", tf$detail))

## --- Figures -----------------------------------------------------------------
figs <- c("fig1_forest_rr.png", "fig2_funnel_egger.png",
          "fig3_bubble_latitude.png", "fig4_leave_one_out.png")
for (f in figs) {
  p <- file.path("outputs", "figures", f)
  check(paste("Figure exists and is non-trivial:", f),
        file.exists(p) && file.info(p)$size > 20000)
}

cat(if (ok) "\nAll checks passed.\n" else "\nSome checks FAILED.\n")
if (!ok) quit(status = 1)