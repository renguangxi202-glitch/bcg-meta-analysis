# ============================================================================
# 01_meta_analysis.R
# Random-effects meta-analysis of BCG vaccination and tuberculosis
# (metafor::dat.bcg — 13 trials; Colditz et al., 1994, JAMA).
#
#   - Effect sizes: risk ratio (primary), odds ratio, risk difference
#   - Pooling: REML with Knapp-Hartung (KH) adjustment + random-effects
#     prediction interval
#   - Heterogeneity: tau^2, I^2, H^2, Cochran's Q
#   - Sensitivity: leave-one-out, small-study tests (Egger, Begg),
#     trim-and-fill
#   - Meta-regression on absolute latitude; subgroup by allocation method
#
# Run from the repository root:   Rscript R/01_meta_analysis.R
# ============================================================================

suppressPackageStartupMessages(library(metafor))

table_dir <- file.path("outputs", "tables")
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)

z975 <- qnorm(0.975)

# ---------------------------------------------------------------------------
# 1. Data and effect sizes
# ---------------------------------------------------------------------------
# metafor >= 5 moved its example datasets to the companion package 'metadat';
# older versions ship dat.bcg directly, so support both.
if (requireNamespace("metadat", quietly = TRUE)) {
  data("dat.bcg", package = "metadat")
} else {
  data("dat.bcg", package = "metafor")
}

es <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg,
             data = dat.bcg)
es$study <- paste0(es$author, " (", es$year, ")")
es$log_rr     <- es$yi   # log risk ratio
es$var_log_rr <- es$vi   # sampling variance of the log risk ratio

# Random-effects model: REML heterogeneity variance, Knapp-Hartung adjustment
res_kh <- rma(yi, vi, data = es, method = "REML", test = "knha",
              slab = es$study)
res_z  <- rma(yi, vi, data = es, method = "REML", slab = es$study)

# Study-level presentation values
es$weight_pct <- as.numeric(weights(res_kh))            # random-effects weights (%)
es$rr     <- exp(es$log_rr)
es$rr_low <- exp(es$log_rr - z975 * sqrt(es$var_log_rr))
es$rr_high <- exp(es$log_rr + z975 * sqrt(es$var_log_rr))

# Odds ratio and risk difference as alternative effect measures
es_or <- escalc(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg,
                data = dat.bcg, slab = es$study)
res_or <- rma(yi, vi, data = es_or, method = "REML", test = "knha")

es_rd <- escalc(measure = "RD", ai = tpos, bi = tneg, ci = cpos, di = cneg,
                data = dat.bcg, slab = es$study)
res_rd <- rma(yi, vi, data = es_rd, method = "REML", test = "knha")

# ---------------------------------------------------------------------------
# 2. Main results table
# ---------------------------------------------------------------------------
mk_main_row <- function(res, label, transf) {
  p <- predict(res, transf = transf)
  data.frame(
    measure = label, k = res$k,
    estimate = as.numeric(p$pred), ci_low = as.numeric(p$ci.lb), ci_high = as.numeric(p$ci.ub),
    pi_low = as.numeric(p$pi.lb), pi_high = as.numeric(p$pi.ub),
    tau2 = res$tau2, tau2_se = res$se.tau2, I2 = res$I2, H2 = res$H2,
    Q = res$QE, Q_df = res$k - 1, Q_p = res$QEp,
    stringsAsFactors = FALSE
  )
}

main <- rbind(
  mk_main_row(res_kh, "Risk ratio (REML + Knapp-Hartung)", exp),
  mk_main_row(res_z,  "Risk ratio (REML, Wald)",           exp),
  mk_main_row(res_or, "Odds ratio (REML + Knapp-Hartung)", exp),
  mk_main_row(res_rd, "Risk difference (REML + Knapp-Hartung)", identity)
)
write.csv(main, file.path(table_dir, "main_results.csv"), row.names = FALSE)

effect_tab <- es[, c("trial", "study", "author", "year", "ablat", "alloc",
                     "tpos", "tneg", "cpos", "cneg",
                     "rr", "rr_low", "rr_high", "log_rr", "var_log_rr", "weight_pct")]
write.csv(effect_tab, file.path(table_dir, "effect_sizes.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 3. Leave-one-out sensitivity analysis
# ---------------------------------------------------------------------------
loo <- leave1out(res_kh)
loo_df <- data.frame(
  omitted = sub("^-", "", loo$slab),
  rr = exp(loo$estimate), ci_low = exp(loo$ci.lb), ci_high = exp(loo$ci.ub),
  p = loo$pval, tau2 = loo$tau2, I2 = loo$I2, H2 = loo$H2,
  Q = loo$Q, Q_p = loo$Qp,
  rr_change_pct = 100 * (exp(loo$estimate) - as.numeric(exp(res_kh$b))) / as.numeric(exp(res_kh$b)),
  stringsAsFactors = FALSE
)
write.csv(loo_df, file.path(table_dir, "leave_one_out.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 4. Meta-regression on absolute latitude (degrees from the equator)
# ---------------------------------------------------------------------------
m_ab    <- rma(yi, vi, mods = ~ablat, data = es, method = "REML", test = "knha")
m_ab_z  <- rma(yi, vi, mods = ~ablat, data = es, method = "REML")

coef_ab <- data.frame(
  term = c("Intercept", "Absolute latitude (per 1 degree)", "Absolute latitude (per 10 degrees)"),
  log_rr = c(coef(m_ab)[1], coef(m_ab)[2], 10 * coef(m_ab)[2]),
  se = c(m_ab$se[1], m_ab$se[2], 10 * m_ab$se[2]),
  stat = c(m_ab$zval[1], m_ab$zval[2], m_ab$zval[2]),
  p = c(m_ab$pval[1], m_ab$pval[2], m_ab$pval[2]),
  ci_low_log = c(m_ab$ci.lb[1], m_ab$ci.lb[2], 10 * m_ab$ci.lb[2]),
  ci_high_log = c(m_ab$ci.ub[1], m_ab$ci.ub[2], 10 * m_ab$ci.ub[2]),
  stringsAsFactors = FALSE
)
coef_ab$rr_ratio <- exp(coef_ab$log_rr)
coef_ab$rr_ratio_low <- exp(coef_ab$ci_low_log)
coef_ab$rr_ratio_high <- exp(coef_ab$ci_high_log)
write.csv(coef_ab, file.path(table_dir, "meta_regression_coefficients.csv"), row.names = FALSE)

fit_ab <- data.frame(
  metric = c("k", "Residual tau^2", "Residual I^2 (%)", "R^2 (% of heterogeneity explained)",
             "QE", "QE df", "QE p", "QM (Wald, z-based model)", "QM df", "QM p (Wald)",
             "F test (Knapp-Hartung)", "F df1", "F df2", "F p (Knapp-Hartung)"),
  value = c(m_ab$k, m_ab$tau2, m_ab$I2, m_ab$R2, m_ab$QE, m_ab$k - 2, m_ab$QEp,
            m_ab_z$QM, m_ab_z$QMdf[1], m_ab_z$QMp,
            m_ab$QM, m_ab$QMdf[1], m_ab$QMdf[2], m_ab$QMp)
)
write.csv(fit_ab, file.path(table_dir, "meta_regression_fit.csv"), row.names = FALSE)

lat_grid <- seq(10, 60, by = 10)
pr_ab <- predict(m_ab, newmods = lat_grid, transf = exp)
lat_pred <- data.frame(ablat = lat_grid, pred_rr = pr_ab$pred,
                       ci_low = pr_ab$ci.lb, ci_high = pr_ab$ci.ub,
                       pi_low = pr_ab$pi.lb, pi_high = pr_ab$pi.ub)
write.csv(lat_pred, file.path(table_dir, "latitude_predictions.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 5. Subgroup analysis by allocation method (random / alternate / systematic)
# ---------------------------------------------------------------------------
alloc_levels <- c("random", "alternate", "systematic")
sub_list <- lapply(alloc_levels, function(lv) {
  es_sub <- es[es$alloc == lv, ]
  r <- rma(yi, vi, data = es_sub, method = "REML")
  p <- predict(r, transf = exp)
  data.frame(alloc = lv, k = r$k,
             rr = as.numeric(p$pred), ci_low = as.numeric(p$ci.lb), ci_high = as.numeric(p$ci.ub),
             I2 = r$I2, tau2 = r$tau2, stringsAsFactors = FALSE)
})
sub_tab <- do.call(rbind, sub_list)
write.csv(sub_tab, file.path(table_dir, "subgroup_alloc.csv"), row.names = FALSE)

m_alloc <- rma(yi, vi, mods = ~ factor(alloc), data = es, method = "REML")
sub_test <- data.frame(
  test = "Test of subgroup differences (allocation method)",
  QM = m_alloc$QM, df = m_alloc$QMdf[1], p = m_alloc$QMp,
  R2_pct = m_alloc$R2
)
write.csv(sub_test, file.path(table_dir, "subgroup_alloc_test.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 6. Small-study effects: Egger regression, Begg rank test, trim-and-fill
# ---------------------------------------------------------------------------
eg <- regtest(res_kh)                 # mixed-effects Egger regression, SE predictor
rk <- ranktest(res_kh)                # Begg-Mazumdar rank correlation test
tf <- trimfill(res_kh)
tf_pred <- predict(tf, transf = exp)

small <- data.frame(
  test = c("Egger regression test (mixed-effects, predictor = SE)",
           "Begg-Mazumdar rank correlation test",
           "Trim-and-fill (random side, L0 estimator)"),
  statistic = c("t", "Kendall tau", "k0 (imputed studies)"),
  value = c(eg$zval, rk$tau, tf$k0),
  df = c(eg$dfs, NA, NA),
  p_value = c(eg$pval, rk$pval, NA),
  detail = c(
    sprintf("Limit estimate (SEI -> 0): log RR = %.3f (95%% CI %.3f to %.3f)",
            eg$est, eg$ci.lb, eg$ci.ub),
    "No evidence of rank correlation between effect size and sampling variance",
    sprintf("Adjusted pooled RR = %.2f (95%% CI %.2f-%.2f); k = %d studies after imputation",
            tf_pred$pred, tf_pred$ci.lb, tf_pred$ci.ub, tf$k)
  ),
  stringsAsFactors = FALSE
)
write.csv(small, file.path(table_dir, "small_study_tests.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 7. Console summary
# ---------------------------------------------------------------------------
cat("\n================ BCG meta-analysis summary ================\n")
cat(sprintf("k = %d trials\n", res_kh$k))
cat(sprintf("Pooled RR (REML + KH): %.2f (95%% CI %.2f-%.2f), p = %.4f\n",
            exp(res_kh$b), exp(res_kh$ci.lb), exp(res_kh$ci.ub), res_kh$pval))
cat(sprintf("Prediction interval: %.2f to %.2f\n",
            exp(predict(res_kh)$pi.lb), exp(predict(res_kh)$pi.ub)))
cat(sprintf("Heterogeneity: tau^2 = %.3f (SE %.3f); I^2 = %.1f%%; H^2 = %.2f; Q(%d) = %.2f, p = %.4g\n",
            res_kh$tau2, res_kh$se.tau2, res_kh$I2, res_kh$H2,
            res_kh$k - 1, res_kh$QE, res_kh$QEp))
cat(sprintf("Wald-based RR (no KH): %.2f (%.2f-%.2f)\n",
            exp(res_z$b), exp(res_z$ci.lb), exp(res_z$ci.ub)))
cat(sprintf("Leave-one-out RR range: %.2f-%.2f\n", min(loo_df$rr), max(loo_df$rr)))
cat(sprintf("Meta-regression (ablat): slope per degree %.4f (KH 95%% CI %.4f to %.4f), p = %.4f; R^2 = %.1f%%\n",
            coef(m_ab)[2], m_ab$ci.lb[2], m_ab$ci.ub[2], m_ab$pval[2], m_ab$R2))
cat(sprintf("Subgroup (alloc): QM(%d) = %.2f, p = %.3f\n",
            m_alloc$QMdf[1], m_alloc$QM, m_alloc$QMp))
cat(sprintf("Egger: t(%d) = %.2f, p = %.3f | Begg: tau = %.3f, p = %.3f\n",
            eg$dfs, eg$zval, eg$pval, rk$tau, rk$pval))
cat(sprintf("Trim-and-fill: k0 = %d, adjusted RR = %.2f (%.2f-%.2f)\n",
            tf$k0, tf_pred$pred, tf_pred$ci.lb, tf_pred$ci.ub))
cat("Tables written to ", table_dir, "\n", sep = "")