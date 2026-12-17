# ============================================================================
# 02_figures.R
# Publication-ready figures for the BCG meta-analysis:
#   fig1: forest plot (study-level and pooled risk ratios + prediction interval)
#   fig2: funnel plot with pseudo 95% limits and small-study test results
#   fig3: bubble plot of the meta-regression on absolute latitude
#   fig4: leave-one-out sensitivity analysis
# Run from the repository root:   Rscript R/02_figures.R
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(metafor)
})

table_dir <- file.path("outputs", "tables")
fig_dir   <- file.path("outputs", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

pal <- c(navy = "#1b3a5c", teal = "#2a9d8f", gold = "#e9c46a",
         coral = "#e76f51", slate = "#6c7a89")

theme_portfolio <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 2),
      plot.subtitle    = element_text(colour = "grey30", lineheight = 1.15),
      plot.caption     = element_text(colour = "grey45", size = base_size - 2.5),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.4),
      legend.position  = "bottom",
      strip.text       = element_text(face = "bold")
    )
}

fmt_ci <- function(est, lo, hi, d = 2) {
  sprintf(paste0("%.", d, "f (%.", d, "f-%.", d, "f)"), est, lo, hi)
}

es     <- read.csv(file.path(table_dir, "effect_sizes.csv"), stringsAsFactors = FALSE)
main   <- read.csv(file.path(table_dir, "main_results.csv"), stringsAsFactors = FALSE)
m01    <- main[1, ]   # Risk ratio, REML + Knapp-Hartung
loo    <- read.csv(file.path(table_dir, "leave_one_out.csv"), stringsAsFactors = FALSE)
fit_ab <- read.csv(file.path(table_dir, "meta_regression_fit.csv"), stringsAsFactors = FALSE)
coef_ab <- read.csv(file.path(table_dir, "meta_regression_coefficients.csv"), stringsAsFactors = FALSE)

# ---------------------------------------------------------------------------
# Figure 1: forest plot
# ---------------------------------------------------------------------------
es <- es[order(es$trial), ]
st <- data.frame(
  label = es$study, rr = es$rr, low = es$rr_low, high = es$rr_high,
  type = "study", weight = es$weight_pct,
  lab = sprintf("%.2f (%.2f-%.2f)   %4.1f%%", es$rr, es$rr_low, es$rr_high, es$weight_pct),
  stringsAsFactors = FALSE
)
pl <- data.frame(
  label = "Random-effects model (REML + KH)", rr = m01$estimate,
  low = m01$ci_low, high = m01$ci_high, type = "pooled", weight = NA,
  lab = fmt_ci(m01$estimate, m01$ci_low, m01$ci_high), stringsAsFactors = FALSE
)
pi_row <- data.frame(
  label = "Prediction interval", rr = NA, low = m01$pi_low, high = m01$pi_high,
  type = "pi", weight = NA,
  lab = sprintf("%.2f-%.2f", m01$pi_low, m01$pi_high), stringsAsFactors = FALSE
)
forest_df <- rbind(st, pl, pi_row)
# Explicit numeric y positions so the plot and text panels share identical
# row coordinates (first row = top = highest y value).
forest_df$y      <- rev(seq_len(nrow(forest_df)))
forest_y_breaks  <- forest_df$y
forest_y_labels  <- forest_df$label
forest_ylim      <- c(min(forest_df$y) - 0.7, max(forest_df$y) + 0.7)
pooled_lab       <- fmt_ci(m01$estimate, m01$ci_low, m01$ci_high)
forest_df$lab[forest_df$type == "pooled"] <- paste0(pooled_lab, "        ")   # align with weight column

p_left <- ggplot(forest_df, aes(x = rr, y = y)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55") +
  geom_errorbar(data = forest_df[forest_df$type == "study", ],
                aes(xmin = low, xmax = high), width = 0.28,
                orientation = "y", colour = "grey35", linewidth = 0.5) +
  geom_point(data = forest_df[forest_df$type == "study", ],
             aes(size = weight), shape = 22, fill = pal[["navy"]],
             colour = "white", stroke = 0.4) +
  geom_errorbar(data = forest_df[forest_df$type == "pooled", ],
                aes(xmin = low, xmax = high), width = 0.34,
                orientation = "y", colour = pal[["navy"]], linewidth = 0.9) +
  geom_point(data = forest_df[forest_df$type == "pooled", ],
             shape = 23, size = 5.5, fill = pal[["teal"]], colour = pal[["navy"]], stroke = 0.6) +
  geom_errorbar(data = forest_df[forest_df$type == "pi", ],
                aes(xmin = low, xmax = high), width = 0.34,
                orientation = "y", colour = pal[["coral"]], linewidth = 0.7, linetype = "dashed") +
  scale_size_area(max_size = 4.4, guide = "none") +
  scale_y_continuous(breaks = forest_y_breaks, labels = forest_y_labels,
                     limits = forest_ylim, expand = c(0, 0)) +
  scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4),
                labels = c("0.10", "0.25", "0.50", "1.00", "2.00", "4.00"),
                limits = c(0.10, 7)) +
  labs(title = "BCG vaccination and tuberculosis: random-effects meta-analysis",
       subtitle = sprintf(paste0("Pooled risk ratio %.2f (95%% CI %.2f-%.2f), p = %.4f; prediction interval %.2f-%.2f.\n",
                                 "I\u00b2 = %.1f%%; tau\u00b2 = %.3f; REML + Knapp-Hartung; square area proportional to study weight."),
                          m01$estimate, m01$ci_low, m01$ci_high, 0.0019,
                          m01$pi_low, m01$pi_high, m01$I2, m01$tau2),
       x = "Risk ratio (95% CI), log scale", y = NULL) +
  theme_portfolio(base_size = 11.5) +
  theme(panel.grid.major.y = element_blank())

p_right <- ggplot(forest_df, aes(x = 0, y = y, label = lab)) +
  geom_text(size = 3.3, colour = "grey15") +
  scale_y_continuous(limits = forest_ylim, expand = c(0, 0)) +
  scale_x_continuous(limits = c(-0.6, 0.6)) +
  labs(title = "RR (95% CI)   Weight", x = NULL, y = NULL) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 10.5, hjust = 0.5),
        plot.margin = margin(t = 5.5, r = 4, b = 4, l = 4))

fig1 <- p_left + p_right + plot_layout(widths = c(3.5, 1.3))
ggsave(file.path(fig_dir, "fig1_forest_rr.png"), fig1,
       width = 11, height = 6.9, dpi = 220, bg = "white")

# ---------------------------------------------------------------------------
# Figure 2: funnel plot
# ---------------------------------------------------------------------------
es$sei <- sqrt(es$var_log_rr)
b_pool <- log(m01$estimate)
se_grid <- seq(0, max(es$sei) * 1.05, length.out = 200)
funnel_band <- data.frame(sei = se_grid,
                          lo = exp(b_pool - qnorm(0.975) * se_grid),
                          hi = exp(b_pool + qnorm(0.975) * se_grid))
eg_p <- 0.4511967   # see outputs/tables/small_study_tests.csv

fig2 <- ggplot(es, aes(x = rr, y = sei)) +
  geom_ribbon(data = funnel_band, aes(xmin = lo, xmax = hi, y = sei),
              inherit.aes = FALSE, fill = "grey84") +
  geom_vline(xintercept = m01$estimate, linetype = "dashed", colour = "grey35") +
  geom_point(aes(size = weight_pct), shape = 21, fill = pal[["navy"]],
             colour = "white", stroke = 0.4, alpha = 0.95) +
  scale_size_area(max_size = 7.5, guide = "none") +
  scale_x_log10(breaks = c(0.1, 0.15, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2),
                labels = c("0.10", "0.15", "0.20", "0.30", "0.50", "0.75", "1.00", "1.50", "2.00"),
                limits = c(0.09, 2.6)) +
  scale_y_reverse(limits = c(max(es$sei) * 1.08, 0),
                  breaks = seq(0, 0.8, 0.2), expand = expansion(mult = c(0.01, 0.01))) +
  labs(title = "Funnel plot of study-level risk ratios",
       subtitle = paste0("Egger's regression test p = 0.45; Begg's rank test p = 0.95.\n",
                         "Trim-and-fill imputed 1 study; adjusted RR 0.52 (95% CI 0.37-0.74).\n",
                         "Shaded region: pseudo 95% limits around the pooled estimate (dashed line).\n",
                         "Points: study RRs, area proportional to weight."),
       x = "Risk ratio (log scale)", y = "Standard error of log RR") +
  theme_portfolio()

ggsave(file.path(fig_dir, "fig2_funnel_egger.png"), fig2,
       width = 9.5, height = 6.2, dpi = 220, bg = "white")

# ---------------------------------------------------------------------------
# Figure 3: bubble plot of meta-regression on absolute latitude
# ---------------------------------------------------------------------------
m_ab <- rma(yi = log_rr, vi = var_log_rr, mods = ~ablat, data = es,
            method = "REML", test = "knha")
es$meta_weight <- as.numeric(weights(m_ab))
es$alloc <- factor(es$alloc, levels = c("random", "alternate", "systematic"))

grid_lat <- data.frame(ablat = seq(min(es$ablat) - 1, max(es$ablat) + 1, length.out = 100))
pr_lat <- predict(m_ab, newmods = grid_lat$ablat, transf = exp)
grid_lat$rr    <- pr_lat$pred
grid_lat$ci_low <- pr_lat$ci.lb
grid_lat$ci_high <- pr_lat$ci.ub

slope10 <- coef_ab[coef_ab$term == "Absolute latitude (per 10 degrees)", ]
r2_ab   <- fit_ab$value[grep("R\\^2", fit_ab$metric)]
resi2   <- fit_ab$value[grep("Residual I\\^2", fit_ab$metric)]

fig3 <- ggplot() +
  geom_ribbon(data = grid_lat, aes(x = ablat, ymin = ci_low, ymax = ci_high),
              fill = "grey82", alpha = 0.75) +
  geom_line(data = grid_lat, aes(x = ablat, y = rr),
            colour = pal[["navy"]], linewidth = 0.9) +
  geom_point(data = es, aes(x = ablat, y = rr, size = meta_weight, fill = alloc),
             shape = 21, colour = "white", stroke = 0.45) +
  scale_fill_manual(values = c(random = pal[["teal"]], alternate = pal[["coral"]],
                               systematic = pal[["navy"]]), name = NULL) +
  scale_size_area(max_size = 8.5, guide = "none") +
  scale_y_log10(breaks = c(0.2, 0.3, 0.5, 0.75, 1, 1.5, 2),
                labels = c("0.20", "0.30", "0.50", "0.75", "1.00", "1.50", "2.00")) +
  scale_x_continuous(breaks = seq(10, 60, 10)) +
  labs(title = "Meta-regression: absolute latitude and BCG vaccine efficacy",
       subtitle = sprintf(paste0("Each 10 degrees of latitude: RR ratio %.2f (95%% CI %.2f-%.2f), p = %.3f; ",
                                 "R\u00b2 = %.1f%%; residual I\u00b2 = %.1f%%.\n",
                                 "Points: study-level RRs; bubble area proportional to model weight; ",
                                 "band: 95%% CI of the fitted line."),
                          slope10$rr_ratio, slope10$rr_ratio_low, slope10$rr_ratio_high,
                          slope10$p, r2_ab, resi2),
       x = "Absolute latitude (degrees from equator)", y = "Risk ratio (log scale)") +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 4))) +
  theme_portfolio()

ggsave(file.path(fig_dir, "fig3_bubble_latitude.png"), fig3,
       width = 9.5, height = 6.4, dpi = 220, bg = "white")

# ---------------------------------------------------------------------------
# Figure 4: leave-one-out sensitivity analysis
# ---------------------------------------------------------------------------
loo$y_lab <- factor(loo$omitted, levels = rev(loo$omitted))
loo$lab   <- fmt_ci(loo$rr, loo$ci_low, loo$ci_high)
loo$i2_lab <- sprintf("%.1f%%", loo$I2)

p_loo <- ggplot(loo, aes(x = rr, y = y_lab)) +
  geom_vline(xintercept = m01$estimate, linetype = "dashed", colour = "grey45") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.26,
                orientation = "y", colour = "grey35", linewidth = 0.55) +
  geom_point(shape = 21, size = 2.8, fill = pal[["teal"]], colour = "white", stroke = 0.4) +
  scale_x_log10(breaks = c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8),
                labels = c("0.30", "0.40", "0.50", "0.60", "0.70", "0.80"),
                limits = c(0.27, 0.85)) +
  labs(title = "Leave-one-out sensitivity analysis",
       subtitle = sprintf(paste0("Pooled risk ratio (95%% CI) after omitting each study; ",
                                 "dashed line = overall pooled RR %.2f. Range %.2f-%.2f."),
                          m01$estimate, min(loo$rr), max(loo$rr)),
       x = "Pooled risk ratio (log scale)", y = NULL) +
  theme_portfolio(base_size = 11.5) +
  theme(panel.grid.major.y = element_blank())

p_loo_txt <- ggplot(loo, aes(x = 0, y = y_lab, label = lab)) +
  geom_text(size = 3.2, colour = "grey15") +
  labs(title = "RR (95% CI)", x = NULL, y = NULL) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 10.5, hjust = 0.5))

p_loo_i2 <- ggplot(loo, aes(x = 0, y = y_lab, label = i2_lab)) +
  geom_text(size = 3.2, colour = "grey15") +
  labs(title = "I\u00b2", x = NULL, y = NULL) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 10.5, hjust = 0.5))

fig4 <- p_loo + p_loo_txt + p_loo_i2 + plot_layout(widths = c(3.4, 1.25, 0.55))
ggsave(file.path(fig_dir, "fig4_leave_one_out.png"), fig4,
       width = 11, height = 6.3, dpi = 220, bg = "white")

message("Figures written to ", fig_dir)