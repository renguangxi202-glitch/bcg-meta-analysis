# ============================================================================
# run_all.R
# One-command pipeline for the BCG meta-analysis.
# Run from the repository root:   Rscript R/run_all.R
#   01_meta_analysis.R  effect sizes, pooling, heterogeneity, LOO,
#                       meta-regression, subgroup, small-study tests -> CSV
#   02_figures.R        four figures (PNG, 220 dpi)
# Outputs: outputs/tables/*.csv and outputs/figures/*.png
# ============================================================================

if (!file.exists("R")) {
  stop("Run this script from the repository root (the folder that contains R/).")
}

scripts <- c(
  "R/01_meta_analysis.R",
  "R/02_figures.R"
)

for (s in scripts) {
  message("\n>>> Running ", s)
  t0 <- Sys.time()
  source(s, echo = FALSE)
  message(sprintf("<<< Finished %s in %.1f s", s,
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

message("\nAll done. Tables: outputs/tables/ ; figures: outputs/figures/")