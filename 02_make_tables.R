## =====================================================================
## Step 2. Summarise performance measures
## Run from the repository root:  Rscript R/02_make_tables.R
## Input : results/raw_results.rds (read only, never overwritten)
## Output: results/summary.csv       all performance measures with Monte Carlo SEs
##         results/main_results.csv  the measures reported in the manuscript, with
##                                   tau^2 quantities in units of 10^-3
## =====================================================================
source(file.path("R", "functions.R"))

raw_file <- file.path("results", "raw_results.rds")
if (!file.exists(raw_file)) stop("Run R/01_run_simulation.R first: ", raw_file, " not found")
raw <- readRDS(raw_file)

s <- summarise_sim(raw)
write.csv(s, file.path("results", "summary.csv"), row.names = FALSE)

k <- 1e3   # tau^2 reported in units of 10^-3
main <- data.frame(
  analysis_set        = s$set,
  reference           = s$ref,
  scenario            = s$scen,
  method              = s$method_label,
  tau2_true_e3        = round(s$tau2_true * k, 2),
  tau2_mean_e3        = round(s$tau2_mean * k, 2),
  tau2_abs_bias_e3    = round(s$tau2_abs_bias * k, 2),
  tau2_bias_mcse_e3   = round(s$tau2_bias_mcse * k, 2),
  tau2_rmse_e3        = round(s$tau2_rmse * k, 2),
  tau2_rmse_mcse_e3   = round(s$tau2_rmse_mcse * k, 2),
  tau2_cover          = round(s$tau2_cover, 3),
  tau2_cover_mcse     = round(s$tau2_cover_mcse, 3),
  pooled_abs_bias     = round(s$theta_abs_bias, 4),
  pooled_bias_mcse    = round(s$theta_bias_mcse, 4),
  pooled_rmse         = round(s$theta_rmse, 4),
  pooled_rmse_mcse    = round(s$theta_rmse_mcse, 4),
  pooled_cover        = round(s$theta_cover, 3),
  pooled_cover_mcse   = round(s$theta_cover_mcse, 3),
  gamma1_bias         = round(s$g1_bias, 3),
  fail_rate           = round(s$fail_rate, 3)
)
write.csv(main, file.path("results", "main_results.csv"), row.names = FALSE)
cat("Wrote results/summary.csv and results/main_results.csv (", nrow(main), "rows )\n")
