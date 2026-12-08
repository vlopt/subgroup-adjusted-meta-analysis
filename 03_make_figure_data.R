## =====================================================================
## Step 3. Prepare the data behind Figures 1 to 3 and eFigures 1 to 3
## Run from the repository root:  Rscript R/03_make_figure_data.R
## Input : results/summary.csv (from R/02_make_tables.R)
## Output: results/figure_data.csv, reference population 0.7, one row per
##         analysis set x scenario x method; tau^2 quantities in units of 10^-3
## =====================================================================
s <- read.csv(file.path("results", "summary.csv"))
s <- s[s$ref == 0.7, ]
k <- 1e3
fd <- data.frame(
  analysis_set  = s$set,
  scen          = s$scen,
  method        = s$method,
  tau2_mean     = s$tau2_mean * k,
  tau2_abs_bias = s$tau2_abs_bias * k,
  tau2_bias_se  = s$tau2_bias_mcse * k,
  tau2_rmse     = s$tau2_rmse * k,
  tau2_rmse_se  = s$tau2_rmse_mcse * k,
  tau2_cover    = s$tau2_cover,
  tau2_cover_se = s$tau2_cover_mcse,
  abs_bias      = s$theta_abs_bias,
  bias_se       = s$theta_bias_mcse,
  rmse          = s$theta_rmse,
  rmse_se       = s$theta_rmse_mcse,
  cover         = s$theta_cover,
  cover_se      = s$theta_cover_mcse,
  n             = s$n_ok
)
write.csv(fd, file.path("results", "figure_data.csv"), row.names = FALSE)
cat("Wrote results/figure_data.csv (", nrow(fd), "rows )\n")
