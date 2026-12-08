## =====================================================================
## Step 1. Run the simulation
## Run from the repository root:
##   Rscript R/01_run_simulation.R [nsim] [n_cores]
## Defaults: nsim = 1000 replicates per scenario, n_cores = all cores minus one.
## Output: results/raw/raw_<scenario>.rds for each scenario and results/raw_results.rds
## (one row per replicate x analysis set x reference population x method).
## Results are reproducible: each replicate sets its own seed from the scenario id
## and the replicate number, so they do not depend on the number of cores.
## =====================================================================
source(file.path("R", "functions.R"))

args    <- commandArgs(trailingOnly = TRUE)
nsim    <- if (length(args) >= 1) as.integer(args[1]) else PAR$nsim
n_cores <- if (length(args) >= 2) as.integer(args[2]) else max(1, detectCores() - 1)

dir.create(file.path("results", "raw"), recursive = TRUE, showWarnings = FALSE)
SC <- make_scenarios()

cl <- NULL
if (n_cores > 1) {
  cl <- makeCluster(n_cores)
  clusterExport(cl, c("PAR", "VAR_P", "md_se", "subgroup_interaction", "standardize_effect",
                      "sim_trial", "fit_meta", "one_rep"))
  invisible(clusterEvalQ(cl, suppressPackageStartupMessages({ library(MASS); library(metafor) })))
}

raw_all <- vector("list", nrow(SC))
for (i in seq_len(nrow(SC))) {
  t0 <- Sys.time()
  raw <- run_scenario(SC[i, ], nsim, cl)
  saveRDS(raw, file.path("results", "raw", paste0("raw_", SC$label[i], ".rds")))
  raw_all[[i]] <- raw
  cat(sprintf("[%d/%d] %-10s done in %.1f s\n", i, nrow(SC), SC$label[i],
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
if (!is.null(cl)) stopCluster(cl)

saveRDS(do.call(rbind, raw_all), file.path("results", "raw_results.rds"))
writeLines(capture.output(sessionInfo()), file.path("results", "sessionInfo.txt"))
cat("Saved results/raw_results.rds\n")
