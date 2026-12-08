## =====================================================================
## Using published subgroup data to adjust for between-trial heterogeneity
## in meta-analyses of continuous outcomes: a simulation study
##
## Core functions: the subgroup adjustment method, data generation,
## meta-analysis, one simulation replicate and performance summaries.
## Sourcing this file defines functions only; it runs nothing.
## =====================================================================
suppressPackageStartupMessages({
  library(MASS)      # mvrnorm
  library(metafor)   # rma, confint
  library(parallel)
})

## ---------------------------------------------------------------------
## 0. Simulation parameters (see eTables 1 and 2 of the Supplementary Material)
## ---------------------------------------------------------------------
PAR <- list(
  K_large  = 10,               # large trials that report subgroup results
  K_small  = 5,                # small trials that report overall results only (sensitivity analysis)
  N_large  = c(2000, 10000),   # total sample size range, large trials
  N_small  = c(200, 1000),     # total sample size range, small trials
  p_range  = c(0.3, 0.7),      # range of modifier proportions across trials
  n_mod    = 5,                # number of binary effect modifiers
  alpha    = 0.3,              # treatment effect when all modifiers equal 0
  beta     = rep(0.2, 5),      # prognostic effects
  sd_mu    = 0.5,              # SD of trial baseline levels
  weak     = c(0.01, 0.10),    # range of weak interaction coefficients
  strong   = c(0.20, 0.30),    # range of strong interaction coefficients
  delta    = -0.95,            # trial-level factor: change in base effect per unit proportion of modifier 1
  p_refs   = c(0.7, 0.5),      # reference populations: 0.7 main analysis, 0.5 sensitivity analysis
  ci_ref   = 0.7,              # reference population for which the Q-profile CI of tau^2 is computed
  nsim     = 1000,             # replicates per scenario
  seed     = 20261204
)
VAR_P <- diff(PAR$p_range)^2 / 12   # variance of U(0.3, 0.7) = 0.0133

## Method codes used in the raw results and their labels in the manuscript
METHOD_LABELS <- c(M0  = "Unadjusted",
                   M1  = "Meta-regression",
                   M2  = "Subgroup adjustment",
                   IPD = "IPD adjustment")

## ---------------------------------------------------------------------
## 1. Scenarios
##    S1: all five modifiers weak; S2: modifier 1 strong; S3: modifiers 1 and 2 strong,
##    with correlation rho between modifiers 1 and 2. The scenario id enters the seed,
##    so the order of rows must not change.
## ---------------------------------------------------------------------
make_scenarios <- function() {
  sc <- data.frame(
    struct   = c("S1", "S2", rep("S3", 5)),
    n_strong = c(0, 1, rep(2, 5)),
    rho      = c(0, 0, 0, 0.3, 0.5, 0.7, 0.9),
    delta    = PAR$delta
  )
  sc$label <- with(sc, ifelse(struct == "S3", paste0(struct, "_rho", rho), struct))
  sc$id <- seq_len(nrow(sc))
  sc
}

## =====================================================================
## 2. The subgroup adjustment method (Section 2.1 of the manuscript)
##    These two functions are all that is needed to apply the method to
##    published trials; see examples/example_subgroup_adjustment.R.
## =====================================================================

## Step 1. Within-trial interaction for one binary modifier:
## effect in the subgroup coded 1 minus effect in the subgroup coded 0.
## The subgroups do not overlap, so the variance is the sum of the two variances.
subgroup_interaction <- function(md1, se1, md0, se0) {
  c(g = md1 - md0, vg = se1^2 + se0^2)
}

## Steps 2 and 3. Standardize the overall effect of one trial to the reference population.
##   yi, vi : overall effect of the trial and its variance
##   g, vg  : interaction estimates and their variances, one per modifier
##   p      : proportions of the modifiers in the trial population
##   p_ref  : proportions of the modifiers in the reference population
## Covariances between estimates are ignored; they are approximately zero when the
## modifiers are independent.
standardize_effect <- function(yi, vi, g, vg, p, p_ref) {
  d <- p - p_ref
  c(yi = yi - sum(g * d),
    vi = vi + sum(d^2 * vg))
}
## Step 4 is an ordinary random-effects meta-analysis of the standardized effects
## (fit_meta below; metafor::rma with REML).

## ---------------------------------------------------------------------
## 3. Mean difference and its standard error (unequal variances)
## ---------------------------------------------------------------------
md_se <- function(y, t) {
  y1 <- y[t == 1]; y0 <- y[t == 0]
  c(md = mean(y1) - mean(y0),
    se = sqrt(var(y1) / length(y1) + var(y0) / length(y0)))
}

## ---------------------------------------------------------------------
## 4. Generate the IPD of one trial and return published-style summary data
## ---------------------------------------------------------------------
sim_trial <- function(N, p, R, gamma, delta, large) {
  K <- PAR$n_mod
  Z <- mvrnorm(N, mu = rep(0, K), Sigma = R)      # Gaussian copula: correlated latent variables
  X <- sweep(Z, 2, qnorm(p), "<") * 1              # X_k = 1{Z_k < qnorm(p_k)}
  T <- sample(rep(0:1, length.out = N))            # 1:1 randomization
  alpha_j <- PAR$alpha + delta * (p[1] - 0.5)      # trial-level factor linked to the proportion of modifier 1
  mu_j <- rnorm(1, 0, PAR$sd_mu)
  Y <- mu_j + drop(X %*% PAR$beta) +
       T * (alpha_j + drop(X %*% gamma)) + rnorm(N)

  out <- list(N = N, p_hat = colMeans(X), overall = md_se(Y, T), large = large)
  if (!large) return(out)

  ## 4a. Published subgroup results: one pair of subgroups per modifier
  sg <- t(sapply(seq_len(K), function(k) {
    s1 <- md_se(Y[X[, k] == 1], T[X[, k] == 1])
    s0 <- md_se(Y[X[, k] == 0], T[X[, k] == 0])
    subgroup_interaction(s1[["md"]], s1[["se"]], s0[["md"]], s0[["se"]])
  }))
  out$g_sub <- sg[, "g"]; out$v_sub <- sg[, "vg"]

  ## 4b. IPD reference method: Y ~ X + T + T:X fitted within the trial
  D <- cbind(1, X, T, T * X)
  fit <- lm.fit(D, Y)
  rdf <- N - ncol(D)
  s2 <- sum(fit$residuals^2) / rdf
  V <- s2 * chol2inv(qr.R(fit$qr))[order(fit$qr$pivot), order(fit$qr$pivot)]
  b <- fit$coefficients
  iT <- K + 2; iTX <- (K + 3):(2 * K + 2)
  out$ipd_ref <- lapply(PAR$p_refs, function(r) {   # effect and SE in each reference population
    cvec <- numeric(length(b)); cvec[iT] <- 1; cvec[iTX] <- r
    c(md = sum(cvec * b), se = sqrt(drop(t(cvec) %*% V %*% cvec)))
  })
  out$g_ipd <- b[iTX]; out$v_ipd <- diag(V)[iTX]
  out
}

## ---------------------------------------------------------------------
## 5. Random-effects meta-analysis (REML; Wald CI for the pooled effect;
##    Q-profile CI for tau^2 when requested)
## ---------------------------------------------------------------------
fit_meta <- function(yi, vi, mods = NULL, ci_tau2 = FALSE) {
  ctrl <- list(stepadj = 0.5, maxiter = 1000)
  res <- tryCatch(
    if (is.null(mods)) rma(yi, vi, method = "REML", control = ctrl)
    else rma(yi, vi, mods = mods, method = "REML", control = ctrl),
    error = function(e) NULL)
  if (is.null(res)) return(NULL)
  tau2_ci <- c(NA_real_, NA_real_)
  if (ci_tau2) {
    tau2_ci <- tryCatch({
      ci <- suppressWarnings(suppressMessages(confint(res)))
      unname(ci$random["tau^2", c("ci.lb", "ci.ub")])
    }, error = function(e) c(NA_real_, NA_real_))
  }
  list(est = res$b[1], se = res$se[1], lo = res$ci.lb[1], hi = res$ci.ub[1],
       tau2 = res$tau2, I2 = res$I2,
       tau2_lo = tau2_ci[1], tau2_hi = tau2_ci[2],
       slopes = if (is.null(mods)) NULL else res$b[-1])
}

## ---------------------------------------------------------------------
## 6. One replicate: generate 15 trials and apply the four methods
##    in each reference population and each analysis set
##    analysis set "main"        = 10 large trials
##    analysis set "small_added" = 10 large trials plus 5 small trials without subgroup results
## ---------------------------------------------------------------------
one_rep <- function(sc, rep_id) {
  set.seed(PAR$seed + sc$id * 1e5 + rep_id)
  K <- PAR$n_mod
  ## Interaction coefficients: drawn once per replicate and shared by all trials
  gamma <- runif(K, PAR$weak[1], PAR$weak[2])
  if (sc$n_strong > 0)
    gamma[seq_len(sc$n_strong)] <- runif(sc$n_strong, PAR$strong[1], PAR$strong[2])
  R <- diag(K); R[1, 2] <- R[2, 1] <- sc$rho

  is_large <- c(rep(TRUE, PAR$K_large), rep(FALSE, PAR$K_small))
  trials <- lapply(is_large, function(lg) {
    rng <- if (lg) PAR$N_large else PAR$N_small
    N <- round(runif(1, rng[1], rng[2]))
    p <- runif(K, PAR$p_range[1], PAR$p_range[2])
    sim_trial(N, p, R, gamma, sc$delta, lg)
  })

  y0 <- sapply(trials, function(x) x$overall[["md"]])
  v0 <- sapply(trials, function(x) x$overall[["se"]]^2)
  Phat <- t(sapply(trials, function(x) x$p_hat))   # observed modifier proportions, 15 x 5
  L <- which(is_large)

  ## Interaction estimates pooled across large trials by inverse variance
  ## (reported only, to show the bias from correlated modifiers; not used for adjustment)
  pool <- function(g, v) colSums(g / v) / colSums(1 / v)
  G_sub <- t(sapply(trials[L], `[[`, "g_sub")); V_sub <- t(sapply(trials[L], `[[`, "v_sub"))
  G_ipd <- t(sapply(trials[L], `[[`, "g_ipd")); V_ipd <- t(sapply(trials[L], `[[`, "v_ipd"))

  ## True values that do not depend on the reference population
  tau2_true  <- sc$delta^2 * VAR_P                                    # residual tau^2
  tau2_total <- ((gamma[1] + sc$delta)^2 + sum(gamma[-1]^2)) * VAR_P  # total tau^2 without adjustment

  out_ref <- lapply(seq_along(PAR$p_refs), function(ir) {
    r <- PAR$p_refs[ir]
    P <- Phat - r                                    # proportions centred at the reference population

    ## Subgroup adjustment: large trials standardized with their own subgroup results,
    ## small trials enter unadjusted
    y2 <- y0; v2 <- v0
    for (j in L) {
      s <- standardize_effect(y0[j], v0[j], trials[[j]]$g_sub, trials[[j]]$v_sub,
                              Phat[j, ], r)
      y2[j] <- s[["yi"]]; v2[j] <- s[["vi"]]
    }
    ## IPD adjustment: large trials standardized with the within-trial joint model,
    ## small trials enter unadjusted
    y3 <- y0; v3 <- v0
    for (j in L) {
      y3[j] <- trials[[j]]$ipd_ref[[ir]][["md"]]
      v3[j] <- trials[[j]]$ipd_ref[[ir]][["se"]]^2
    }

    ## Estimand: individual-level effect in the reference population.
    ## The trial-level factor does not change with the target population and is excluded.
    theta_ref <- PAR$alpha + r * sum(gamma)

    sets <- list(main = L, small_added = seq_along(trials))
    do.call(rbind, lapply(names(sets), function(sn) {
      ix <- sets[[sn]]
      do_ci <- isTRUE(all.equal(r, PAR$ci_ref))
      fits <- list(M0  = fit_meta(y0[ix], v0[ix], ci_tau2 = do_ci),
                   M1  = fit_meta(y0[ix], v0[ix], mods = P[ix, ], ci_tau2 = do_ci),  # intercept = effect at the reference
                   M2  = fit_meta(y2[ix], v2[ix], ci_tau2 = do_ci),
                   IPD = fit_meta(y3[ix], v3[ix], ci_tau2 = do_ci))
      g_hat <- list(M0 = rep(NA, K),
                    M1 = if (!is.null(fits$M1)) fits$M1$slopes else rep(NA, K),
                    M2 = pool(G_sub, V_sub), IPD = pool(G_ipd, V_ipd))

      do.call(rbind, lapply(names(fits), function(m) {
        f <- fits[[m]]
        base <- data.frame(scen = sc$label, set = sn, ref = r, rep = rep_id, method = m)
        if (is.null(f)) {
          return(cbind(base, fail = 1, est = NA, se = NA, cover = NA, tau2 = NA,
                       tau2_lo = NA, tau2_hi = NA, tau2_cov = NA, I2 = NA,
                       theta_ref = theta_ref, tau2_true = tau2_true, tau2_total = tau2_total,
                       g1 = NA, g2 = NA, g1_true = gamma[1], g2_true = gamma[2]))
        }
        cbind(base, fail = 0,
              est = f$est, se = f$se, cover = (f$lo <= theta_ref & theta_ref <= f$hi),
              tau2 = f$tau2, tau2_lo = f$tau2_lo, tau2_hi = f$tau2_hi,
              tau2_cov = (f$tau2_lo <= tau2_true & tau2_true <= f$tau2_hi),
              I2 = f$I2,
              theta_ref = theta_ref, tau2_true = tau2_true, tau2_total = tau2_total,
              g1 = g_hat[[m]][1], g2 = g_hat[[m]][2], g1_true = gamma[1], g2_true = gamma[2])
      }))
    }))
  })
  do.call(rbind, out_ref)
}

## ---------------------------------------------------------------------
## 7. Run one scenario (optionally in parallel; PSOCK clusters also work on Windows)
## ---------------------------------------------------------------------
run_scenario <- function(sc, nsim = PAR$nsim, cl = NULL) {
  reps <- seq_len(nsim)
  res <- if (is.null(cl)) lapply(reps, function(r) one_rep(sc, r))
         else parLapply(cl, reps, function(r, sc) one_rep(sc, r), sc = sc)
  do.call(rbind, res)
}

## ---------------------------------------------------------------------
## 8. Performance measures with Monte Carlo standard errors (MCSE)
##    bias  : mean(estimate - truth); MCSE = SD(error) / sqrt(n)
##    RMSE  : sqrt(mean(error^2));    MCSE = SD(error^2) / (2 * RMSE * sqrt(n))   (delta method)
##    cover : proportion of CIs containing the truth; MCSE = sqrt(c(1 - c) / n)
##    The manuscript reports absolute bias, |mean(estimate - truth)|.
## ---------------------------------------------------------------------
summarise_sim <- function(raw) {
  ok <- raw[raw$fail == 0, ]
  sp <- split(ok, list(ok$scen, ok$set, ok$ref, ok$method), drop = TRUE)
  out <- do.call(rbind, lapply(sp, function(d) {
    n  <- nrow(d)
    e  <- d$est - d$theta_ref;  rm  <- sqrt(mean(e^2))
    et <- d$tau2 - d$tau2_true; rmt <- sqrt(mean(et^2))
    cv <- mean(d$cover)
    nt <- sum(!is.na(d$tau2_cov)); tc <- if (nt > 0) mean(d$tau2_cov, na.rm = TRUE) else NA
    data.frame(
      scen = d$scen[1], set = d$set[1], ref = d$ref[1], method = d$method[1], n_ok = n,
      ## pooled effect in the reference population
      theta_bias = mean(e), theta_abs_bias = abs(mean(e)), theta_bias_mcse = sd(e) / sqrt(n),
      theta_rmse = rm, theta_rmse_mcse = sd(e^2) / (2 * rm * sqrt(n)),
      theta_cover = cv, theta_cover_mcse = sqrt(cv * (1 - cv) / n),
      ## residual tau^2
      tau2_true = mean(d$tau2_true), tau2_total = mean(d$tau2_total),
      tau2_mean = mean(d$tau2),
      tau2_bias = mean(et), tau2_abs_bias = abs(mean(et)), tau2_bias_mcse = sd(et) / sqrt(n),
      tau2_rmse = rmt, tau2_rmse_mcse = sd(et^2) / (2 * rmt * sqrt(n)),
      tau2_cover = tc, tau2_cover_mcse = if (nt > 0) sqrt(tc * (1 - tc) / nt) else NA,
      tau2_zero = mean(d$tau2 < 1e-8),
      I2 = mean(d$I2),
      ## interaction coefficients of modifiers 1 and 2
      g1_bias = mean(d$g1 - d$g1_true), g2_bias = mean(d$g2 - d$g2_true)
    )
  }))
  fails <- aggregate(fail ~ scen + set + ref + method, raw, mean)
  names(fails)[names(fails) == "fail"] <- "fail_rate"
  out <- merge(out, fails, by = c("scen", "set", "ref", "method"), all.x = TRUE)
  out$method_label <- METHOD_LABELS[out$method]
  scen_order <- make_scenarios()$label
  out[order(match(out$set, c("main", "small_added")), -out$ref,
            match(out$scen, scen_order), match(out$method, names(METHOD_LABELS))), ]
}
