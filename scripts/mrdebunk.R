library(data.table)
library(ggplot2)
require(matrixStats)
require(MRPRESSO)
require(ggrepel)

## mrhevo provides run_mrhevo.numpyro (Bayesian marginal likelihood via NumPyro/JAX).
## Install from: https://github.com/molepi-precmed/mrhevo
## After installation, run mrhevo::install_mrhevo_python() once to set up the
## NumPyro Python virtual environment (~/.virtualenvs/mrhevo).
## Requires Python 3 built with --enable-shared (use /usr/bin/python3, not python3.12).
## Also requires the 'graphviz' Python package: pip install graphviz
## Also requires: MendelianRandomization (needs libgmp-dev), mr.raps (from GitHub:
##   remotes::install_github("qingyuanzhao/mr.raps"))
if (!requireNamespace("mrhevo", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  remotes::install_github("molepi-precmed/mrhevo")
}
library(mrhevo)

mean.ratio.delta <- function(alpha, se.alpha, gamma) {
  se.alpha^2 * gamma / alpha^3
}

var.ratio.delta <- function(alpha, se.alpha, gamma) {
  (gamma * se.alpha / alpha^2)^2
}

#' return upper bound on p-value  where z is so extreme that pnorm(-z) returns zero
#'
#' @param z Standard normal deviate.
#' @returns A string in scientific notation.
pnorm.extreme <- function(z, upper = TRUE) {
  ## https://www.johndcook.com/blog/norm-dist-bounds/
  if (upper) { # upper bound on log10 tail prob
    c <- 8 / pi
  } else { # lower bound
    c <- 4
  }
  x <- 2 * sqrt(2 / pi) / (z + sqrt(z^2 + c))
  ln_p <- -0.5 * z^2 + log(x)
  log10p <- ln_p / log(10)
  exponent <- floor(log10p)
  coeff <- 10^(log10p - exponent)
  string <- paste0(round(coeff), "E", exponent)
  string
}

#' reformat for LaTeX p-values that are in scientific notation
#'
#' @param x Character vector of numbers in scientific notation.
#' @returns A character vector of LaTeX math expressions.
format.scinot.pvalue <- function(x) {
  x <- toupper(x)
  x.split <- as.numeric(unlist(strsplit(as.character(x), "E"))) # split x.split at E
  x.split <- signif(as.numeric(x.split, 1)) # 1 significant figure
  x.split <- t(matrix(x.split, nrow = 2))
  ## handle cases where mantissa is rounded up to 10
  roundedto10 <- x.split[, 1] == 10
  x.split[, 1][roundedto10] <- 1
  x.split[, 2][roundedto10] <- x.split[, 2][roundedto10] - 1
  p.latex <- sprintf("\\ensuremath{%.*f \\times 10^{%0*d}}", 0, x.split[, 1], 0, x.split[, 2])
  p.latex
}

#' generate formatted p-values from z values
#'
#' @param z Standard normal deviate.
#' @param sigfig Number of significant figures to show in p-values.
#' @param neglogp.threshold.scinot Minus log10(pvalue) threshold for scientific notation.
#' @param neglogp.threshold Minus log10(pvalue) cutoff for thresholding p-values.
#' @param returns Vector of formatted p-values.
format.z.aspvalue <- function(z, sigfig = 1, neglogp.threshold.scinot = 3, neglogp.threshold = NULL) {
  p <- signif(2 * pnorm(-abs(z)), sigfig)
  p.char <- toupper(as.character(p))
  ## pnorm.extreme returns a character string of form "NE-NNN"
  p.char[!is.na(p.char) & p.char == "0"] <- pnorm.extreme(z[!is.na(p.char) & p.char == "0"]) # where R outputs 0

  ## revert from scientific notation p-values above threshold for neglogp.threshold.scinot
  sci.revert <- grepl("E", p.char) & p > 10^-neglogp.threshold.scinot
  p.char[sci.revert] <- format(p[sci.revert], scientific = FALSE)

  if (!is.null(neglogp.threshold)) { # thresholding of p values
    p.char[p < 10^-neglogp.threshold] <- paste0(
      "<",
      format(10^-neglogp.threshold,
        scientific = FALSE
      )
    )
  }
  ## format values in scientific notation for LaTeX
  p.char[grep("E", p.char)] <- format.scinot.pvalue(p.char[grep("E", p.char)])
  p.char
}

#' Standard errors of weighted median and weighted mode from the posterior predictive distribution.
#' Simulates new instruments from the posterior, computing ratio estimates for each draw,
#' then returns the SD of the weighted median and weighted mode across draws.
#' @param posteriorsamples.list Named list with lambda_tilde (numdraws x J), alpha (numdraws x J), tau (numdraws).
#' @param se.alpha_hat Vector of length J: observed SEs of alpha_hat.
#' @param se.gamma_hat Vector of length J: observed SEs of gamma_hat.
#' @param use.delta Logical; apply delta-method correction to simulated ratio estimates.
#' @param phi Bandwidth scalar for weighted mode (Hartwig 2017).
#' @returns Named list: sd.wmed (SD of weighted median), sd.wmode (SD of weighted mode).
sd.posteriorpredictive <- function(posteriorsamples.list, se.alpha_hat, se.gamma_hat,
                                    use.delta = TRUE, phi = 1) {
  lambda_tilde.sim <- posteriorsamples.list[["lambda_tilde"]] # numdraws x J
  alpha.sim <- posteriorsamples.list[["alpha"]] # numdraws x J
  tau.sim <- posteriorsamples.list[["tau"]]

  numdraws <- nrow(lambda_tilde.sim)
  J <- ncol(lambda_tilde.sim)

  ## Simulate beta (direct effects) from posterior
  beta.sim <- matrix(rnorm(n = numdraws * J), nrow = numdraws, ncol = J)
  for (j in 1:J) {
    beta.sim[, j] <- beta.sim[, j] * tau.sim * lambda_tilde.sim[, j]
  }

  ## Simulate new instrument observations from posterior predictive
  gamma_hat.sim <- matrix(rnorm(n = numdraws * J), nrow = numdraws, ncol = J)
  for (j in 1:J) {
    gamma_hat.sim[, j] <- beta.sim[, j] + gamma_hat.sim[, j] * se.gamma_hat[j]
  }
  alpha_hat.sim <- matrix(rnorm(n = numdraws * J), nrow = numdraws, ncol = J)
  for (j in 1:J) {
    alpha_hat.sim[, j] <- alpha.sim[, j] + alpha_hat.sim[, j] * se.alpha_hat[j]
  }

  alphahat_sign <- sign(alpha_hat.sim)
  alpha_hat.sim <- alphahat_sign * alpha_hat.sim
  gamma_hat.sim <- alphahat_sign * gamma_hat.sim

  ## Ratio estimates and SEs for each draw
  thetaIV.sim <- matrix(numeric(numdraws * J), nrow = numdraws, ncol = J)
  se.thetaIV.sim <- matrix(numeric(numdraws * J), nrow = numdraws, ncol = J)
  for (j in 1:J) {
    delta.mean <- if (use.delta) {
      mean.ratio.delta(alpha_hat.sim[, j], se.alpha_hat[j], gamma_hat.sim[, j])
    } else {
      0
    }
    delta.var <- if (use.delta) {
      var.ratio.delta(alpha_hat.sim[, j], se.alpha_hat[j], gamma_hat.sim[, j])
    } else {
      0
    }
    thetaIV.sim[, j] <- gamma_hat.sim[, j] / alpha_hat.sim[, j] +
      delta.mean
    se.thetaIV.sim[, j] <- sqrt((se.gamma_hat[j] / alpha_hat.sim[, j])^2 +
      delta.var)
  }
  inv.var <- 1 / se.thetaIV.sim^2

  wmed <- numeric(numdraws)
  wmode <- numeric(numdraws)
  for (i in 1:numdraws) {
    wmed[i] <- matrixStats::weightedMedian(thetaIV.sim[i, ], w = inv.var[i, ])
    wmode[i] <- weighted.mode.beta(thetaIV.sim[i, ], sqrt(1 / inv.var[i, ]), phi)
  }
  list(sd.wmed = sd(wmed), sd.wmode = sd(wmode))
}

## Weighted mode-based point estimate (Hartwig 2017).
## Bandwidth: modified Silverman rule (Bickel 2002) scaled by phi.
## BetaIV: ratio estimates; seBetaIV: SEs of ratio estimates (inverse-variance weights).
weighted.mode.beta <- function(BetaIV, seBetaIV, phi = 1) {
  s <- 0.9 * min(sd(BetaIV), mad(BetaIV)) / length(BetaIV)^(1/5)
  h <- s * phi
  weights <- seBetaIV^-2 / sum(seBetaIV^-2)
  d <- density(BetaIV, weights = weights, bw = h)
  d$x[which.max(d$y)]
}

sd.weightedmedian.bowden <- function(alpha_hat, gamma_hat, se.alpha_hat,
                                     se.gamma_hat, weights, use.delta = TRUE) {
  med <- numeric(1000)
  for (i in 1:1000) {
    alpha_hat.boot <- rnorm(length(alpha_hat),
      mean = alpha_hat,
      sd = se.alpha_hat
    )
    gamma_hat.boot <- rnorm(length(gamma_hat),
      mean = gamma_hat,
      sd = se.gamma_hat
    )
    delta.mean <- if (use.delta) {
      mean.ratio.delta(alpha_hat.boot, se.alpha_hat, gamma_hat.boot)
    } else {
      0
    }
    betaIV.boot <- gamma_hat.boot / alpha_hat.boot +
      delta.mean
    med[i] <- matrixStats::weightedMedian(betaIV.boot, weights)
  }
  sd(med)
}


use.delta <- TRUE
## set priors for Bayesian analysis
slab_scale <- 0.05
slab_df <- 4
fraction_pleio <- 0.4 # average fraction of nonzero coefficients
priorsd_theta <- 1 # prior doesn't matter as we will divide posterior by it to get likelihood

#' Simulate N MR datasets (instruments, coefficients, observed estimates)
#' @param N Number of datasets to simulate.
#' @param J Number of instruments per dataset.
#' @param theta.sim Numeric vector of length N: true causal effect for each dataset.
#' @param null Logical; if TRUE uses null data-generating model (gamma = beta + alpha),
#'   otherwise non-null (gamma = beta + alpha * theta.sim).
#' @param slab_scale Scale of the slab component of the horseshoe prior on direct effects.
#' @param slab_df Degrees of freedom for the t-distribution used to simulate direct effects.
#' @param fraction_pleio Expected fraction of instruments with nonzero direct effects.
#' @returns Named list: alpha_hat, gamma_hat, se.alpha_hat, se.gamma_hat.
## Module-level Python environment for MR-HORSE (kept separate from mrhevo.env so the
## two models can be compiled and cached independently).
.mrhorse_py_env <- new.env(parent = emptyenv())

#' Run MR-HORSE: unregularized horseshoe, no hierarchical alpha, tau ~ half-Cauchy(0,1).
#' Matches Grant et al. (2024) JAGS implementation: scale_global=1.0 hard-coded.
#'
#' @param alpha_hat Numeric vector of instrument-exposure summary statistics.
#' @param se.alpha_hat Standard errors for alpha_hat.
#' @param gamma_hat Numeric vector of instrument-outcome summary statistics.
#' @param se.gamma_hat Standard errors for gamma_hat.
#' @param scale_global Half-Cauchy scale for global shrinkage tau (default 1.0, matching MR-HORSE).
#' @param priorsd_theta SD of Normal(0, priorsd_theta) prior on theta (default 1.0).
#' @param target_accept_prob NUTS target acceptance probability (default 0.99).
#' @param num_warmup,num_samples,num_chains MCMC settings.
#' @returns List with element \code{posterior} containing a named list of posterior arrays.
run_mrhorse.numpyro <- function(alpha_hat, se.alpha_hat, gamma_hat, se.gamma_hat,
                                scale_global = 1.0,
                                priorsd_theta = 1.0,
                                target_accept_prob = 0.99,
                                num_warmup = 500L, num_samples = 1000L, num_chains = 4L) {
  env_path   <- "~/.virtualenvs/mrhevo"
  model_path <- system.file("python", "mrhevo_pyro.py", package = "mrhevo")
  reticulate::use_virtualenv(env_path, required = TRUE)
  np     <- reticulate::import("numpy", as = "np")
  random <- reticulate::import("jax.random")

  if (!isTRUE(.mrhorse_py_env$loaded)) {
    reticulate::source_python(model_path, envir = .mrhorse_py_env)
    .mrhorse_py_env$loaded <- TRUE
  }

  rng_key     <- random$PRNGKey(42L)
  nuts_kernel <- .mrhorse_py_env$get_cached_mcmc_mrhorse(
    target_accept_prob = target_accept_prob,
    num_warmup  = as.integer(num_warmup),
    num_samples = as.integer(num_samples),
    num_chains  = as.integer(num_chains))

  nuts_kernel$run(rng_key,
    alpha_hat          = np$array(alpha_hat),
    se_alpha_hat       = np$array(se.alpha_hat),
    gamma_hat          = np$array(gamma_hat),
    se_gamma_hat       = np$array(se.gamma_hat),
    scale_global       = as.double(scale_global),
    priorsd_theta      = as.double(priorsd_theta),
    hierarchical_alpha = 0L)    ## no hierarchical alpha (MR-HORSE convention)

  posterior <- reticulate::py_to_r(
    .mrhorse_py_env$get_samples_numpy(nuts_kernel, list("theta")))
  list(posterior = posterior)
}

simulate_mr_datasets <- function(N, J, theta.sim, null, slab_scale, slab_df, fraction_pleio) {
  alpha.sim <- matrix(rnorm(n = N * J, mean = 0, sd = 0.1), nrow = N)
  beta.sim <- matrix(numeric(N * J), nrow = N)
  num.nonzero <- rbinom(n = N, size = J, prob = fraction_pleio)
  for (i in 1:N) {
    n.nonzero <- num.nonzero[i]
    if (n.nonzero > 0)
      beta.sim[i, 1:n.nonzero] <- rt(n = n.nonzero, df = slab_df) * slab_scale
  }
  gamma.sim <- if (null) {
    beta.sim
  } else {
    beta.sim + alpha.sim * theta.sim # elementwise: row i scaled by theta.sim[i]
  }
  se.alpha_hat <- matrix(rgamma(n = N * J, shape = 10, scale = 0.0005), nrow = N)
  se.gamma_hat <- matrix(rgamma(n = N * J, shape = 10, scale = 0.0005), nrow = N)
  alpha_hat <- matrix(rnorm(n = N * J, mean = as.numeric(alpha.sim), sd = se.alpha_hat), nrow = N)
  gamma_hat <- matrix(rnorm(n = N * J, mean = as.numeric(gamma.sim), sd = se.gamma_hat), nrow = N)
  ## flip signs so all alpha_hat > 0
  alphahat_sign <- sign(alpha_hat)
  alpha_hat <- alphahat_sign * alpha_hat
  gamma_hat <- alphahat_sign * gamma_hat
  list(
    alpha_hat = alpha_hat, gamma_hat = gamma_hat,
    se.alpha_hat = se.alpha_hat, se.gamma_hat = se.gamma_hat
  )
}

## Weighted mode-based estimator (Hartwig 2017, null simulations only).
## Bootstrap SE resamples ratio estimates for the same instruments (same limitation as WM Bowden).
## Returns data.table with columns: sim, test, theta.sim, theta, se.
test_mbe <- function(sim_i, alpha_hat, gamma_hat, se.alpha_hat, se.gamma_hat,
                     theta_sim_i, phi = 1, n_boot = 1000) {
  BetaIV <- gamma_hat / alpha_hat
  # SE not assuming NOME (delta method, same as se.theta_IV)
  seBetaIV <- sqrt(se.gamma_hat^2 / alpha_hat^2 + gamma_hat^2 * se.alpha_hat^2 / alpha_hat^4)
  theta_hat <- weighted.mode.beta(BetaIV, seBetaIV, phi)
  # Bootstrap SE: resamples ratio estimates for the same instruments (Hartwig 2017)
  boot_ests <- vapply(seq_len(n_boot), function(b) {
    weighted.mode.beta(rnorm(length(BetaIV), mean = BetaIV, sd = seBetaIV), seBetaIV, phi)
  }, numeric(1))
  data.table(
    sim = sim_i, test = "Weighted mode Hartwig (2017)",
    theta.sim = theta_sim_i, theta = theta_hat, se = mad(boot_ests)
  )
}

## IVW (fixed and random effects) from ratio estimates theta_IV and their SEs.
## "Random effects IVW" uses a normal reference distribution (conventional).
## "Random effects IVW (t)" refers the same test statistic to t(J-1), which is the
## correct null distribution when phi is estimated from the data, and is equivalent
## to Bayesian marginalisation over phi under a Jeffreys prior.
## Returns data.table with columns: sim, test, theta.sim, theta, se, Q, phi_hat.
test_ivw <- function(sim_i, theta_IV, se.theta_IV, theta_sim_i, J) {
  weights <- se.theta_IV^-2
  theta_IVW <- sum(theta_IV * weights) / sum(weights)
  Q <- sum(weights * (theta_IV - theta_IVW)^2)
  se.theta_IVW <- sqrt(1 / sum(weights))
  phi_hat <- Q / (J - 1)
  se_rIVW <- se.theta_IVW * sqrt(phi_hat)
  data.table(
    sim = sim_i,
    test = c("Fixed-effect IVW", "Random effects IVW", "Random effects IVW (t)"),
    theta.sim = theta_sim_i, theta = rep(theta_IVW, 3),
    se = c(se.theta_IVW, se_rIVW, se_rIVW),
    Q = rep(Q, 3), phi_hat = rep(phi_hat, 3)
  )
}

## Package IVW from MendelianRandomization using raw coefficient estimates.
## Returns fixed/random-effects IVW with normal and t reference distributions.
test_ivw_mendelianrandomization <- function(sim_i, alpha_hat, gamma_hat,
                                            se.alpha_hat, se.gamma_hat, theta_sim_i) {
  mr_in <- MendelianRandomization::mr_input(
    bx = alpha_hat, bxse = se.alpha_hat,
    by = gamma_hat, byse = se.gamma_hat
  )
  settings <- data.table(
    model = c("fixed", "fixed", "random", "random"),
    distribution = c("normal", "t-dist", "normal", "t-dist"),
    test = c(
      "MendelianRandomization fixed-effect IVW (normal)",
      "MendelianRandomization fixed-effect IVW (t-dist)",
      "MendelianRandomization random-effects IVW (normal)",
      "MendelianRandomization random-effects IVW (t-dist)"
    )
  )
  rbindlist(lapply(seq_len(nrow(settings)), function(i) {
    result <- MendelianRandomization::mr_ivw(
      mr_in,
      model = settings$model[i],
      distribution = settings$distribution[i]
    )
    data.table(
      sim = sim_i,
      test = settings$test[i],
      theta.sim = theta_sim_i,
      theta = result@Estimate,
      se = result@StdError,
      pvalue = result@Pvalue
    )
  }), fill = TRUE)
}

## Weighted median (Bowden 2016) from ratio estimates, with bootstrap SE.
## Returns data.table with columns: sim, test, theta.sim, theta, se.
test_wm_bowden <- function(sim_i, theta_IV, se.theta_IV, alpha_hat, gamma_hat,
                             se.alpha_hat, se.gamma_hat, theta_sim_i, use_delta) {
  weights <- se.theta_IV^-2
  theta_wm <- matrixStats::weightedMedian(theta_IV, weights)
  se_wm <- sd.weightedmedian.bowden(
    alpha_hat, gamma_hat, se.alpha_hat, se.gamma_hat, weights, use.delta = use_delta
  )
  data.table(
    sim = sim_i, test = "Weighted median Bowden (2016)",
    theta.sim = theta_sim_i, theta = theta_wm, se = se_wm
  )
}

## Weighted median from MendelianRandomization using the package bootstrap SE.
test_wm_mendelianrandomization <- function(sim_i, alpha_hat, gamma_hat,
                                           se.alpha_hat, se.gamma_hat, theta_sim_i) {
  mr_in <- MendelianRandomization::mr_input(
    bx = alpha_hat, bxse = se.alpha_hat,
    by = gamma_hat, byse = se.gamma_hat
  )
  result <- MendelianRandomization::mr_median(
    mr_in,
    weighting = "weighted",
    distribution = "normal"
  )
  data.table(
    sim = sim_i,
    test = "MendelianRandomization weighted median",
    theta.sim = theta_sim_i,
    theta = result@Estimate,
    se = result@StdError,
    pvalue = result@Pvalue
  )
}

## Weighted mode from MendelianRandomization with simple and delta SE options.
test_mbe_mendelianrandomization <- function(sim_i, alpha_hat, gamma_hat,
                                            se.alpha_hat, se.gamma_hat, theta_sim_i,
                                            phi = 1) {
  mr_in <- MendelianRandomization::mr_input(
    bx = alpha_hat, bxse = se.alpha_hat,
    by = gamma_hat, byse = se.gamma_hat
  )
  settings <- data.table(
    stderror = c("simple", "delta"),
    test = c(
      "MendelianRandomization weighted mode (simple)",
      "MendelianRandomization weighted mode (delta)"
    )
  )
  rbindlist(lapply(seq_len(nrow(settings)), function(i) {
    result <- MendelianRandomization::mr_mbe(
      mr_in,
      weighting = "weighted",
      stderror = settings$stderror[i],
      phi = phi,
      distribution = "normal"
    )
    data.table(
      sim = sim_i,
      test = settings$test[i],
      theta.sim = theta_sim_i,
      theta = result@Estimate,
      se = result@StdError,
      pvalue = result@Pvalue
    )
  }), fill = TRUE)
}

## Extract MR-PRESSO result for one simulation.
## Returns data.table with columns: sim, test, theta.sim, theta, se, pvalue, [globaltest.pvalue, numoutliers].
## The p-value for MR-PRESSO Raw is taken directly from lm() output, which refers the
## t-statistic to t(J-1) — the correct reference distribution when residual variance is
## estimated from J instruments with 1 predictor and no intercept.
extract_mrpresso <- function(sim_i, mrpresso_result, theta_sim_i, null) {
  if (null) {
    dt <- as.data.table(mrpresso_result$`Main MR results`)
    dt[, globaltest.pvalue := mrpresso_result$`MR-PRESSO results`$`Global Test`$Pvalue]
    dt[, numoutliers := length(mrpresso_result$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`)]
  } else {
    dt <- as.data.table(mrpresso_result$`Main MR results`)
    dt <- dt[`MR Analysis` == "Raw"]
  }
  setnames(dt, "MR Analysis", "test")
  setnames(dt, "Causal Estimate", "theta")
  setnames(dt, "Sd", "se")
  setnames(dt, "P-value", "pvalue")
  dt[, test := ifelse(test == "Raw", "MR-PRESSO Raw", "MR-PRESSO outlier-corrected")]
  dt[, sim := sim_i]
  dt[, theta.sim := theta_sim_i]
  dt
}

## MR-Egger regression (Bowden 2015) from raw coefficient estimates.
## Allows for directional pleiotropy via an unconstrained intercept.
## Returns data.table with columns: sim, test, theta.sim, theta, se.
test_mr_egger <- function(sim_i, alpha_hat, gamma_hat, se.alpha_hat, se.gamma_hat, theta_sim_i) {
  mr_in <- MendelianRandomization::mr_input(
    bx = alpha_hat, bxse = se.alpha_hat,
    by = gamma_hat, byse = se.gamma_hat
  )
  result <- MendelianRandomization::mr_egger(mr_in)
  data.table(
    sim = sim_i, test = "MR-Egger",
    theta.sim = theta_sim_i,
    theta = result@Estimate,
    se = result@StdError.Est
  )
}

## MR-RAPS from raw coefficient estimates (null simulations only).
## Returns data.table with columns: sim, test, theta.sim, theta, se.
test_mr_raps <- function(sim_i, alpha_hat, gamma_hat, se.alpha_hat, se.gamma_hat, theta_sim_i) {
  mr.df <- data.frame(
    beta.exposure = alpha_hat, beta.outcome = gamma_hat,
    se.exposure = se.alpha_hat, se.outcome = se.gamma_hat
  )
  raps_list <- mr.raps::mr.raps(data = mr.df, diagnostics = FALSE)
  dt <- as.data.table(raps_list[1:4])
  setnames(dt, "beta.hat", "theta")
  setnames(dt, "beta.se", "se")
  dt[, test := "MR-RAPS"]
  dt[, sim := sim_i]
  dt[, theta.sim := theta_sim_i]
  dt
}

#' Simulate N MR datasets and compare estimator test statistics.
#' @param N Number of simulations.
#' Run all MR tests on N simulated datasets and return per-simulation test statistics.
#' @param theta.sim Numeric vector of length N of true causal effects (all 0 for null).
#' @param use_delta Logical; if TRUE apply delta-method bias correction to ratio estimates.
#' @param fraction_pleio Expected fraction of instruments with nonzero direct effects.
#' @param slab_scale Scale of the slab component of the horseshoe prior on direct effects.
#' @param slab_df Degrees of freedom for the t-distribution used to simulate direct effects.
#' @param priorsd_theta Standard deviation of the normal prior on the causal effect theta.
#' @param J Number of instruments per simulated dataset.
#' @returns data.table of per-simulation test statistics (columns: test, sim, theta.sim, theta, se, z, pvalue, ...).
run_mr_tests <- function(theta.sim, use_delta, fraction_pleio, slab_scale, slab_df,
                         priorsd_theta, J = 10L, mc.cores.outer = 10L) {
  null <- all(theta.sim == 0)
  N <- length(theta.sim)
  target_accept <- 0.99

  dat <- simulate_mr_datasets(N, J, theta.sim, null,
    slab_scale = slab_scale, slab_df = slab_df, fraction_pleio = fraction_pleio)
  alpha_hat <- dat$alpha_hat
  gamma_hat <- dat$gamma_hat
  se.alpha_hat <- dat$se.alpha_hat
  se.gamma_hat <- dat$se.gamma_hat

  ## Ratio estimates used by IVW, weighted median, and WM-PP tests.
  ## MR-PRESSO, MR-RAPS, and marginal likelihood use alpha_hat/gamma_hat directly.
  delta.mean <- if (use_delta) {
    mean.ratio.delta(alpha_hat, se.alpha_hat, gamma_hat)
  } else {
    0
  }
  delta.var <- if (use_delta) {
    var.ratio.delta(alpha_hat, se.alpha_hat, gamma_hat)
  } else {
    0
  }
  theta_IV <- gamma_hat / alpha_hat +
    delta.mean
  se.theta_IV <- sqrt((se.gamma_hat / alpha_hat)^2 +
    delta.var)

  ## Per-simulation worker: runs MR-PRESSO serially then all other tests + MCMC.
  ## Fork-safe: Python/JAX initialises lazily in each worker process.
  run_one_sim <- function(i) {
    options(cores = 1L)   # each worker owns its 4 NumPyro chains; no additional mrhevo-level parallelism
    set.seed(1000L + i)

    mr.df <- data.frame(
      beta.exposure = alpha_hat[i, ], beta.outcome = gamma_hat[i, ],
      se.exposure = se.alpha_hat[i, ], se.outcome = se.gamma_hat[i, ]
    )
    ## MR-PRESSO: run only for null simulations (Table 2); not needed for non-null (Table 3).
    mrpresso.result <- if (null) {
      MRPRESSO::mr_presso(
        BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
        SdOutcome = "se.outcome", SdExposure = "se.exposure",
        OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
        data = mr.df, NbDistribution = 2000, SignifThreshold = 1E-3
      )
    } else {
      NULL
    }

    ivw.row    <- test_ivw(i, theta_IV[i, ], se.theta_IV[i, ], theta.sim[i], J)
    ivw.mr.row <- test_ivw_mendelianrandomization(i, alpha_hat[i, ], gamma_hat[i, ],
                    se.alpha_hat[i, ], se.gamma_hat[i, ], theta.sim[i])
    egger.row  <- test_mr_egger(i, alpha_hat[i, ], gamma_hat[i, ],
                    se.alpha_hat[i, ], se.gamma_hat[i, ], theta.sim[i])
    presso.row <- if (null) extract_mrpresso(i, mrpresso.result, theta.sim[i], null) else NULL

    bowden.row <- NULL
    bowden.mr.row <- NULL
    mbe.row    <- NULL
    mbe.mr.row <- NULL
    raps.row   <- NULL
    if (null) {
      bowden.row <- test_wm_bowden(i, theta_IV[i, ], se.theta_IV[i, ],
        alpha_hat[i, ], gamma_hat[i, ], se.alpha_hat[i, ], se.gamma_hat[i, ],
        theta.sim[i], use_delta)
      bowden.mr.row <- test_wm_mendelianrandomization(i, alpha_hat[i, ], gamma_hat[i, ],
        se.alpha_hat[i, ], se.gamma_hat[i, ], theta.sim[i])
      mbe.row <- test_mbe(i, alpha_hat[i, ], gamma_hat[i, ],
        se.alpha_hat[i, ], se.gamma_hat[i, ], theta.sim[i])
      mbe.mr.row <- test_mbe_mendelianrandomization(i, alpha_hat[i, ], gamma_hat[i, ],
        se.alpha_hat[i, ], se.gamma_hat[i, ], theta.sim[i])
      raps.row <- test_mr_raps(i, alpha_hat[i, ], gamma_hat[i, ],
        se.alpha_hat[i, ], se.gamma_hat[i, ], theta.sim[i])
    }

    ## Bayesian marginal likelihood via NumPyro (both null and non-null).
    ## fit$posterior is also needed for WM-PP SE below.
    fit <- run_mrhevo.numpyro(
      alpha_hat = alpha_hat[i, ], se.alpha_hat = se.alpha_hat[i, ],
      gamma_hat = gamma_hat[i, ], se.gamma_hat = se.gamma_hat[i, ],
      fraction_pleio = fraction_pleio,
      slab_scale = slab_scale, slab_df = slab_df,
      priorsd_theta = priorsd_theta,
      target_accept_prob = target_accept
    )
    theta.samples <- as.vector(fit$posterior$theta)
    prior.theta <- dnorm(theta.samples, mean = 0, sd = priorsd_theta)
    p.mle <- mle.se.pval(theta.samples, prior.theta, return.asplot = FALSE)
    setnames(p.mle, "Estimate", "theta")
    setnames(p.mle, "SE", "se")
    p.mle[, test := "Marginal likelihood (regularized horseshoe)"]
    p.mle[, sim := i]
    p.mle[, theta.sim := theta.sim[i]]
    p.mle[, num.divergent := NA_integer_]
    p.mle[, num.maxtreedepth := NA_integer_]

    ## MR-HORSE: unregularized horseshoe, no hierarchical alpha, tau ~ half-Cauchy(0,1)
    fit.horse <- run_mrhorse.numpyro(
      alpha_hat = alpha_hat[i, ], se.alpha_hat = se.alpha_hat[i, ],
      gamma_hat = gamma_hat[i, ], se.gamma_hat = se.gamma_hat[i, ],
      priorsd_theta = priorsd_theta,
      target_accept_prob = target_accept
    )
    theta.samples.horse <- as.vector(fit.horse$posterior$theta)
    prior.theta.horse <- dnorm(theta.samples.horse, mean = 0, sd = priorsd_theta)
    p.mle.horse <- mle.se.pval(theta.samples.horse, prior.theta.horse, return.asplot = FALSE)
    setnames(p.mle.horse, "Estimate", "theta")
    setnames(p.mle.horse, "SE", "se")
    p.mle.horse[, test := "Marginal likelihood (unregularized horseshoe)"]
    p.mle.horse[, sim := i]
    p.mle.horse[, theta.sim := theta.sim[i]]
    p.mle.horse[, num.divergent := NA_integer_]
    p.mle.horse[, num.maxtreedepth := NA_integer_]

    wm.pp.row  <- NULL
    mbe.pp.row <- NULL
    if (null) {
      posteriorsamples.list <- list(
        lambda_tilde = matrix(fit$posterior$lambda_tilde, ncol = J),
        alpha        = matrix(fit$posterior$alpha,        ncol = J),
        tau          = as.vector(fit$posterior$tau)
      )
      sd.pp <- sd.posteriorpredictive(
        posteriorsamples.list, se.alpha_hat[i, ], se.gamma_hat[i, ],
        use.delta = use_delta
      )
      wm.pp.row <- data.table(
        sim = i,
        test = "Weighted median with SE from posterior predictive distribution",
        theta.sim = theta.sim[i],
        theta = bowden.row$theta,
        se = sd.pp$sd.wmed
      )
      mbe.pp.row <- data.table(
        sim = i,
        test = "Weighted mode with SE from posterior predictive distribution",
        theta.sim = theta.sim[i],
        theta = mbe.row$theta,
        se = sd.pp$sd.wmode
      )
    }

    rbind(ivw.row, ivw.mr.row, bowden.row, bowden.mr.row, mbe.row, mbe.mr.row,
          egger.row, presso.row, raps.row,
          p.mle, p.mle.horse, wm.pp.row, mbe.pp.row, fill = TRUE)
  }

  cat("Running", N, "simulations on", mc.cores.outer, "outer core(s)...\n")
  sim.list <- parallel::mclapply(1:N, run_one_sim, mc.cores = mc.cores.outer)

  teststats.dt <- rbindlist(sim.list, fill = TRUE)
  teststats.dt[, z := theta / se]
  ## Default: normal reference distribution (MR-PRESSO rows already have pvalue from lm()).
  teststats.dt[is.na(pvalue), pvalue := 2 * pnorm(-abs(z))]
  ## rIVW (t): refer to t(J-1) — correct when phi is estimated from J instruments.
  teststats.dt[test == "Random effects IVW (t)", pvalue := 2 * pt(-abs(z), df = J - 1L)]
  teststats.dt
}

#' Simulate N MR datasets, run tests, summarise and save results.
#' @param N Number of simulations.
#' @param effect "null" (theta = 0) or "non_null" (theta = +-0.25). Under the null all tests
#'   are run (IVW, random-effects IVW, weighted median, MR-PRESSO with outlier tests, MR-RAPS,
#'   marginal likelihood, weighted-median PP). Under non_null only random-effects IVW,
#'   MRPRESSO raw, and marginal likelihood are compared.
#' @param slab_scale Scale of the slab component of the horseshoe prior on direct effects.
#' @param slab_df Degrees of freedom for the t-distribution used to simulate direct effects.
#' @param fraction_pleio Expected fraction of instruments with nonzero direct effects.
#' @param J Number of instruments per simulated dataset.
#' @returns Invisibly: summary data.table of test statistics; also saves an RDS file.
run_mr_simulation <- function(N, effect = c("null", "non_null"),
                               slab_scale, slab_df, fraction_pleio,
                               J = 10L, mc.cores.outer = 10L) {
  effect <- match.arg(effect)
  null <- effect == "null"
  set.seed(42)

  theta.sim <- if (null) rep(0, N) else 0.25 * sample(c(-1, 1), size = N, replace = TRUE)
  teststats.dt <- run_mr_tests(theta.sim,
    use_delta = use.delta, fraction_pleio = fraction_pleio,
    slab_scale = slab_scale, slab_df = slab_df, priorsd_theta = priorsd_theta,
    J = J,
    mc.cores.outer = mc.cores.outer)

  ## Summarise by test
  teststats.summary <- teststats.dt[, .(
    N = length(which(!is.na(z))),
    var.z = var(z, na.rm = TRUE),
    num.pos = sum(as.integer(pvalue < 0.001), na.rm = TRUE),
    type1.error = mean(pvalue < 0.001 & theta.sim == 0, na.rm = TRUE),
    power = mean(pvalue < 0.001 & sign(theta) == sign(theta.sim), na.rm = TRUE)
  ), by = test]

  if (null) {
    outlier_summary <- teststats.dt[, .(mean.outliers = mean(numoutliers, na.rm = TRUE)), by = test]
    teststats.summary[outlier_summary, on = "test", mean.outliers := i.mean.outliers]
    teststats.summary[, ratio.obsexp.pos := round(num.pos / (N * 0.001), 1)]
    saveRDS(teststats.summary, "MRteststats_null.RDS")
  } else {
    teststats.summary <- teststats.summary[
      test %in% c("Random effects IVW", "MR-Egger",
                  "MendelianRandomization random-effects IVW (normal)",
                  "MendelianRandomization random-effects IVW (t-dist)",
                  "Marginal likelihood (regularized horseshoe)", "Marginal likelihood (unregularized horseshoe)")]
    teststats.summary[, mse := teststats.dt[
      test %in% teststats.summary$test, round(mean((theta - theta.sim)^2), 4), by = test]$V1]
    teststats.summary[, mean.var := teststats.dt[
      test %in% teststats.summary$test, round(mean(se^2), 4), by = test]$V1]
    saveRDS(teststats.summary, paste0("MRteststats_theta_", mean(abs(theta.sim)), ".RDS"))
  }

  print(teststats.dt[, .(test, sim, theta.sim, theta, se)])
  if (null) {
    print(teststats.summary[, !c("power")])
  } else {
    print(teststats.summary[, .(test, mse, mean.var, power)])
  }
  invisible(teststats.summary)
}

######################################################

if (!exists(".sourced_by_run_null")) {
  set.seed(42)
  teststats.dt <- run_mr_tests(rep(0, 10L),
    use_delta = FALSE, fraction_pleio = fraction_pleio,
    slab_scale = slab_scale, slab_df = slab_df, priorsd_theta = priorsd_theta)
  print(teststats.dt[, .(test, sim, theta.sim, theta, se)])
}

## run_mr_simulation(N = 200L, effect = "null",
##   slab_scale = slab_scale, slab_df = slab_df, fraction_pleio = fraction_pleio)
## run_mr_simulation(N = 200L, effect = "non_null",
##   slab_scale = slab_scale, slab_df = slab_df, fraction_pleio = fraction_pleio)
