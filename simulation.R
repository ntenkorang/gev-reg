# =============================================================================
# Target-Aware Regularisation for Return-Level Estimation in
# Nonstationary Generalised Extreme Value Regression

#   Description:
#   Main simulation script. Implements the proposed return-level
#   regularisation (RL) estimator and the adaptive parameter-wise
#   benchmark (STD-Adapt), runs the three-scenario Monte Carlo
#   simulation study, and produces the Fort Collins real-data
#   illustration.
#
# Usage:
#   source("R/simulation.R")
#
# Output:
#   output/sim_final_R200.rds  — simulation results
#   figures/figure_re.pdf      — relative efficiency figure
#   figures/figure_fort_collins.pdf — Fort Collins application figure
#
# Requirements:
#   R (>= 4.0), mgcv, numDeriv, splines, parallel, beepr
# =============================================================================

suppressPackageStartupMessages({
  library(mgcv)
  library(numDeriv)
  library(splines)
  library(parallel)
})


# =============================================================================
# BLOCK 1: GEV CORE FUNCTIONS
# =============================================================================

#' GEV log-density (log-sigma parametrisation)
#'
#' @param y  scalar observation
#' @param mu location parameter
#' @param ls log-scale parameter
#' @param xi shape parameter
#' @return scalar log-density
gev_logdens <- function(y, mu, ls, xi) {
  s <- exp(ls)
  z <- (y - mu) / s
  u <- 1 + xi * z
  if (!is.finite(u) || u <= 1e-10) return(-Inf)
  if (abs(xi) < 1e-6) return(-ls - z - exp(-z))  # Gumbel limit
  -ls - (1 / xi + 1) * log(u) - u^(-1 / xi)
}


#' GEV return level
#'
#' @param mu,sigma,xi GEV parameters
#' @param T_ret return period
#' @return scalar return level z_T
gev_rl <- function(mu, sigma, xi, T_ret) {
  yp <- -log(1 - 1 / T_ret)
  if (abs(xi) < 1e-6) return(mu - sigma * log(yp))
  mu + sigma / xi * (yp^(-xi) - 1)
}


#' c_T(xi) and its first three derivatives w.r.t. xi
#'
#' c_T(xi) = (yp^{-xi} - 1) / xi,  yp = -log(1 - 1/T)
#'
#' @param xi  shape parameter value
#' @param T_ret return period
#' @return list with components c, dc, d2c, d3c
cT <- function(xi, T_ret) {
  yp  <- -log(1 - 1 / T_ret)
  lyp <- log(yp)
  eps <- 1e-5

  # Gumbel limit via L'Hopital
  if (abs(xi) < 1e-6) {
    return(list(
      c   = -lyp,
      dc  =  lyp^2 / 2,
      d2c = -lyp^3 / 3,
      d3c =  lyp^4 / 4
    ))
  }

  ypxi <- yp^(-xi)
  c    <- (ypxi - 1) / xi
  dc   <- (-lyp * ypxi * xi - (ypxi - 1)) / xi^2
  A    <- ypxi * (lyp^2 * xi^2 + 2 * lyp * xi + 2) - 2
  d2c  <- A / xi^3

  # Third derivative via central FD on d2c
  xi_p <- xi + eps; xi_m <- xi - eps
  A_p  <- yp^(-xi_p) * (lyp^2 * xi_p^2 + 2 * lyp * xi_p + 2) - 2
  A_m  <- yp^(-xi_m) * (lyp^2 * xi_m^2 + 2 * lyp * xi_m + 2) - 2
  d3c  <- (A_p / xi_p^3 - A_m / xi_m^3) / (2 * eps)

  list(c = c, dc = dc, d2c = d2c, d3c = d3c)
}


# =============================================================================
# BLOCK 2: SPLINE BASIS
# =============================================================================

#' Build a cubic regression spline smooth object via mgcv
#'
#' @param x vector of covariate values
#' @param K number of basis functions
make_sm <- function(x, K) {
  smoothCon(
    s(x, k = K, bs = "cr"),
    data        = data.frame(x = x),
    absorb.cons = FALSE
  )[[1]]
}


#' Predict spline basis matrix at new covariate values
#'
#' @param sm  smooth object from make_sm()
#' @param x_new vector of new covariate values
pred_B <- function(sm, x_new) {
  PredictMat(sm, data = data.frame(x = x_new))
}


#' Compute basis matrices and their first and second derivatives
#' at M quadrature points via central finite differences
#'
#' @param sm  smooth object
#' @param xr  two-element vector giving the covariate range
#' @param M   number of quadrature points (default 60)
quad_mats <- function(sm, xr, M = 60) {
  xq  <- seq(xr[1], xr[2], length.out = M)
  wq  <- rep(diff(xr) / M, M)
  eps <- 1e-5
  B   <- pred_B(sm, xq)
  Bp  <- pred_B(sm, pmin(xq + eps, xr[2] + eps))
  Bm  <- pred_B(sm, pmax(xq - eps, xr[1] - eps))
  list(
    xq  = xq,
    wq  = wq,
    B   = B,
    dB  = (Bp - Bm) / (2 * eps),
    d2B = (Bp - 2 * B + Bm) / eps^2
  )
}


# =============================================================================
# BLOCK 3: PARAMETER EXTRACTION
# =============================================================================

#' Extract GEV parameter vectors from spline coefficient vector
#'
#' @param beta  full coefficient vector (mu | sig | xi blocks)
#' @param Bmu,Bsig,Bxi  basis matrices at data points
#' @param Kmu,Ksig,Kxi  basis dimensions
extract <- function(beta, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi) {
  bmu  <- beta[seq_len(Kmu)]
  bsig <- beta[Kmu + seq_len(Ksig)]
  bxi  <- beta[Kmu + Ksig + seq_len(Kxi)]
  ls   <- as.vector(Bsig %*% bsig)
  list(
    mu   = as.vector(Bmu %*% bmu),
    lsig = ls,
    sig  = exp(ls),
    xi   = as.vector(Bxi %*% bxi),
    bmu  = bmu, bsig = bsig, bxi = bxi
  )
}


# =============================================================================
# BLOCK 4: LOG-LIKELIHOOD
# =============================================================================

#' GEV log-likelihood
loglik <- function(beta, y, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi) {
  p  <- extract(beta, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi)
  ll <- sum(mapply(gev_logdens, y, p$mu, p$lsig, p$xi))
  if (!is.finite(ll)) -Inf else ll
}


# =============================================================================
# BLOCK 5: ANALYTIC GEV SCORE
# =============================================================================

#' Analytic score vector of the GEV log-density
#'
#' Score components (log-sigma parametrisation):
#'   d/dmu  : (1 + 1/xi) * xi / (s*u) - t2/s
#'   d/dls  : -1 + (1 + 1/xi) * xi*z/u - t2*z
#'   d/dxi  : (1/xi^2)*log(u) - (1 + 1/xi)*z/u +
#'             t1*(-log(u)/xi^2 + z/(xi*u))
gev_score <- function(y, mu_v, lsig_v, xi_v) {
  n     <- length(y)
  sig_v <- exp(lsig_v)
  smu   <- numeric(n)
  sls   <- numeric(n)
  sxi   <- numeric(n)

  for (i in seq_len(n)) {
    z <- (y[i] - mu_v[i]) / sig_v[i]
    u <- 1 + xi_v[i] * z
    if (!is.finite(u) || u <= 1e-10) next

    if (abs(xi_v[i]) < 1e-6) {
      ez     <- exp(-z)
      smu[i] <-  (1 / sig_v[i]) * (1 - ez)
      sls[i] <- -1 + z * (1 - ez)
    } else {
      xi <- xi_v[i]; s <- sig_v[i]
      t1 <- u^(-1 / xi); t2 <- u^(-1 / xi - 1)
      smu[i] <-  (1 + 1/xi) * xi / (s * u) - t2 / s
      sls[i] <- -1 + (1 + 1/xi) * xi * z / u - t2 * z
      sxi[i] <-  (1/xi^2) * log(u) - (1 + 1/xi) * z / u +
                  t1 * (-log(u) / xi^2 + z / (xi * u))
    }
  }
  list(smu = smu, sls = sls, sxi = sxi)
}


#' Gradient of the negative log-likelihood w.r.t. beta
dnll <- function(beta, y, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi) {
  p  <- extract(beta, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi)
  sc <- gev_score(y, p$mu, p$lsig, p$xi)
  c(
    -as.vector(t(Bmu)  %*% sc$smu),
    -as.vector(t(Bsig) %*% sc$sls),
    -as.vector(t(Bxi)  %*% sc$sxi)
  )
}


# =============================================================================
# BLOCK 6: RETURN-LEVEL PENALTY AND GRADIENT
# =============================================================================

#' Return-level curvature z_T''(x) at quadrature points
#'
#' Implements equation (3) of the paper:
#'   z_T''(x) = mu''(x) + sigma''(x)*c_T(xi)
#'              + 2*sigma'(x)*c_T'(xi)*xi'(x)
#'              + sigma(x)*c_T''(xi)*[xi'(x)]^2
#'              + sigma(x)*c_T'(xi)*xi''(x)
rl_curv <- function(beta, qmu, qsig, qxi, Kmu, Ksig, Kxi, T_ret) {
  bmu  <- beta[seq_len(Kmu)]
  bsig <- beta[Kmu + seq_len(Ksig)]
  bxi  <- beta[Kmu + Ksig + seq_len(Kxi)]
  M    <- nrow(qmu$B)

  ls   <- as.vector(qsig$B   %*% bsig); sig  <- exp(ls)
  ls1  <- as.vector(qsig$dB  %*% bsig)
  ls2  <- as.vector(qsig$d2B %*% bsig)
  sig1 <- sig * ls1
  sig2 <- sig * (ls2 + ls1^2)
  mu2  <- as.vector(qmu$d2B  %*% bmu)
  xi   <- as.vector(qxi$B    %*% bxi)
  xi1  <- as.vector(qxi$dB   %*% bxi)
  xi2  <- as.vector(qxi$d2B  %*% bxi)

  z2 <- numeric(M)
  for (m in seq_len(M)) {
    ct    <- cT(xi[m], T_ret)
    z2[m] <- mu2[m] +
              sig2[m] * ct$c +
              2 * sig1[m] * ct$dc * xi1[m] +
              sig[m]  * ct$d2c * xi1[m]^2 +
              sig[m]  * ct$dc  * xi2[m]
  }
  z2
}


#' Return-level penalty J_RL and its analytic gradient w.r.t. beta
#'
#' @param beta   coefficient vector
#' @param T_ret  return period (penalty is indexed by T)
#' @param lambda penalty strength
#' @return list with components pen (scalar) and grad (vector)
rl_pen_grad <- function(beta, qmu, qsig, qxi,
                        Kmu, Ksig, Kxi, T_ret, lambda) {
  K <- Kmu + Ksig + Kxi
  if (lambda == 0) return(list(pen = 0, grad = rep(0, K)))

  bmu  <- beta[seq_len(Kmu)]
  bsig <- beta[Kmu + seq_len(Ksig)]
  bxi  <- beta[Kmu + Ksig + seq_len(Kxi)]
  M    <- nrow(qmu$B)

  ls   <- as.vector(qsig$B   %*% bsig); sig  <- exp(ls)
  ls1  <- as.vector(qsig$dB  %*% bsig)
  ls2  <- as.vector(qsig$d2B %*% bsig)
  sig1 <- sig * ls1; sig2 <- sig * (ls2 + ls1^2)
  mu2  <- as.vector(qmu$d2B  %*% bmu)
  xi   <- as.vector(qxi$B    %*% bxi)
  xi1  <- as.vector(qxi$dB   %*% bxi)
  xi2  <- as.vector(qxi$d2B  %*% bxi)

  cv   <- numeric(M); dcv  <- numeric(M)
  d2cv <- numeric(M); d3cv <- numeric(M)
  for (m in seq_len(M)) {
    ct      <- cT(xi[m], T_ret)
    cv[m]   <- ct$c;   dcv[m]  <- ct$dc
    d2cv[m] <- ct$d2c; d3cv[m] <- ct$d3c
  }

  z2   <- mu2 + sig2 * cv + 2 * sig1 * dcv * xi1 +
          sig * d2cv * xi1^2 + sig * dcv * xi2
  pen  <- lambda * sum(qmu$wq * z2^2)
  coef <- 2 * lambda * qmu$wq * z2

  # Gradient w.r.t. beta_mu
  gmu <- as.vector(t(qmu$d2B) %*% coef)

  # Gradient w.r.t. beta_sigma
  dz2_ds <- matrix(0, M, Ksig)
  for (k in seq_len(Ksig)) {
    ds  <- sig  * qsig$B[, k]
    ds1 <- sig  * (ls1 * qsig$B[, k] + qsig$dB[, k])
    ds2 <- sig2 * qsig$B[, k] +
           sig  * (qsig$d2B[, k] + 2 * ls1 * qsig$dB[, k])
    dz2_ds[, k] <- ds2 * cv + 2 * ds1 * dcv * xi1 +
                   ds  * d2cv * xi1^2 + ds * dcv * xi2
  }
  gsig <- as.vector(t(dz2_ds) %*% coef)

  # Gradient w.r.t. beta_xi
  dz2_dx <- matrix(0, M, Kxi)
  for (k in seq_len(Kxi)) {
    dx  <- qxi$B[, k]; dx1 <- qxi$dB[, k]; dx2 <- qxi$d2B[, k]
    dz2_dx[, k] <-
      sig2 * (dcv * dx) +
      2 * sig1 * (d2cv * dx * xi1 + dcv * dx1) +
      sig * (d3cv * dx * xi1^2 + 2 * d2cv * xi1 * dx1) +
      sig * (d2cv * dx * xi2   + dcv * dx2)
  }
  gxi <- as.vector(t(dz2_dx) %*% coef)

  list(pen = pen, grad = c(gmu, gsig, gxi))
}


# =============================================================================
# BLOCK 7: PENALISED OBJECTIVE AND GRADIENT
# =============================================================================

#' Negative penalised log-likelihood
#'
#' @param method one of "RL", "STD_ADAPT", "MLE"
#'   RL        : proposed return-level penalty on z_T''(x)
#'   STD_ADAPT : separate lambda_mu (location) and lambda_tail (scale+shape)
#'   MLE       : no penalty (unpenalised baseline)
neg_pl <- function(beta, y, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi,
                   Smu, Ssig, Sxi, qmu, qsig, qxi,
                   T_ret, lam_rl, lam_mu, lam_tail, method) {

  ll <- loglik(beta, y, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi)
  if (!is.finite(ll)) return(1e10)

  bmu  <- beta[seq_len(Kmu)]
  bsig <- beta[Kmu + seq_len(Ksig)]
  bxi  <- beta[Kmu + Ksig + seq_len(Kxi)]

  pen <- switch(method,
    RL = rl_pen_grad(
           beta, qmu, qsig, qxi, Kmu, Ksig, Kxi,
           T_ret, lam_rl)$pen,
    STD_ADAPT = as.numeric(
      lam_mu   * t(bmu)  %*% Smu  %*% bmu  +
      lam_tail * t(bsig) %*% Ssig %*% bsig +
      lam_tail * t(bxi)  %*% Sxi  %*% bxi),
    MLE = 0
  )
  -(ll - pen)
}


#' Analytic gradient of the negative penalised log-likelihood
neg_pl_grad <- function(beta, y, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi,
                        Smu, Ssig, Sxi, qmu, qsig, qxi,
                        T_ret, lam_rl, lam_mu, lam_tail, method) {

  g_nll <- dnll(beta, y, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi)
  bmu   <- beta[seq_len(Kmu)]
  bsig  <- beta[Kmu + seq_len(Ksig)]
  bxi   <- beta[Kmu + Ksig + seq_len(Kxi)]

  g_pen <- switch(method,
    RL = rl_pen_grad(
           beta, qmu, qsig, qxi, Kmu, Ksig, Kxi,
           T_ret, lam_rl)$grad,
    STD_ADAPT = 2 * c(
      lam_mu   * Smu  %*% bmu,
      lam_tail * Ssig %*% bsig,
      lam_tail * Sxi  %*% bxi),
    MLE = rep(0, length(beta))
  )
  g_nll + g_pen
}


# =============================================================================
# BLOCK 8: MODEL FITTER
# =============================================================================

#' Fit a penalised nonstationary GEV model
#'
#' @param y,x     observed block maxima and covariate
#' @param K       spline basis dimension (default 7)
#' @param T_ret   return period for RL penalty
#' @param lam_rl  RL penalty strength
#' @param lam_mu  STD_ADAPT location penalty
#' @param lam_tail STD_ADAPT scale+shape penalty
#' @param method  "RL", "STD_ADAPT", or "MLE"
#' @param maxit   maximum BFGS iterations
#' @return list with beta, conv, smooth objects, and basis dimensions
fit_gev <- function(y, x, K = 7, T_ret = 100,
                    lam_rl   = 0.01,
                    lam_mu   = 1.0,
                    lam_tail = 1.0,
                    method   = "RL",
                    maxit    = 500) {

  sm_mu  <- make_sm(x, K)
  sm_sig <- make_sm(x, K)
  sm_xi  <- make_sm(x, K)

  Bmu  <- sm_mu$X;  Kmu  <- ncol(Bmu);  Smu  <- sm_mu$S[[1]]
  Bsig <- sm_sig$X; Ksig <- ncol(Bsig); Ssig <- sm_sig$S[[1]]
  Bxi  <- sm_xi$X;  Kxi  <- ncol(Bxi);  Sxi  <- sm_xi$S[[1]]

  xr   <- range(x)
  qmu  <- quad_mats(sm_mu,  xr)
  qsig <- quad_mats(sm_sig, xr)
  qxi  <- quad_mats(sm_xi,  xr)

  # Initialise from stationary estimates projected onto spline bases
  proj <- function(B, v) {
    as.vector(solve(t(B) %*% B + 1e-6 * diag(ncol(B)),
                    t(B) %*% rep(v, nrow(B))))
  }
  beta0 <- c(
    proj(Bmu,  mean(y)),
    proj(Bsig, log(max(sd(y) * 0.7, 0.1))),
    proj(Bxi,  0.10)
  )

  obj <- function(b)
    neg_pl(b, y, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi,
           Smu, Ssig, Sxi, qmu, qsig, qxi,
           T_ret, lam_rl, lam_mu, lam_tail, method)

  gr <- function(b)
    neg_pl_grad(b, y, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi,
                Smu, Ssig, Sxi, qmu, qsig, qxi,
                T_ret, lam_rl, lam_mu, lam_tail, method)

  # Primary: BFGS with analytic gradients
  fit <- tryCatch(
    optim(beta0, obj, gr = gr, method = "BFGS",
          control = list(maxit = maxit, reltol = 1e-8)),
    error = function(e) list(convergence = 99, par = beta0, value = NA)
  )

  # Fallback: Nelder-Mead if BFGS fails
  if (fit$convergence != 0) {
    fit2 <- tryCatch(
      optim(beta0, obj, method = "Nelder-Mead",
            control = list(maxit = maxit * 10, reltol = 1e-6)),
      error = function(e) fit
    )
    if (!is.na(fit2$value) &&
        (is.na(fit$value) || fit2$value < fit$value)) fit <- fit2
  }

  list(
    beta   = fit$par,
    conv   = fit$convergence,
    sm_mu  = sm_mu,
    sm_sig = sm_sig,
    sm_xi  = sm_xi,
    Kmu    = Kmu,
    Ksig   = Ksig,
    Kxi    = Kxi
  )
}


# =============================================================================
# BLOCK 9: PREDICTION
# =============================================================================

#' Predict GEV parameters and return levels at new covariate values
#'
#' @param fit    fitted model object from fit_gev()
#' @param x_new  vector of new covariate values
#' @param T_ret  return period
#' @return list with mu, sigma, xi, and zT vectors
predict_gev <- function(fit, x_new, T_ret) {
  Bmu  <- pred_B(fit$sm_mu,  x_new)
  Bsig <- pred_B(fit$sm_sig, x_new)
  Bxi  <- pred_B(fit$sm_xi,  x_new)
  b    <- fit$beta
  Kmu  <- fit$Kmu; Ksig <- fit$Ksig; Kxi <- fit$Kxi

  mu    <- as.vector(Bmu  %*% b[seq_len(Kmu)])
  lsig  <- as.vector(Bsig %*% b[Kmu + seq_len(Ksig)])
  sigma <- exp(lsig)
  xi    <- as.vector(Bxi  %*% b[Kmu + Ksig + seq_len(Kxi)])
  zT    <- mapply(gev_rl, mu, sigma, xi, MoreArgs = list(T_ret = T_ret))

  list(mu = mu, sigma = sigma, xi = xi, zT = zT)
}


# =============================================================================
# BLOCK 10: DATA-GENERATING PROCESSES
# =============================================================================
#
# Three scenarios isolate distinct instability mechanisms:
#
#   Scenario 1 — Overparameterised location-only truth
#     mu(x) = 1 + 2x,  sigma = 1,  xi = 0.10
#     Both methods fit fully flexible models despite constant true tail.
#
#   Scenario 2 — Shape-driven tail instability
#     mu(x) = 1 + 2x,  sigma = exp(0.20),  xi(x) = 0.05 + 0.45x
#     Core amplification mechanism: c_T'(xi) and c_T''(xi) grow with T.
#
#   Scenario 3 — Boundary extrapolation stress
#     Training: x ~ U(0, 0.8);  Evaluation: [0, 1]
#     mu(x) = 1 + 2x,  sigma(x) = exp(0.20 + 0.30x),  xi(x) = 0.05 + 0.25x

#' Generate data from a nonstationary GEV model
#'
#' @param n        sample size
#' @param scenario one of "1", "2", "3"
#' @param x        optional covariate vector (sampled if NULL)
dgp <- function(n, scenario, x = NULL) {
  if (is.null(x))
    x <- if (scenario == "3") runif(n, 0, 0.8) else runif(n, 0, 1)

  p <- switch(scenario,
    `1` = list(mu = 1 + 2 * x,
               ls = rep(0,    n),
               xi = rep(0.10, n)),
    `2` = list(mu = 1 + 2 * x,
               ls = rep(0.20, n),
               xi = 0.05 + 0.45 * x),
    `3` = list(mu = 1 + 2 * x,
               ls = 0.20 + 0.30 * x,
               xi = 0.05 + 0.25 * x)
  )

  y <- mapply(function(mu, ls, xi) {
    u <- runif(1)
    gev_rl(mu, exp(ls), xi, 1 / (1 - u + 1e-10))
  }, p$mu, p$ls, p$xi)

  list(x = x, y = y, mu_true = p$mu,
       sig_true = exp(p$ls), xi_true = p$xi)
}


#' Compute true return levels and parameter functions at evaluation grid
#'
#' @param x_eval  evaluation grid (spans [0,1] including extrapolation zone)
#' @param scenario scenario label
#' @param T_ret   return period
true_vals <- function(x_eval, scenario, T_ret) {
  d  <- dgp(length(x_eval), scenario, x = x_eval)
  zT <- mapply(gev_rl, d$mu_true, d$sig_true, d$xi_true,
               MoreArgs = list(T_ret = T_ret))
  list(zT = zT, mu = d$mu_true, sig = d$sig_true, xi = d$xi_true)
}


#' Root mean squared error
rmse <- function(a, b) sqrt(mean((a - b)^2, na.rm = TRUE))


#' Integrated squared curvature of the fitted return-level curve
#'
#' Approximates int [z_T''(x)]^2 dx via the trapezoidal rule applied
#' to numerical second derivatives at the evaluation grid.
rl_curvature_integral <- function(fit, x_eval, T_ret) {
  if (is.null(fit) || fit$conv == 99) return(NA)
  n    <- length(x_eval)
  pred <- tryCatch(predict_gev(fit, x_eval, T_ret),
                   error = function(e) NULL)
  if (is.null(pred)) return(NA)
  zT <- pred$zT
  dx <- mean(diff(x_eval))

  # Central FD second derivative at interior points
  z2  <- (zT[3:n] - 2 * zT[2:(n - 1)] + zT[1:(n - 2)]) / dx^2
  h   <- diff(x_eval[2:(n - 1)])
  val <- sum(h * (z2[-length(z2)]^2 + z2[-1]^2) / 2)
  if (!is.finite(val) || val > 1e8) return(NA)
  val
}


# =============================================================================
# BLOCK 11: ORACLE TUNING
# =============================================================================

#' Oracle lambda selection for the proposed RL method
#'
#' Selects lambda_R minimising RMSE(z_hat_T, z_true_T) over the search grid.
oracle_rl <- function(y, x, K, T_ret, lambda_grid, x_eval, zT_true) {
  best_rmse <- Inf
  best_lam  <- lambda_grid[1]

  for (lam in lambda_grid) {
    fit <- tryCatch(
      fit_gev(y, x, K = K, T_ret = T_ret, lam_rl = lam, method = "RL"),
      error = function(e) NULL
    )
    if (is.null(fit) || fit$conv == 99) next
    pred <- tryCatch(predict_gev(fit, x_eval, T_ret),
                     error = function(e) NULL)
    if (is.null(pred)) next
    r <- rmse(pred$zT, zT_true)
    if (is.finite(r) && r < best_rmse) {
      best_rmse <- r; best_lam <- lam
    }
  }
  best_lam
}


#' Oracle tuning for STD-Adapt
#'
#' Joint search over (lambda_mu, lambda_tail) combinations.
#' Grid upper bound capped at 100 to prevent benchmark degeneracy
#' (see Section 2.6.4 of the paper).
oracle_std_adapt <- function(y, x, K, T_ret,
                             lam_mu_grid, lam_tail_grid,
                             x_eval, zT_true) {
  best_rmse  <- Inf
  best_lmu   <- lam_mu_grid[1]
  best_ltail <- lam_tail_grid[1]

  for (lmu in lam_mu_grid) {
    for (ltail in lam_tail_grid) {
      fit <- tryCatch(
        fit_gev(y, x, K = K, T_ret = T_ret,
                lam_mu = lmu, lam_tail = ltail,
                method = "STD_ADAPT"),
        error = function(e) NULL
      )
      if (is.null(fit) || fit$conv == 99) next
      pred <- tryCatch(predict_gev(fit, x_eval, T_ret),
                       error = function(e) NULL)
      if (is.null(pred)) next
      r <- rmse(pred$zT, zT_true)
      if (is.finite(r) && r < best_rmse) {
        best_rmse  <- r
        best_lmu   <- lmu
        best_ltail <- ltail
      }
    }
  }
  list(lam_mu = best_lmu, lam_tail = best_ltail)
}


# =============================================================================
# BLOCK 12: SINGLE MONTE CARLO REPLICATION
# =============================================================================

#' Run one Monte Carlo replication
#'
#' For each return period T:
#'   1. Compute true z_T at evaluation grid (oracle target)
#'   2. Oracle-tune and fit the proposed RL method
#'   3. Oracle-tune and fit STD-Adapt
#'   4. Fit unpenalised MLE (supplementary baseline)
#'   5. Record RMSE(z_T), RMSE(mu/sigma/xi), curvature ratio,
#'      and selected oracle lambdas
one_rep <- function(scenario, n, T_vec,
                    lam_rl_grid, lam_mu_grid, lam_tail_grid,
                    K      = 7,
                    x_eval = seq(0, 1, length.out = 200),
                    seed   = NULL) {

  if (!is.null(seed)) set.seed(seed)
  dat <- dgp(n, scenario)

  # MLE: fitted once, shared across all T
  fit_mle <- tryCatch(
    fit_gev(dat$y, dat$x, K = K, method = "MLE"),
    error = function(e) NULL
  )

  results <- list()

  for (T_ret in T_vec) {

    tv    <- true_vals(x_eval, scenario, T_ret)
    zT_tr <- tv$zT; mu_tr <- tv$mu
    sig_tr <- tv$sig; xi_tr <- tv$xi

    # Oracle-tune and fit RL
    lam_rl <- oracle_rl(
      dat$y, dat$x, K, T_ret, lam_rl_grid, x_eval, zT_tr)
    fit_rl <- tryCatch(
      fit_gev(dat$y, dat$x, K = K, T_ret = T_ret,
              lam_rl = lam_rl, method = "RL"),
      error = function(e) NULL
    )

    # Oracle-tune and fit STD-Adapt
    lams_std <- oracle_std_adapt(
      dat$y, dat$x, K, T_ret,
      lam_mu_grid, lam_tail_grid, x_eval, zT_tr)
    fit_std <- tryCatch(
      fit_gev(dat$y, dat$x, K = K, T_ret = T_ret,
              lam_mu   = lams_std$lam_mu,
              lam_tail = lams_std$lam_tail,
              method   = "STD_ADAPT"),
      error = function(e) NULL
    )

    # Evaluate RMSE metrics
    safe_eval <- function(fit) {
      if (is.null(fit) || fit$conv == 99)
        return(list(zT = NA, mu = NA, sig = NA, xi = NA))
      pred <- tryCatch(predict_gev(fit, x_eval, T_ret),
                       error = function(e) NULL)
      if (is.null(pred))
        return(list(zT = NA, mu = NA, sig = NA, xi = NA))
      list(
        zT  = rmse(pred$zT,    zT_tr),
        mu  = rmse(pred$mu,    mu_tr),
        sig = rmse(pred$sigma, sig_tr),
        xi  = rmse(pred$xi,    xi_tr)
      )
    }

    ev_rl  <- safe_eval(fit_rl)
    ev_std <- safe_eval(fit_std)
    ev_mle <- safe_eval(fit_mle)

    # Curvature ratio: RL/STD (< 1 means RL smoother)
    curv_rl  <- rl_curvature_integral(fit_rl,  x_eval, T_ret)
    curv_std <- rl_curvature_integral(fit_std, x_eval, T_ret)
    curv_ratio <- if (!is.na(curv_rl) && !is.na(curv_std) &&
                       curv_std > 0)
                    curv_rl / curv_std else NA

    key <- paste0("T", T_ret)
    results[[key]] <- list(
      zT           = c(RL = ev_rl$zT,  STD = ev_std$zT,  MLE = ev_mle$zT),
      mu           = c(RL = ev_rl$mu,  STD = ev_std$mu,  MLE = ev_mle$mu),
      sig          = c(RL = ev_rl$sig, STD = ev_std$sig, MLE = ev_mle$sig),
      xi           = c(RL = ev_rl$xi,  STD = ev_std$xi,  MLE = ev_mle$xi),
      curv_ratio   = curv_ratio,
      lam_rl       = lam_rl,
      lam_std_mu   = lams_std$lam_mu,
      lam_std_tail = lams_std$lam_tail
    )
  }
  results
}


# =============================================================================
# BLOCK 13: MONTE CARLO DRIVER
# =============================================================================

#' Run the full Monte Carlo simulation study
#'
#' @param scenarios    character vector of scenario labels
#' @param n            sample size per replication
#' @param R            number of Monte Carlo replications
#' @param T_vec        return periods to evaluate
#' @param lam_rl_grid  RL tuning grid
#' @param lam_mu_grid  STD-Adapt location tuning grid
#' @param lam_tail_grid STD-Adapt tail tuning grid (capped at 100)
#' @param K            spline basis dimension
#' @param n_cores      number of parallel cores (1 for sequential)
#' @return nested list of aggregated simulation results
run_sim <- function(scenarios      = c("1", "2", "3"),
                    n              = 300,
                    R              = 200,
                    T_vec          = c(20, 50, 100, 500),
                    lam_rl_grid    = c(1e-5, 1e-4, 1e-3, 1e-2, 1e-1),
                    lam_mu_grid    = c(1e-3, 1e-2, 1e-1, 1, 10),
                    lam_tail_grid  = c(1e-3, 1e-2, 1e-1, 1, 10),
                    K              = 7,
                    n_cores        = 1) {

  all <- list()

  for (sc in scenarios) {
    cat(sprintf("\n=== Scenario %s (R = %d) ===\n", sc, R))

    rep_fn <- function(r) {
      tryCatch(
        one_rep(sc, n, T_vec,
                lam_rl_grid, lam_mu_grid, lam_tail_grid,
                K = K, seed = 1000 * which(scenarios == sc) + r),
        error = function(e) NULL
      )
    }

    # Parallel execution (Windows-compatible via PSOCK cluster)
    reps <- if (n_cores > 1) {
      cl <- makeCluster(n_cores)
      clusterEvalQ(cl, suppressPackageStartupMessages({
        library(mgcv); library(numDeriv)
        library(splines); library(parallel)
      }))
      clusterExport(cl, ls(envir = globalenv()), envir = globalenv())
      out <- parLapply(cl, seq_len(R), rep_fn)
      stopCluster(cl)
      out
    } else {
      sc_list <- vector("list", R)
      for (r in seq_len(R)) {
        if (r %% 5 == 0) cat(sprintf("  rep %d/%d\n", r, R))
        sc_list[[r]] <- rep_fn(r)
      }
      sc_list
    }

    # Aggregate results
    T_keys <- paste0("T", T_vec)
    agg    <- list()

    for (key in T_keys) {
      for (metric in c("zT", "mu", "sig", "xi")) {
        mat <- do.call(rbind, lapply(reps, function(r) {
          if (is.null(r)) return(c(RL = NA, STD = NA, MLE = NA))
          r[[key]][[metric]]
        }))
        agg[[key]][[metric]] <- list(
          mean    = colMeans(mat, na.rm = TRUE),
          sd      = apply(mat, 2, sd, na.rm = TRUE),
          n_valid = sum(complete.cases(mat))
        )
      }

      curv_vec <- sapply(reps, function(r) {
        if (is.null(r)) NA else r[[key]]$curv_ratio
      })
      agg[[key]]$curv_ratio <- list(
        mean = mean(curv_vec, na.rm = TRUE),
        sd   = sd(curv_vec,   na.rm = TRUE)
      )

      lam_rl_vec   <- sapply(reps, function(r)
                        if (is.null(r)) NA else r[[key]]$lam_rl)
      lam_mu_vec   <- sapply(reps, function(r)
                        if (is.null(r)) NA else r[[key]]$lam_std_mu)
      lam_tail_vec <- sapply(reps, function(r)
                        if (is.null(r)) NA else r[[key]]$lam_std_tail)

      mode_val <- function(v) {
        v <- v[!is.na(v)]
        if (length(v) == 0) return(NA)
        as.numeric(names(sort(table(v), decreasing = TRUE)[1]))
      }

      agg[[key]]$lam_diag <- list(
        rl_mode   = mode_val(lam_rl_vec),
        mu_mode   = mode_val(lam_mu_vec),
        tail_mode = mode_val(lam_tail_vec),
        rl_at_boundary  =
          mean(lam_rl_vec == min(lam_rl_grid),   na.rm = TRUE) > 0.2 ||
          mean(lam_rl_vec == max(lam_rl_grid),   na.rm = TRUE) > 0.2,
        std_at_boundary =
          mean(lam_tail_vec == max(lam_tail_grid), na.rm = TRUE) > 0.2
      )
    }

    all[[sc]] <- agg
    cat(sprintf("  done — %d valid reps\n",
                agg[[T_keys[1]]][["zT"]]$n_valid))
  }
  all
}


# =============================================================================
# BLOCK 14: RESULTS DISPLAY
# =============================================================================

#' Print simulation results to console
#'
#' Reports return-level RMSE, RE, curvature ratio, parameter RMSE,
#' and oracle lambda diagnostics for each scenario.
print_sim <- function(results, T_vec = c(20, 50, 100, 500)) {

  sc_labels <- c(
    `1` = "1: Overparameterised location-only  (sigma=1, xi=0.10)",
    `2` = "2: Shape-driven tail instability    (xi=0.05+0.45x)",
    `3` = "3: Boundary extrapolation stress    (train U(0,0.8), eval [0,1])"
  )

  T_hdr <- paste(sprintf("%12s", paste0("T=", T_vec)), collapse = "")

  for (sc in names(results)) {
    cat("\n", strrep("=", 74), "\n")
    cat(" Scenario", sc_labels[sc], "\n")
    cat(strrep("=", 74), "\n")

    cat("\nPrimary: Return-Level RMSE  [mean (SD)]\n")
    cat(sprintf("  %-10s%s\n", "Method", T_hdr))
    cat("  ", strrep("-", 58), "\n")

    for (meth in c("RL", "STD", "MLE")) {
      label <- switch(meth,
                      RL  = "Proposed  ",
                      STD = "STD-Adapt ",
                      MLE = "MLE (appx)")
      vals <- sapply(paste0("T", T_vec), function(k) {
        m <- results[[sc]][[k]][["zT"]]$mean[meth]
        s <- results[[sc]][[k]][["zT"]]$sd[meth]
        if (is.na(m)) sprintf("%12s", "NA")
        else sprintf("%12s", sprintf("%.3f(%.2f)", m, s))
      })
      cat(sprintf("  %-10s%s\n", label, paste(vals, collapse = "")))
    }

    cat(sprintf("  %-10s", "RE(STD/RL)"))
    for (k in paste0("T", T_vec)) {
      rl  <- results[[sc]][[k]][["zT"]]$mean["RL"]
      std <- results[[sc]][[k]][["zT"]]$mean["STD"]
      if (!is.na(rl) && !is.na(std) && rl > 0)
        cat(sprintf("%12s", sprintf("%.2fx", std / rl)))
      else cat(sprintf("%12s", "--"))
    }
    cat("\n")

    cat(sprintf("  %-10s", "Curv.ratio"))
    for (k in paste0("T", T_vec)) {
      cr <- results[[sc]][[k]]$curv_ratio$mean
      if (!is.na(cr) && is.finite(cr))
        cat(sprintf("%12s", sprintf("%.4f", cr)))
      else cat(sprintf("%12s", "--"))
    }
    cat("  [RL/STD: <1 means RL smoother]\n")

    cat("\nSecondary: Parameter RMSE  [mean]\n")
    cat(sprintf("  %-8s %-10s%s\n", "Param", "Method", T_hdr))
    cat("  ", strrep("-", 58), "\n")

    for (param in c("mu", "sig", "xi")) {
      plabel <- switch(param, mu = "mu", sig = "sigma", xi = "xi   ")
      for (meth in c("RL", "STD")) {
        mlabel <- switch(meth, RL = "Proposed  ", STD = "STD-Adapt ")
        vals <- sapply(paste0("T", T_vec), function(k) {
          m <- results[[sc]][[k]][[param]]$mean[meth]
          if (is.na(m)) sprintf("%12s", "NA")
          else sprintf("%12.4f", m)
        })
        cat(sprintf("  %-8s %-10s%s\n", plabel, mlabel,
                    paste(vals, collapse = "")))
      }
    }

    cat("\nOracle lambda diagnostics  [mode across reps]\n")
    cat(sprintf("  %-18s%s\n", "Parameter", T_hdr))
    cat("  ", strrep("-", 58), "\n")

    cat(sprintf("  %-18s", "RL lambda_R"))
    for (k in paste0("T", T_vec)) {
      v  <- results[[sc]][[k]]$lam_diag$rl_mode
      bd <- results[[sc]][[k]]$lam_diag$rl_at_boundary
      flag <- if (!is.na(bd) && bd) "*" else " "
      cat(sprintf("%12s",
                  if (is.na(v)) "NA" else paste0(v, flag)))
    }
    cat("\n")

    cat(sprintf("  %-18s", "STD lambda_tail"))
    for (k in paste0("T", T_vec)) {
      v  <- results[[sc]][[k]]$lam_diag$tail_mode
      bd <- results[[sc]][[k]]$lam_diag$std_at_boundary
      flag <- if (!is.na(bd) && bd) "*" else " "
      cat(sprintf("%12s",
                  if (is.na(v)) "NA" else paste0(v, flag)))
    }
    cat("\n  (* = >20% of reps hit grid boundary)\n")
  }
  cat("\n", strrep("=", 74), "\n")
}


# =============================================================================
# BLOCK 15: GRADIENT VERIFICATION
# =============================================================================

#' Verify analytic gradients against Richardson finite differences
#'
#' Checks all three methods (RL, STD_ADAPT, MLE). Maximum relative error
#' should be below 1e-2 for verification to pass; in practice errors
#' are typically below 1e-8.
verify_grads <- function(scenario  = "2",
                         n         = 60,
                         K         = 5,
                         T_ret     = 100,
                         lam_rl    = 0.01,
                         lam_mu    = 1,
                         lam_tail  = 1) {

  cat("=== Gradient verification ===\n")
  set.seed(1)
  d <- dgp(n, scenario)

  sm_mu  <- make_sm(d$x, K); sm_sig <- make_sm(d$x, K)
  sm_xi  <- make_sm(d$x, K)
  Bmu  <- sm_mu$X;  Kmu  <- ncol(Bmu);  Smu  <- sm_mu$S[[1]]
  Bsig <- sm_sig$X; Ksig <- ncol(Bsig); Ssig <- sm_sig$S[[1]]
  Bxi  <- sm_xi$X;  Kxi  <- ncol(Bxi);  Sxi  <- sm_xi$S[[1]]
  xr   <- range(d$x)
  qmu  <- quad_mats(sm_mu,  xr)
  qsig <- quad_mats(sm_sig, xr)
  qxi  <- quad_mats(sm_xi,  xr)

  proj <- function(B, v)
    solve(t(B) %*% B + 1e-6 * diag(ncol(B)),
          t(B) %*% rep(v, nrow(B)))
  b0 <- c(proj(Bmu,  mean(d$y)),
          proj(Bsig, log(sd(d$y) * 0.7)),
          proj(Bxi,  0.1))

  for (meth in c("RL", "STD_ADAPT", "MLE")) {
    fd <- numDeriv::grad(
      function(bb)
        neg_pl(bb, d$y, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi,
               Smu, Ssig, Sxi, qmu, qsig, qxi,
               T_ret, lam_rl, lam_mu, lam_tail, meth),
      b0, method = "Richardson")

    an <- neg_pl_grad(
      b0, d$y, Bmu, Bsig, Bxi, Kmu, Ksig, Kxi,
      Smu, Ssig, Sxi, qmu, qsig, qxi,
      T_ret, lam_rl, lam_mu, lam_tail, meth)

    rel <- max(abs(fd - an) / (abs(fd) + 1e-8))
    cat(sprintf("  %-12s max rel err: %.2e   PASS: %s\n",
                meth, rel, rel < 0.01))
  }
}


# =============================================================================
# BLOCK 16: MAIN SIMULATION RUN
# =============================================================================

cat("Step 1 — Gradient verification\n")
verify_grads(scenario = "2", n = 60, K = 5, T_ret = 100)

cat("\nStep 2 — Final simulation (R = 200)\n\n")

set.seed(2025)
results <- run_sim(
  scenarios     = c("1", "2", "3"),
  n             = 300,
  R             = 200,
  T_vec         = c(20, 50, 100, 500),
  lam_rl_grid   = c(1e-5, 1e-4, 1e-3, 1e-2, 1e-1),
  lam_mu_grid   = c(1e-3, 1e-2, 1e-1, 1, 10, 100),
  lam_tail_grid = c(1e-3, 1e-2, 1e-1, 1, 10, 100),
  K             = 7,
  n_cores       = 1   # set to detectCores() - 1 for parallel
)

print_sim(results)
saveRDS(results, "output/sim_final_R200.rds")
cat("\nSimulation complete. Results saved to output/sim_final_R200.rds\n")

if (requireNamespace("beepr", quietly = TRUE)) beepr::beep(3)


# =============================================================================
# BLOCK 17: FORT COLLINS REAL DATA APPLICATION
# =============================================================================
#
# Data: annual maximum daily precipitation (inches)
# Location: Fort Collins, Colorado, USA
# Period: 1900--1999  (n = 100 annual maxima)
# Source: Katz, R.W., Parlange, M.B. and Naveau, P. (2002).
#         Statistics of extremes in hydrology.
#         Advances in Water Resources, 25(8-12), 1287-1304.

cat("\n=== Fort Collins Real Data Application ===\n\n")

fort <- c(
  1.89, 2.37, 2.04, 2.58, 1.94, 2.51, 1.81, 1.96, 3.36, 1.01,
  1.70, 2.91, 2.16, 1.65, 2.74, 1.47, 2.06, 2.47, 2.44, 1.77,
  1.95, 2.34, 1.57, 1.92, 2.39, 1.97, 1.52, 2.25, 2.36, 2.33,
  1.47, 1.96, 2.42, 1.71, 3.36, 2.42, 2.51, 1.18, 2.20, 1.76,
  2.14, 2.63, 1.96, 2.23, 2.04, 1.89, 2.32, 1.93, 2.52, 2.47,
  1.62, 2.01, 2.14, 1.66, 2.57, 2.26, 1.57, 1.72, 2.51, 2.36,
  2.11, 1.99, 2.59, 2.33, 1.83, 1.75, 2.74, 2.48, 2.44, 1.96,
  2.31, 2.47, 2.00, 2.81, 2.64, 1.89, 2.42, 1.77, 2.08, 2.30,
  2.15, 1.93, 2.37, 2.19, 2.49, 2.51, 1.84, 2.65, 2.41, 2.30,
  2.13, 2.44, 2.27, 2.69, 2.36, 2.08, 2.44, 2.30, 2.51, 2.27
)

year      <- 1900:1999
x         <- (year - mean(year)) / sd(year)   # standardised covariate
x_eval    <- seq(min(x), max(x), length.out = 200)
year_eval <- x_eval * sd(year) + mean(year)

# Fit both methods
# Tuning parameters fixed to provide a transparent illustrative comparison
# (values within the range identified as effective in the simulation study)
cat("Fitting proposed (RL) method...\n")
fit_rl_fc <- fit_gev(fort, x, K = 5, T_ret = 100,
                     lam_rl = 0.01, method = "RL")

cat("Fitting STD-Adapt benchmark...\n")
fit_std_fc <- fit_gev(fort, x, K = 5, T_ret = 100,
                      lam_mu = 0.1, lam_tail = 1,
                      method = "STD_ADAPT")

cat(sprintf("Convergence — Proposed: %d   STD-Adapt: %d\n\n",
            fit_rl_fc$conv, fit_std_fc$conv))

# Predictions at evaluation grid
p_rl_100  <- predict_gev(fit_rl_fc,  x_eval, 100)
p_std_100 <- predict_gev(fit_std_fc, x_eval, 100)
p_rl_500  <- predict_gev(fit_rl_fc,  x_eval, 500)
p_std_500 <- predict_gev(fit_std_fc, x_eval, 500)

# Table: fitted return levels at selected years
years_report <- c(1900, 1920, 1940, 1960, 1980, 2000)
x_report     <- (years_report - mean(year)) / sd(year)

cat("=== Fitted return levels at selected years (inches) ===\n\n")
for (T_ret in c(20, 100, 500)) {
  p_rl  <- predict_gev(fit_rl_fc,  x_report, T_ret)
  p_std <- predict_gev(fit_std_fc, x_report, T_ret)
  cat(sprintf("T = %d years\n", T_ret))
  cat(sprintf("%-6s  %-12s  %-12s\n", "Year", "Proposed", "STD-Adapt"))
  for (i in seq_along(years_report)) {
    cat(sprintf("%-6d  %-12.3f  %-12.3f\n",
                years_report[i], p_rl$zT[i], p_std$zT[i]))
  }
  cat("\n")
}

# ---- Figure 1: Fort Collins return-level curves ----
pdf("figures/figure_fort_collins.pdf", width = 9, height = 5)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1.5), family = "serif")

ylim_100 <- range(c(p_rl_100$zT, p_std_100$zT, fort)) * c(0.92, 1.08)
plot(year, fort, pch = 16, cex = 0.55, col = "grey60",
     xlab = "Year",
     ylab = "Annual maximum precipitation (inches)",
     main = expression(paste("(a)  ", italic(T), " = 100 years")),
     ylim = ylim_100, las = 1, bty = "l")
lines(year_eval, p_std_100$zT, col = "#D55E00", lwd = 2.2, lty = 2)
lines(year_eval, p_rl_100$zT,  col = "#0072B2", lwd = 2.2, lty = 1)
legend("topright",
       legend = c("Observed", "Proposed (RL)", "STD-Adapt"),
       col    = c("grey60", "#0072B2", "#D55E00"),
       lty    = c(NA, 1, 2), pch = c(16, NA, NA),
       lwd    = c(NA, 2.2, 2.2), pt.cex = 0.8,
       bty    = "n", cex = 0.85)

ylim_500 <- range(c(p_rl_500$zT, p_std_500$zT, fort)) * c(0.92, 1.12)
plot(year, fort, pch = 16, cex = 0.55, col = "grey60",
     xlab = "Year",
     ylab = "Annual maximum precipitation (inches)",
     main = expression(paste("(b)  ", italic(T), " = 500 years")),
     ylim = ylim_500, las = 1, bty = "l")
lines(year_eval, p_std_500$zT, col = "#D55E00", lwd = 2.2, lty = 2)
lines(year_eval, p_rl_500$zT,  col = "#0072B2", lwd = 2.2, lty = 1)
legend("topright",
       legend = c("Observed", "Proposed (RL)", "STD-Adapt"),
       col    = c("grey60", "#0072B2", "#D55E00"),
       lty    = c(NA, 1, 2), pch = c(16, NA, NA),
       lwd    = c(NA, 2.2, 2.2), pt.cex = 0.8,
       bty    = "n", cex = 0.85)
dev.off()
cat("figures/figure_fort_collins.pdf saved\n")

# ---- Figure 2: Relative efficiency across scenarios ----
# RE values from the R = 200 simulation (Table 1 of the paper)
T_vec_fig <- c(20, 50, 100, 500)
re_s1     <- c(1.54, 1.59, 1.65, 1.82)   # Scenario 1
re_s2     <- c(1.68, 2.00, 2.16, 2.66)   # Scenario 2
re_s3     <- c(2.34, 3.01, 3.56, 5.35)   # Scenario 3

pdf("figures/figure_re.pdf", width = 7, height = 5)
par(mar = c(4.5, 4.5, 2.5, 1.5), family = "serif")

plot(T_vec_fig, re_s3, type = "b", pch = 17, lty = 1, lwd = 2.2,
     col = "#009E73", ylim = c(1, 6),
     xlab = "Return period T (years)",
     ylab = expression(paste("Relative efficiency  RE(", italic(T), ")")),
     main = paste("Relative efficiency across return periods",
                  "and instability mechanisms"),
     log = "x", xaxt = "n", las = 1, bty = "l")
axis(1, at = T_vec_fig, labels = T_vec_fig)
lines(T_vec_fig, re_s2, type = "b", pch = 15, lty = 2,
      lwd = 2.2, col = "#E69F00")
lines(T_vec_fig, re_s1, type = "b", pch = 16, lty = 3,
      lwd = 2.2, col = "#56B4E9")
abline(h = 1, lty = 1, col = "grey50", lwd = 1)
text(x = 500, y = 1.07, "RE = 1  (no gain)",
     col = "grey50", adj = 1, cex = 0.8)
legend("topright",
       legend = c("Scenario 3: Boundary extrapolation",
                  "Scenario 2: Shape-driven instability",
                  "Scenario 1: Overparameterised"),
       col  = c("#009E73", "#E69F00", "#56B4E9"),
       lty  = c(1, 2, 3), pch = c(17, 15, 16), lwd = 2.2,
       bty  = "n", cex = 0.82)
dev.off()
cat("figures/figure_re.pdf saved\n")

cat("\nAll outputs complete.\n")
