# Active state: censored Gaussian process. Within an active interval, latent intensities
# x ~ N(mu 1, sigma2 Sigma) (no nugget) and the count is y_t = max(x_t, 0). The likelihoods
# are computed in C++ (src/BayesActigraphy.cpp):
#   exponential kernel: exact AR(1) forward recursion, with the latent values in runs of
#     zero counts integrated over (-Inf, 0] on a grid;
#   Matern 3/2 kernel: forward filter over (level, slope) with a Gaussian approximation at
#     zero counts (exact when an interval has no zeros).
# Active intervals are independent given (mu, sigma2, l).

.active_loglik <- function(yseg, pars, kernel, grid_n) {
  if (kernel == "matern32") return(cpp_censored_m32_loglik(as.numeric(yseg), pars$mu, pars$sigma2, pars$l))
  cpp_censored_exp_loglik(as.numeric(yseg), pars$mu, pars$sigma2, pars$l, as.integer(grid_n))
}

# Sum over all active intervals of the segmentation.
.all_active_loglik <- function(y, s, start_state, pars, kernel, grid_n) {
  if (kernel == "matern32")
    return(cpp_all_active_m32_loglik(as.numeric(y), as.integer(s), as.integer(start_state), pars$mu, pars$sigma2, pars$l))
  cpp_all_active_exp_loglik(as.numeric(y), as.integer(s), as.integer(start_state), pars$mu, pars$sigma2, pars$l,
                            as.integer(grid_n))
}

# Prior of l: Gamma(shape, rate) (exponential kernel). For the Matern 3/2 kernel
# (matched = TRUE), the prior implied by l_E ~ Gamma(shape, rate) for the exponential range
# with the same lag-1 correlation: (1 + sqrt(3)/l) exp(-sqrt(3)/l) = exp(-1/l_E).
.log_prior_l <- function(l, shape, rate, matched = FALSE) {
  if (l <= 0) return(-Inf)
  if (!isTRUE(matched)) return(stats::dgamma(l, shape = shape, rate = rate, log = TRUE))
  a <- sqrt(3) / l; lr <- log1p(a) - a
  stats::dgamma(-1 / lr, shape = shape, rate = rate, log = TRUE) + log(3) - 2 * log(l) - log(l + sqrt(3)) - 2 * log(-lr)
}

# One update of (mu_mu, sigma_mu2, mu, sigma2, l) given the segmentation, with the latent
# values at zero counts integrated out:
#   mu_mu, sigma_mu2: exact Gibbs steps (they depend only on mu);
#   mu:     random-walk Metropolis-Hastings. The occupied resting rates are integrated out
#           of this step: with their conditional prior G0 truncated to (0, mu) and their
#           conjugate Gamma posteriors given the allocations (shape_k, rate_k), the mu full
#           conditional gains sum_k [log G_k(mu) - log F(mu)] (G_k = posterior CDF,
#           F = prior CDF); all rates are redrawn given the new mu afterwards;
#   sigma2: random-walk Metropolis-Hastings on log sigma2;
#   l:      random-walk Metropolis-Hastings on log l.
# lam: list(shape, rate) of the occupied components' posteriors and (shape0, rate0) of G0.
.update_theta <- function(y, s, start_state, pars, kernel, grid_n, mu_hyper, sigma2_shape, sigma2_rate,
                          l_prior, l_matched, prop, lam) {
  acc <- c(mu = NA_integer_, sigma2 = NA_integer_, l = NA_integer_)
  ll_cur <- .all_active_loglik(y, s, start_state, pars, kernel, grid_n)
  a_mu <- mu_hyper[["a"]]; b_mu <- mu_hyper[["b"]]
  log_mu_prior <- function(mm) {
    if (!(mm > 0)) return(-Inf)
    stats::dnorm(mm, pars$mu_mu, sqrt(pars$sigma_mu2), log = TRUE) +
      sum(stats::pgamma(mm, shape = lam$shape, rate = lam$rate, log.p = TRUE)) -
      length(lam$shape) * stats::pgamma(mm, shape = lam$shape0, rate = lam$rate0, log.p = TRUE)
  }
  log_sigma2_prior <- function(s2) stats::dgamma(s2, shape = sigma2_shape, rate = sigma2_rate, log = TRUE)
  # mu_mu and sigma_mu2
  prec_mumu <- 1 / pars$sigma_mu2 + 1 / b_mu
  mean_mumu <- (pars$mu / pars$sigma_mu2 + a_mu / b_mu) / prec_mumu
  pars$mu_mu <- stats::rnorm(1L, mean_mumu, sqrt(1 / prec_mumu))
  pars$sigma_mu2 <- 1 / stats::rgamma(1L, shape = mu_hyper[["c"]] + 0.5,
                                      rate = mu_hyper[["d"]] + (pars$mu - pars$mu_mu)^2 / 2)
  # mu
  q <- pars; q$mu <- stats::rnorm(1L, pars$mu, prop$mu)
  lp_q <- log_mu_prior(q$mu)
  ll_q <- if (is.finite(lp_q)) .all_active_loglik(y, s, start_state, q, kernel, grid_n) else -Inf
  log_acc <- ll_q - ll_cur + lp_q - log_mu_prior(pars$mu)
  acc["mu"] <- 0L
  if (log(stats::runif(1L)) < log_acc) { pars <- q; ll_cur <- ll_q; acc["mu"] <- 1L }
  # sigma2
  q <- pars; lq <- stats::rnorm(1L, log(pars$sigma2), prop$log_sigma2); q$sigma2 <- exp(lq)
  ll_q <- .all_active_loglik(y, s, start_state, q, kernel, grid_n)
  log_acc <- ll_q - ll_cur + log_sigma2_prior(q$sigma2) - log_sigma2_prior(pars$sigma2) + lq - log(pars$sigma2)
  acc["sigma2"] <- 0L
  if (log(stats::runif(1L)) < log_acc) { pars <- q; ll_cur <- ll_q; acc["sigma2"] <- 1L }
  # l
  q <- pars; lq <- stats::rnorm(1L, log(pars$l), prop$log_l); q$l <- exp(lq)
  ll_q <- .all_active_loglik(y, s, start_state, q, kernel, grid_n)
  log_acc <- ll_q - ll_cur +
    .log_prior_l(q$l, l_prior[["shape"]], l_prior[["rate"]], l_matched) -
    .log_prior_l(pars$l, l_prior[["shape"]], l_prior[["rate"]], l_matched) +
    lq - log(pars$l)
  acc["l"] <- 0L
  if (log(stats::runif(1L)) < log_acc) { pars <- q; ll_cur <- ll_q; acc["l"] <- 1L }
  list(pars = pars, acc = acc)
}
