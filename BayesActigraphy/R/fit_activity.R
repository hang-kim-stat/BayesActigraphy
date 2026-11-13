#' Bayesian segmentation of minute-level activity counts into active and resting periods
#'
#' Fits the reversible jump MCMC model to one subject's (or one simulated dataset's)
#' minute-level activity counts. Active periods follow a censored Gaussian process
#' (counts are latent intensities truncated at zero); resting periods follow a truncated
#' Dirichlet process mixture of Poisson distributions whose rates stay below the active
#' mean; the number and locations of the change points are estimated by birth, death,
#' location and edge moves. Priors, starting values and proposal settings are fixed
#' inside the package (see \code{R/settings.R}).
#'
#' @param y Numeric vector of non-negative activity counts, one per minute, in time order
#'   (no missing values).
#' @param kernel Covariance kernel of the active Gaussian process: \code{"exponential"}
#'   (default) or \code{"matern32"} (Matern 3/2).
#' @param c Minimum length of an active or resting interval, in minutes (default 5).
#' @param n_iter Total number of MCMC iterations (default 60000).
#' @param burnin Number of initial iterations discarded (default 30000).
#' @param thin Thinning interval for the saved draws after burn-in (default 1).
#' @param K Truncation level of the resting-state Dirichlet process mixture (default 50).
#' @param seed Optional integer seed for reproducibility (\code{NULL}: no seed is set).
#' @param verbose Logical; print progress every 1000 iterations.
#'
#' @return An object of class \code{"BayesActigraphy"}: a list with
#' \describe{
#'   \item{p_active}{posterior probability that each minute is active;}
#'   \item{draws}{saved draws of \code{mu}, \code{sigma2}, \code{l}, \code{gap_alpha}, the
#'     number of intervals and whether the first interval is active;}
#'   \item{metric_draws}{saved draws of the activity metrics AE (mean length of active
#'     intervals), DI (share of resting minutes with counts below the median active count)
#'     and ST (number of switches between states);}
#'   \item{acceptance}{acceptance rates of the Metropolis-Hastings steps and structural moves;}
#'   \item{final}{the state of the chain at the last iteration;}
#'   \item{call, settings}{the call and the settings used.}
#' }
#'
#' @examples
#' \donttest{
#' # A short artificial record: rest, an active bout, rest (a real analysis uses far more
#' # iterations, e.g. the defaults).
#' set.seed(1)
#' y <- c(rpois(120, 2) * rbinom(120, 1, 0.3), round(pmax(rnorm(60, 800, 300), 0)),
#'        rpois(120, 2) * rbinom(120, 1, 0.3))
#' fit <- fit_activity(y, n_iter = 2000, burnin = 1000, seed = 1, verbose = FALSE)
#' fit
#' }
#' @export
fit_activity <- function(y, kernel = c("exponential", "matern32"), c = 5L,
                         n_iter = 60000L, burnin = 30000L, thin = 1L, K = 50L,
                         seed = NULL, verbose = TRUE) {
  cl <- match.call()
  kernel <- match.arg(kernel)
  if (!is.numeric(y) || anyNA(y) || any(!is.finite(y))) stop("y must be a numeric vector without missing or infinite values")
  if (any(y < 0)) stop("y must be non-negative")
  if (sum(y > 0) < 2L) stop("y must contain at least two positive counts")
  .check_count <- function(x, nm, lower) {
    if (length(x) != 1L || !is.numeric(x) || is.na(x) || x != round(x) || x < lower)
      stop(nm, " must be a single integer >= ", lower)
    as.integer(x)
  }
  c <- .check_count(c, "c", 1L)
  n_iter <- .check_count(n_iter, "n_iter", 2L)
  burnin <- .check_count(burnin, "burnin", 0L)
  thin <- .check_count(thin, "thin", 1L)
  K <- .check_count(K, "K", 2L)
  if (burnin >= n_iter) stop("burnin must be smaller than n_iter")
  if (n_iter - burnin < thin) stop("no draws would be saved: n_iter - burnin must be at least thin")
  if (length(y) < 2L * c) stop("y is too short for the minimum interval length c")
  if (!is.null(seed)) seed <- .check_count(seed, "seed", -.Machine$integer.max)
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) stop("verbose must be TRUE or FALSE")

  t0 <- proc.time()[["elapsed"]]
  out <- .run_sampler(y = y, kernel = kernel, m = c, n_iter = n_iter, burnin = burnin, thin = thin,
                      Kmax = K, seed = seed, verbose = verbose)
  out$call <- cl
  out$settings <- list(kernel = kernel, c = c, n_iter = n_iter, burnin = burnin, thin = thin, K = K,
                       seed = seed, n_minutes = length(y), fixed = .ba_settings(),
                       elapsed_seconds = proc.time()[["elapsed"]] - t0)
  class(out) <- "BayesActigraphy"
  out
}

#' @export
print.BayesActigraphy <- function(x, digits = 3, ...) {
  st <- x$settings
  cat("BayesActigraphy fit:", st$n_minutes, "minutes,", st$kernel, "kernel, c =", st$c, ", K =", st$K, "\n")
  cat("Iterations:", st$n_iter, "(burn-in", st$burnin, ", thin", st$thin, "),", nrow(x$draws), "saved draws\n")
  cat("Posterior means:\n")
  pm <- c(colMeans(x$draws[, c("mu", "sigma2", "l", "gap_alpha", "n_intervals")]),
          colMeans(x$metric_draws[, c("AE", "DI", "ST")], na.rm = TRUE))
  print(signif(pm, digits))
  invisible(x)
}
