\name{fit_activity}
\alias{fit_activity}
\alias{print.BayesActigraphy}
\title{Bayesian segmentation of minute-level activity counts into active and resting periods}
\description{
Fits the reversible jump MCMC model to one subject's (or one simulated dataset's)
minute-level activity counts. Active periods follow a censored Gaussian process (counts
are latent intensities truncated at zero); resting periods follow a truncated Dirichlet
process mixture of Poisson distributions whose rates stay below the active mean; the
number and locations of the change points are estimated by birth, death, location and
edge moves. Priors, starting values and proposal settings are fixed inside the package
(listed in \code{fit$settings$fixed}).
}
\usage{
fit_activity(y, kernel = c("exponential", "matern32"), c = 5L,
             n_iter = 60000L, burnin = 30000L, thin = 1L, K = 50L,
             seed = NULL, verbose = TRUE)

\method{print}{BayesActigraphy}(x, digits = 3, ...)
}
\arguments{
\item{y}{Numeric vector of non-negative activity counts, one per minute, in time order
  (no missing values).}
\item{kernel}{Covariance kernel of the active Gaussian process: \code{"exponential"}
  (default) or \code{"matern32"} (Matern 3/2).}
\item{c}{Minimum length of an active or resting interval, in minutes (default 5).}
\item{n_iter}{Total number of MCMC iterations (default 60000).}
\item{burnin}{Number of initial iterations discarded (default 30000).}
\item{thin}{Thinning interval for the saved draws after burn-in (default 1).}
\item{K}{Truncation level of the resting-state Dirichlet process mixture (default 50).}
\item{seed}{Optional integer seed for reproducibility (\code{NULL}: no seed is set).}
\item{verbose}{Logical; print progress every 1000 iterations.}
\item{x}{An object returned by \code{fit_activity}.}
\item{digits}{Significant digits for printing.}
\item{...}{Not used.}
}
\value{
An object of class \code{"BayesActigraphy"}: a list with
\describe{
  \item{p_active}{posterior probability that each minute is active;}
  \item{draws}{saved draws of \code{mu}, \code{sigma2}, \code{l}, \code{gap_alpha}, the
    number of intervals and whether the first interval is active;}
  \item{metric_draws}{saved draws of the activity metrics AE (mean length of active
    intervals), DI (share of resting minutes with counts below the median active count)
    and ST (number of switches between states);}
  \item{acceptance}{acceptance rates of the Metropolis-Hastings steps and structural moves;}
  \item{final}{the state of the chain at the last iteration;}
  \item{call, settings}{the call and the settings used, including the fixed settings.}
}
}
\examples{
\donttest{
# A short artificial record: rest, an active bout, rest (a real analysis uses far more
# iterations, e.g. the defaults).
set.seed(1)
y <- c(rpois(120, 2) * rbinom(120, 1, 0.3), round(pmax(rnorm(60, 800, 300), 0)),
       rpois(120, 2) * rbinom(120, 1, 0.3))
fit <- fit_activity(y, n_iter = 2000, burnin = 1000, seed = 1, verbose = FALSE)
fit
}
}
