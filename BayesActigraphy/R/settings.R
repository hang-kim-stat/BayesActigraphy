# Fixed settings of the method, grouped by role. They are not user arguments; to change
# one, edit it here. Notation follows the paper: T = number of minutes, c = minimum interval
# length, K = truncation of the resting-state Dirichlet process mixture.

.ba_settings <- function() {
  list(
    # ---- Prior distributions ----
    prior = list(
      # Active mean (Web Appendix A1): mu ~ N(mu_mu, sigma_mu2), mu_mu ~ N(a, b) (b = variance),
      # sigma_mu2 ~ IG(c, d). (Here c is the paper's hyperparameter, not the minimum interval length.)
      mu_hyper = c(a = 0, b = 100, c = 0.001, d = 0.001),
      # Active variance (Web Appendix A1): sigma2 ~ Gamma(shape, rate = shape / (mean_frac * v0)),
      # where v0 is the sample variance of the nonzero counts of the data being fitted;
      # prior mean mean_frac * v0.
      sigma2 = c(shape = 10, mean_frac = 0.04),
      # Range parameter: l ~ Gamma(shape, rate) for the exponential kernel; for the Matern 3/2
      # kernel, the prior implied by this one through the same lag-1 correlation.
      l = c(shape = 10, rate = 5),
      # Base measure G0 of the resting Poisson rates: Gamma(shape, rate) (mean 200), truncated
      # to (0, mu) so that every resting rate stays below the active mean.
      rest_rate = c(shape = 20, rate = 0.1),
      # Concentration alpha of the resting Dirichlet process, U_j ~ Beta(1, alpha) (fixed).
      stick_alpha = 1,
      # Concentration g_alpha of the Dirichlet-multinomial prior on the gaps between change
      # points (Web Appendix A4.1): g_alpha ~ Gamma(shape, rate).
      gap_alpha = c(shape = 4, rate = 2),
      # Prior probability that the first interval is active (Web Appendix A4.4).
      p_start_active = 0.5
    ),

    # ---- Starting values ----
    init = list(
      rest_frac = 0.5,       # at least this share of the minutes (the smallest counts) start as rest
      states_warmup = 5000L, # iterations with the segmentation held at its start (at most burnin / 2)
      l = 2,                 # starting range parameter
      gap_alpha = 2          # starting Dirichlet-multinomial concentration
      # mu and sigma2 start at the mean and variance of the nonzero counts; the resting rates
      # start equally spaced on (mu / K, 0.9 mu) with equal weights.
    ),

    # ---- Random-walk proposal standard deviations ----
    proposal = list(
      mu = 100,            # mu (normal random walk)
      log_sigma2 = 0.2,    # log sigma2
      log_l = 0.2,         # log l
      log_gap_alpha = 0.1  # log gap_alpha
    ),

    # ---- Structural moves on the segmentation (one per iteration; Web Appendix A4) ----
    # location = the paper's "update" move (moves one change point); birth / death: add or
    # remove an interval (chosen with probability proportional to its length / inverse length);
    # edge_birth / edge_death: add or remove an interval at the start or end of the record.
    # sample() normalizes the weights, so the move probabilities are 4/15, 1/5, 1/5, 1/6, 1/6.
    # The two zero-probability entries are never selected; they are kept because the
    # move-type draw (sample() with prob) depends on the full probability vector, and removing
    # them would change the random-number stream and hence the results for a given seed.
    # The move probabilities enter the acceptance probabilities of the birth / death and
    # edge-birth / edge-death moves (Web Appendix A4), so each move and its reverse satisfy
    # detailed balance and the chain has the joint posterior distribution as its stationary
    # distribution.
    moves = c(location = 0.20, birth = 0.15, death = 0.15, none_1 = 0, none_2 = 0,
              edge_birth = 0.125, edge_death = 0.125),

    # ---- Numerical settings ----
    computation = list(
      grid_n = 201L  # grid points for the zero-run integrals of the censored exponential likelihood
    )
  )
}
