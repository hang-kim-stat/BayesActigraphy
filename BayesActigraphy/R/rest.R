# Resting state: truncated Dirichlet process mixture of Poisson distributions (stick-breaking
# weights Pi, rates Lambda, K components). Every rate has the base measure G0 = Gamma(shape,
# rate) truncated to (0, mu), so all resting rates stay below the active mean mu.

# Log-likelihood of resting counts (allocations summed out); computed in C++.
.rest_loglik <- function(yseg, Pi, Lambda) {
  cpp_rest_loglik(as.numeric(yseg), as.numeric(Pi), as.numeric(Lambda))
}

# Mixture allocations of the resting minutes idx (C++; same draws as
# sample.int(K, 1, prob = Pi * dpois(y, Lambda)) minute by minute).
.sample_allocations <- function(y_count, idx, Pi, Lambda, z) {
  if (!length(idx)) return(z)
  cpp_sample_allocations(as.numeric(y_count), as.integer(idx), as.numeric(Pi), as.numeric(Lambda), as.integer(z))
}

# After a change of the segmentation: drop the allocations of active minutes and draw them
# for resting minutes that have none.
.sync_allocations <- function(y_count, state_vec, Pi, Lambda, z) {
  active <- which(state_vec == 1L)
  rest <- which(state_vec == 2L)
  z[active] <- NA_integer_
  need <- rest[is.na(z[rest])]
  if (length(need)) z <- .sample_allocations(y_count, need, Pi, Lambda, z)
  z
}

# Stick-breaking weights given the allocations of the resting minutes; the stick fractions
# U are attached as attribute "U".
.update_weights <- function(z_rest, Kmax, alpha_dp) {
  M <- tabulate(z_rest, nbins = Kmax)
  U <- numeric(Kmax)
  if (Kmax > 1L) {
    tail_counts <- rev(cumsum(rev(M)))
    for (k in seq_len(Kmax - 1L)) {
      U[k] <- stats::rbeta(1L, 1 + M[k], alpha_dp + tail_counts[k + 1L])
    }
  }
  U[Kmax] <- 1
  Pi <- numeric(Kmax)
  remain <- 1
  for (k in seq_len(Kmax)) {
    Pi[k] <- remain * U[k]
    remain <- remain * (1 - U[k])
  }
  Pi <- Pi / sum(Pi)
  attr(Pi, "U") <- U
  Pi
}

# Gamma(shape, rate) draws truncated to (0, upper), by inversion on the log scale.
.rgamma_truncated <- function(shape, rate, upper) {
  lF <- stats::pgamma(upper, shape = shape, rate = rate, log.p = TRUE)
  v <- stats::qgamma(lF + log(stats::runif(length(shape))), shape = shape, rate = rate, log.p = TRUE)
  v[!is.finite(v) | v <= 0] <- upper * 0.5
  pmin(v, upper * (1 - 1e-12))
}

# Resting rates from their full conditionals (conjugate Gamma posteriors truncated to (0, mu)),
# given the allocations z of the minutes in idx.
.update_rates <- function(y_count, idx, z, Kmax, shape0, rate0, upper) {
  Lambda <- numeric(Kmax)
  for (k in seq_len(Kmax)) {
    members <- idx[z[idx] == k]
    Lambda[k] <- .rgamma_truncated(shape0 + sum(y_count[members]), rate0 + length(members), upper)
  }
  Lambda
}
