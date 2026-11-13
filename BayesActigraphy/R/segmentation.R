# Segmentation bookkeeping. A segmentation of minutes 1..T is stored as the change points
# s = (0 = s_1 < s_2 < ... < s_M = T) and the state of the first interval (start_state:
# 1 = active, 2 = rest); interval j = (s_j, s_{j+1}] and states alternate.

# One element of a candidate vector x (also when x has length 1; sample(x, 1) would then
# sample from 1:x).
.sample1 <- function(x) x[sample.int(length(x), 1L)]

.segment_state <- function(j, start_state) {
  if (((j - 1L) %% 2L) == 0L) start_state else 3L - start_state
}

.state_vector <- function(s, start_state, Tn = utils::tail(s, 1L)) {
  out <- integer(Tn)
  for (j in seq_len(length(s) - 1L)) {
    out[(s[j] + 1L):s[j + 1L]] <- .segment_state(j, start_state)
  }
  out
}

# Interval lengths minus the minimum length c (NULL if some interval is shorter than c).
.gaps <- function(s, m) {
  g <- diff(s) - m
  if (any(g < 0)) return(NULL)
  as.integer(g)
}

# (s, start_state) from a vector of labels (active_value = active, anything else = rest).
.labels_to_segmentation <- function(labels, active_value, m) {
  a <- ifelse(labels == active_value, 1L, 2L)
  Tn <- length(a)
  s <- as.integer(c(0L, which(diff(a) != 0L), Tn))
  if (is.null(.gaps(s, m))) stop("segmentation violates the minimum interval length c = ", m)
  list(s = s, start_state = as.integer(a[1L]))
}

# Starting segmentation: minutes with counts at or below the `frac` quantile start as rest
# (with ties, e.g. many zeros, more may qualify); then, so that every interval has length
# >= c, (i) a shorter non-rest stretch becomes rest, and (ii) a shorter rest stretch is
# extended to length c by adding the neighbouring minute with the smaller count.
.initial_segmentation <- function(y, m, frac) {
  Tn <- length(y)
  stopifnot(Tn >= m, frac > 0, frac < 1)
  rest <- y <= stats::quantile(y, frac, names = FALSE)
  repeat {
    r <- rle(rest)
    if (all(r$lengths >= m)) break
    ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
    k <- which(r$lengths < m)[1L]
    if (!r$values[k]) {
      rest[starts[k]:ends[k]] <- TRUE
    } else {
      a <- starts[k]; b <- ends[k]
      while (b - a + 1L < m) {
        left <- if (a > 1L) y[a - 1L] else Inf
        right <- if (b < Tn) y[b + 1L] else Inf
        if (left <= right) a <- a - 1L else b <- b + 1L
      }
      rest[a:b] <- TRUE
    }
  }
  .labels_to_segmentation(ifelse(rest, 2L, 3L), active_value = 3L, m = m)
}

# Prior of the segmentation given the number of intervals: Dirichlet-multinomial on the
# gaps g (interval lengths minus c) with concentration alpha. Its total mass is 1 for every
# number of intervals, so the implied prior on the number of change points is uniform.
.log_prior_gaps <- function(g, alpha) {
  if (length(g) < 1L || alpha <= 0 || any(g < 0) || any(g != floor(g))) return(-Inf)
  K <- length(g)
  R <- sum(g)
  lgamma(R + 1) - sum(lgamma(g + 1)) +
    lgamma(K * alpha) - lgamma(R + K * alpha) +
    sum(lgamma(g + alpha)) - K * lgamma(alpha)
}

.log_prior_start_state <- function(start_state, p_active) {
  if (start_state == 1L) log(p_active) else log1p(-p_active)
}

.log_prior_gap_alpha <- function(alpha, shape, rate) {
  if (alpha <= 0) return(-Inf)
  stats::dgamma(alpha, shape = shape, rate = rate, log = TRUE)
}

# ---- Birth and death moves ----
# Birth: eligible intervals have length >= 3c (splittable into three pieces >= c), chosen
# with probability proportional to length. Death: eligible intervals are the interior ones
# (all but the first and the last), chosen with probability proportional to 1 / length.
# Both return the eligible interval indices and their log selection probabilities.
.birth_selection <- function(s, m) {
  len <- diff(s)
  idx <- which(len >= 3L * m)
  w <- len[idx]
  list(idx = idx, logp = log(w) - log(sum(w)))
}

.death_selection <- function(s) {
  K <- length(s) - 1L
  if (K < 3L) return(list(idx = integer(), logp = numeric()))
  idx <- 2L:(K - 1L)
  w <- 1 / diff(s)[idx]
  list(idx = idx, logp = log(w) - log(sum(w)))
}

# Number of new change-point pairs inside an interval of length L leaving three pieces
# >= c: choose(L - 3c + 2, 2), on the log scale.
.log_n_pairs <- function(L, m) lchoose(L - 3L * m + 2L, 2L)

# A pair drawn uniformly from those pairs for the interval (left, right] (rejection
# sampling from pairs of distinct positions in [left + c, right - c]).
.draw_pair <- function(left, right, m) {
  pos <- seq.int(left + m, right - m)
  if (length(pos) < 2L || right - left < 3L * m) stop("interval too short for a birth")
  repeat {
    ij <- sort(sample.int(length(pos), 2L))
    if (pos[ij[2L]] - pos[ij[1L]] >= m) return(as.integer(pos[ij]))
  }
}

# Edge birth: the first (last) interval can receive a new change point if its length >= 2c.
.edge_birth_sides <- function(s, m) {
  lens <- diff(s)
  out <- character()
  if (lens[1L] >= 2L * m) out <- c(out, "left")
  if (lens[length(lens)] >= 2L * m) out <- c(out, "right")
  out
}
