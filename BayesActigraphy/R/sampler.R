# The reversible jump MCMC sampler. Each iteration:
#   1. updates (mu_mu, sigma_mu2, mu, sigma2, l) given the segmentation, then redraws the
#      resting rates given mu;
#   2. updates the resting mixture (allocations, rates, weights) by blocked Gibbs steps;
#   3. updates gap_alpha by random-walk Metropolis-Hastings;
#   4. proposes one structural move on the segmentation (after the warm-up in which the
#      segmentation is held at its starting value).
# Internal: called by fit_activity(), which checks the arguments.

.run_sampler <- function(y, kernel, m, n_iter, burnin, thin, Kmax, seed, verbose) {
  S <- .ba_settings()
  pr <- S$prior
  prop <- S$proposal
  grid_n <- S$computation$grid_n
  if (!is.null(seed)) set.seed(seed)
  y <- as.numeric(y)
  Tn <- length(y)

  move_probs <- S$moves / sum(S$moves)
  states_warmup <- as.integer(min(S$init$states_warmup, burnin %/% 2L))
  l_matched <- kernel == "matern32"
  sigma2_shape <- pr$sigma2[["shape"]]
  sigma2_rate <- pr$sigma2[["shape"]] / (pr$sigma2[["mean_frac"]] * stats::var(y[y > 0]))
  shape0 <- pr$rest_rate[["shape"]]
  rate0 <- pr$rest_rate[["rate"]]
  stick_alpha <- pr$stick_alpha
  p_start <- pr$p_start_active

  # ---- Starting values ----
  init <- .initial_segmentation(y, m, S$init$rest_frac)
  s <- init$s
  start_state <- init$start_state
  g <- .gaps(s, m)
  if (is.null(g)) stop("the starting segmentation violates the minimum interval length")

  y_count <- round(y)
  nz <- y[y != 0]
  mu0 <- if (length(nz)) mean(nz) else mean(y)
  sig0 <- if (length(nz) > 1L) stats::var(nz) else max(stats::var(y), 1)
  if (!is.finite(sig0) || sig0 <= 0) sig0 <- 1
  pars <- list(mu = mu0, sigma2 = sig0, l = S$init$l, mu_mu = pr$mu_hyper[["a"]], sigma_mu2 = pr$mu_hyper[["b"]])

  Lambda <- seq(max(1e-6, mu0 / Kmax), 0.9 * mu0, length.out = Kmax)
  Pi <- rep(1 / Kmax, Kmax)
  if (!(pars$mu > max(Lambda))) stop("the starting active mean must exceed every starting resting rate")
  mix <- list(Pi = Pi, Lambda = Lambda)
  gap_alpha <- S$init$gap_alpha

  state_vec <- .state_vector(s, start_state, Tn)
  z <- rep(NA_integer_, Tn)
  z <- .sync_allocations(y_count, state_vec, mix$Pi, mix$Lambda, z)

  # ---- Storage ----
  n_save <- floor((n_iter - burnin) / thin)
  p_active_sum <- numeric(Tn)
  saved <- 0L
  tr_iter <- integer(n_save); tr_mu <- numeric(n_save); tr_sigma2 <- numeric(n_save)
  tr_l <- numeric(n_save); tr_gap_alpha <- numeric(n_save); tr_nint <- integer(n_save)
  tr_start <- integer(n_save)
  md_AE <- numeric(n_save); md_DI <- numeric(n_save); md_ST <- numeric(n_save)
  accept <- c(location = 0L, birth = 0L, death = 0L, edge_birth = 0L, edge_death = 0L,
              mu = 0L, sigma2 = 0L, l = 0L, gap_alpha = 0L)
  tries <- accept
  current_metrics <- .activity_metrics(y, state_vec == 1L)

  log_prior_seg <- function(ss, st, ga) {
    gg <- .gaps(ss, m)
    if (is.null(gg)) return(-Inf)
    .log_prior_gaps(gg, ga) + .log_prior_start_state(st, p_start)
  }
  seg_ll <- function(yseg, state) {
    if (state == 1L) .active_loglik(yseg, pars, kernel, grid_n) else .rest_loglik(yseg, mix$Pi, mix$Lambda)
  }

  for (iter in seq_len(n_iter)) {
    seg_changed <- FALSE

    # ---- 1. Active parameters (resting rates integrated out of the mu step) ----
    alloc_i <- which(!is.na(z))
    occ_k <- tabulate(z[alloc_i], nbins = Kmax) > 0
    n_k <- tabulate(z[alloc_i], nbins = Kmax)
    s_k <- numeric(Kmax)
    if (length(alloc_i)) { agg <- rowsum(y_count[alloc_i], z[alloc_i]); s_k[as.integer(rownames(agg))] <- agg[, 1] }
    lam <- list(shape = shape0 + s_k[occ_k], rate = rate0 + n_k[occ_k], shape0 = shape0, rate0 = rate0)
    upd <- .update_theta(y, s, start_state, pars, kernel, grid_n, pr$mu_hyper, sigma2_shape, sigma2_rate,
                         pr$l, l_matched, prop, lam)
    pars <- upd$pars
    mix$Lambda <- .update_rates(y_count, alloc_i, z, Kmax, shape0, rate0, pars$mu)
    for (nm in c("mu", "sigma2", "l")) {
      tries[nm] <- tries[nm] + 1L
      accept[nm] <- accept[nm] + upd$acc[[nm]]
    }

    # ---- 2. Resting mixture ----
    state_vec <- .state_vector(s, start_state, Tn)
    rest_idx <- which(state_vec == 2L)
    if (length(rest_idx)) {
      z <- .sample_allocations(y_count, rest_idx, mix$Pi, mix$Lambda, z)
      mix$Lambda <- .update_rates(y_count, rest_idx, z, Kmax, shape0, rate0, pars$mu)
      mix$Pi <- .update_weights(z[rest_idx], Kmax, stick_alpha)
    }
    z[state_vec == 1L] <- NA_integer_

    # ---- 3. gap_alpha ----
    tries["gap_alpha"] <- tries["gap_alpha"] + 1L
    log_ga_q <- stats::rnorm(1L, log(gap_alpha), prop$log_gap_alpha)
    ga_q <- exp(log_ga_q)
    log_acc <- .log_prior_gaps(g, ga_q) - .log_prior_gaps(g, gap_alpha) +
      (.log_prior_gap_alpha(ga_q, pr$gap_alpha[["shape"]], pr$gap_alpha[["rate"]]) -
         .log_prior_gap_alpha(gap_alpha, pr$gap_alpha[["shape"]], pr$gap_alpha[["rate"]])) +
      log_ga_q - log(gap_alpha)
    if (log(stats::runif(1L)) < log_acc) {
      gap_alpha <- ga_q
      accept["gap_alpha"] <- accept["gap_alpha"] + 1L
    }

    # ---- 4. One structural move ----
    if (iter > states_warmup) {
      move <- sample(names(move_probs), 1L, prob = move_probs)

      if (move == "location") {
        tries["location"] <- tries["location"] + 1L
        nint <- length(s) - 1L
        if (nint >= 2L) {
          j <- .sample1(2L:nint)
          cand <- setdiff(seq.int(s[j - 1L] + m, s[j + 1L] - m), s[j])
          if (length(cand)) {
            sjq <- .sample1(cand)
            st1 <- .segment_state(j - 1L, start_state)
            st2 <- .segment_state(j, start_state)
            sp <- s; sp[j] <- sjq
            gp <- .gaps(sp, m)
            log_acc <- seg_ll(y[(s[j - 1L] + 1L):sjq], st1) +
              seg_ll(y[(sjq + 1L):s[j + 1L]], st2) -
              seg_ll(y[(s[j - 1L] + 1L):s[j]], st1) -
              seg_ll(y[(s[j] + 1L):s[j + 1L]], st2) +
              .log_prior_gaps(gp, gap_alpha) - .log_prior_gaps(g, gap_alpha)
            if (log(stats::runif(1L)) < log_acc) {
              s <- sp; g <- gp; seg_changed <- TRUE
              accept["location"] <- accept["location"] + 1L
            }
          }
        }

      } else if (move == "birth") {
        tries["birth"] <- tries["birth"] + 1L
        sel <- .birth_selection(s, m)
        if (length(sel$idx)) {
          pos <- sample.int(length(sel$idx), 1L, prob = exp(sel$logp))
          j <- sel$idx[pos]
          L <- s[j + 1L] - s[j]
          u <- .draw_pair(s[j], s[j + 1L], m)
          st <- .segment_state(j, start_state)
          alt <- 3L - st
          sp <- c(s[seq_len(j)], u, s[(j + 1L):length(s)])
          gp <- .gaps(sp, m)
          # Reverse move: the death from S' that removes the new interval j + 1.
          rsel <- .death_selection(sp)
          rpos <- match(j + 1L, rsel$idx)
          stopifnot(!is.na(rpos), !is.null(gp))
          log_q_f <- log(move_probs["birth"]) + sel$logp[pos] - .log_n_pairs(L, m)
          log_q_r <- log(move_probs["death"]) + rsel$logp[rpos]
          log_acc <- seg_ll(y[(s[j] + 1L):u[1L]], st) +
            seg_ll(y[(u[1L] + 1L):u[2L]], alt) +
            seg_ll(y[(u[2L] + 1L):s[j + 1L]], st) -
            seg_ll(y[(s[j] + 1L):s[j + 1L]], st) +
            .log_prior_gaps(gp, gap_alpha) - .log_prior_gaps(g, gap_alpha) +
            log_q_r - log_q_f
          if (log(stats::runif(1L)) < log_acc) {
            s <- as.integer(sp); g <- gp; seg_changed <- TRUE
            accept["birth"] <- accept["birth"] + 1L
          }
        }

      } else if (move == "death") {
        tries["death"] <- tries["death"] + 1L
        sel <- .death_selection(s)
        if (length(sel$idx)) {
          pos <- sample.int(length(sel$idx), 1L, prob = exp(sel$logp))
          j <- sel$idx[pos]
          st_mid <- .segment_state(j, start_state)
          st_outer <- 3L - st_mid
          sp <- s[-c(j, j + 1L)]
          gp <- .gaps(sp, m)
          # Reverse move: the birth from S' that splits the merged interval j - 1 (length
          # >= 3c, so always eligible) back into the three removed pieces.
          L_merged <- s[j + 2L] - s[j - 1L]
          rsel <- .birth_selection(sp, m)
          rpos <- match(j - 1L, rsel$idx)
          stopifnot(!is.na(rpos))
          log_q_f <- log(move_probs["death"]) + sel$logp[pos]
          log_q_r <- log(move_probs["birth"]) + rsel$logp[rpos] - .log_n_pairs(L_merged, m)
          log_acc <- seg_ll(y[(s[j - 1L] + 1L):s[j + 2L]], st_outer) -
            seg_ll(y[(s[j - 1L] + 1L):s[j]], st_outer) -
            seg_ll(y[(s[j] + 1L):s[j + 1L]], st_mid) -
            seg_ll(y[(s[j + 1L] + 1L):s[j + 2L]], st_outer) +
            .log_prior_gaps(gp, gap_alpha) - .log_prior_gaps(g, gap_alpha) +
            log_q_r - log_q_f
          if (log(stats::runif(1L)) < log_acc) {
            s <- as.integer(sp); g <- gp; seg_changed <- TRUE
            accept["death"] <- accept["death"] + 1L
          }
        }

      } else if (move == "edge_birth") {
        tries["edge_birth"] <- tries["edge_birth"] + 1L
        sides <- .edge_birth_sides(s, m)
        if (length(sides)) {
          side <- sample(sides, 1L)
          nint <- length(s) - 1L
          if (side == "left") {
            D <- s[2L] - s[1L]
            cut <- .sample1(seq.int(s[1L] + m, s[2L] - m))
            old_st <- start_state
            new_start <- 3L - start_state
            sp <- append(s, cut, after = 1L)
            gp <- .gaps(sp, m)
            log_q_f <- log(move_probs["edge_birth"]) - log(length(sides)) - log(D - 2L * m + 1L)
            log_q_r <- log(move_probs["edge_death"]) - log(2)
            log_acc <- seg_ll(y[1L:cut], new_start) +
              seg_ll(y[(cut + 1L):s[2L]], old_st) -
              seg_ll(y[1L:s[2L]], old_st) +
              log_prior_seg(sp, new_start, gap_alpha) - log_prior_seg(s, start_state, gap_alpha) +
              log_q_r - log_q_f
            if (log(stats::runif(1L)) < log_acc) {
              s <- as.integer(sp); g <- gp; start_state <- new_start; seg_changed <- TRUE
              accept["edge_birth"] <- accept["edge_birth"] + 1L
            }
          } else {
            D <- utils::tail(diff(s), 1L)
            left <- s[length(s) - 1L]
            right <- s[length(s)]
            cut <- .sample1(seq.int(left + m, right - m))
            old_st <- .segment_state(nint, start_state)
            new_st <- 3L - old_st
            sp <- append(s, cut, after = length(s) - 1L)
            gp <- .gaps(sp, m)
            log_q_f <- log(move_probs["edge_birth"]) - log(length(sides)) - log(D - 2L * m + 1L)
            log_q_r <- log(move_probs["edge_death"]) - log(2)
            log_acc <- seg_ll(y[(left + 1L):cut], old_st) +
              seg_ll(y[(cut + 1L):right], new_st) -
              seg_ll(y[(left + 1L):right], old_st) +
              log_prior_seg(sp, start_state, gap_alpha) - log_prior_seg(s, start_state, gap_alpha) +
              log_q_r - log_q_f
            if (log(stats::runif(1L)) < log_acc) {
              s <- as.integer(sp); g <- gp; seg_changed <- TRUE
              accept["edge_birth"] <- accept["edge_birth"] + 1L
            }
          }
        }

      } else if (move == "edge_death") {
        tries["edge_death"] <- tries["edge_death"] + 1L
        nint <- length(s) - 1L
        if (nint >= 2L) {
          side <- sample(c("left", "right"), 1L)
          if (side == "left") {
            old_st1 <- start_state
            old_st2 <- 3L - start_state
            new_start <- old_st2
            sp <- s[-2L]
            gp <- .gaps(sp, m)
            sides_rev <- .edge_birth_sides(sp, m)
            if (!is.na(match("left", sides_rev))) {
              D <- sp[2L] - sp[1L]
              log_q_f <- log(move_probs["edge_death"]) - log(2)
              log_q_r <- log(move_probs["edge_birth"]) - log(length(sides_rev)) - log(D - 2L * m + 1L)
              log_acc <- seg_ll(y[1L:s[3L]], new_start) -
                seg_ll(y[1L:s[2L]], old_st1) -
                seg_ll(y[(s[2L] + 1L):s[3L]], old_st2) +
                log_prior_seg(sp, new_start, gap_alpha) - log_prior_seg(s, start_state, gap_alpha) +
                log_q_r - log_q_f
              if (log(stats::runif(1L)) < log_acc) {
                s <- as.integer(sp); g <- gp; start_state <- new_start; seg_changed <- TRUE
                accept["edge_death"] <- accept["edge_death"] + 1L
              }
            }
          } else {
            left <- s[length(s) - 2L]
            mid <- s[length(s) - 1L]
            right <- s[length(s)]
            st1 <- .segment_state(nint - 1L, start_state)
            st2 <- .segment_state(nint, start_state)
            sp <- s[-(length(s) - 1L)]
            gp <- .gaps(sp, m)
            sides_rev <- .edge_birth_sides(sp, m)
            if (!is.na(match("right", sides_rev))) {
              D <- utils::tail(diff(sp), 1L)
              log_q_f <- log(move_probs["edge_death"]) - log(2)
              log_q_r <- log(move_probs["edge_birth"]) - log(length(sides_rev)) - log(D - 2L * m + 1L)
              log_acc <- seg_ll(y[(left + 1L):right], st1) -
                seg_ll(y[(left + 1L):mid], st1) -
                seg_ll(y[(mid + 1L):right], st2) +
                log_prior_seg(sp, start_state, gap_alpha) - log_prior_seg(s, start_state, gap_alpha) +
                log_q_r - log_q_f
              if (log(stats::runif(1L)) < log_acc) {
                s <- as.integer(sp); g <- gp; seg_changed <- TRUE
                accept["edge_death"] <- accept["edge_death"] + 1L
              }
            }
          }
        }
      }
    }

    if (seg_changed) {
      state_vec <- .state_vector(s, start_state, Tn)
      z <- .sync_allocations(y_count, state_vec, mix$Pi, mix$Lambda, z)
      current_metrics <- .activity_metrics(y, state_vec == 1L)
    }

    if (iter > burnin && ((iter - burnin) %% thin == 0L)) {
      saved <- saved + 1L
      p_active_sum <- p_active_sum + (state_vec == 1L)
      tr_iter[saved] <- iter; tr_mu[saved] <- pars$mu; tr_sigma2[saved] <- pars$sigma2
      tr_l[saved] <- pars$l; tr_gap_alpha[saved] <- gap_alpha; tr_nint[saved] <- length(s) - 1L
      tr_start[saved] <- start_state
      md_AE[saved] <- current_metrics[["AE"]]; md_DI[saved] <- current_metrics[["DI"]]
      md_ST[saved] <- current_metrics[["ST"]]
    }

    if (verbose && iter %% 1000L == 0L) {
      message(sprintf("iteration %d / %d: intervals = %d, mu = %.1f, sigma2 = %.1f, l = %.3f",
                      iter, n_iter, length(s) - 1L, pars$mu, pars$sigma2, pars$l))
    }
  }

  list(
    p_active = p_active_sum / saved,
    draws = data.frame(iter = tr_iter, mu = tr_mu, sigma2 = tr_sigma2, l = tr_l, gap_alpha = tr_gap_alpha,
                       n_intervals = tr_nint, start_active = tr_start == 1L),
    metric_draws = data.frame(iter = tr_iter, AE = md_AE, DI = md_DI, ST = md_ST),
    acceptance = data.frame(move = names(tries), tries = as.integer(tries), accepted = as.integer(accept),
                            rate = ifelse(tries > 0, accept / tries, NA_real_), row.names = NULL),
    final = list(s = s, start_active = start_state == 1L, mu = pars$mu, sigma2 = pars$sigma2, l = pars$l,
                 mu_mu = pars$mu_mu, sigma_mu2 = pars$sigma_mu2, gap_alpha = gap_alpha,
                 rest_weights = as.numeric(mix$Pi), rest_rates = mix$Lambda)
  )
}
