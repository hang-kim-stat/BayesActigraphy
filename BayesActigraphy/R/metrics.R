# Activity metrics of a labelled sequence (used for the posterior draws of the metrics):
#   AE = mean length of the active intervals (minutes);
#   DI = share of resting minutes with counts below the median count of the active minutes;
#   ST = number of switches between the states.
.activity_metrics <- function(y, active) {
  y <- as.numeric(y)
  active <- as.logical(active)
  if (!length(y)) return(c(AE = NA_real_, DI = NA_real_, ST = NA_real_))
  state <- ifelse(active, 1L, 2L)
  grp <- cumsum(c(TRUE, diff(state) != 0L))
  if (any(active, na.rm = TRUE)) {
    AE <- mean(as.numeric(table(grp[active])))
    active_med <- stats::median(y[active], na.rm = TRUE)
  } else {
    AE <- NA_real_
    active_med <- NA_real_
  }
  rest <- !active
  DI <- if (any(rest, na.rm = TRUE) && is.finite(active_med)) mean(y[rest] < active_med, na.rm = TRUE) else NA_real_
  ST <- if (length(state) > 1L) sum(diff(state) != 0L, na.rm = TRUE) else 0
  c(AE = AE, DI = DI, ST = ST)
}
