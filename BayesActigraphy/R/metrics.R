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

#' Activity metrics of a labelled sequence
#'
#' Computes the activity metrics AE, DI and ST of a sequence of minute-level counts whose
#' minutes are labelled active or resting, e.g. the true states of a simulated dataset or
#' the states estimated by another method.
#'
#' @param y Numeric vector of activity counts, one per minute, in time order.
#' @param active Logical (or 0/1) vector of the same length as \code{y}: \code{TRUE} for
#'   active minutes, \code{FALSE} for resting minutes.
#' @return A named numeric vector: \code{AE}, the mean length of the active intervals
#'   (minutes; \code{NA} if no minute is active); \code{DI}, the share of resting minutes with
#'   counts below the median count of the active minutes (\code{NA} if no minute is active or
#'   none is resting); \code{ST}, the number of switches between the active and resting states.
#' @export
activity_metrics <- function(y, active) {
  if (!is.numeric(y) || anyNA(y)) stop("y must be a numeric vector without missing values")
  if (length(active) != length(y)) stop("active must have the same length as y")
  if (!(is.logical(active) || is.numeric(active)) || anyNA(active) ||
      (is.numeric(active) && !all(active %in% c(0, 1))))
    stop("active must be a logical or 0/1 vector without missing values")
  .activity_metrics(y, active)
}
