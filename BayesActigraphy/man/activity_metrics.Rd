\name{activity_metrics}
\alias{activity_metrics}
\title{Activity metrics of a labelled sequence}
\description{
Computes the activity metrics AE, DI and ST of a sequence of minute-level counts whose
minutes are labelled active or resting, e.g. the true states of a simulated dataset or the
states estimated by another method.
}
\usage{
activity_metrics(y, active)
}
\arguments{
\item{y}{Numeric vector of activity counts, one per minute, in time order.}
\item{active}{Logical (or 0/1) vector of the same length as \code{y}: \code{TRUE} for active
  minutes, \code{FALSE} for resting minutes.}
}
\value{
A named numeric vector: \code{AE}, the mean length of the active intervals (minutes;
\code{NA} if no minute is active); \code{DI}, the share of resting minutes with counts below
the median count of the active minutes (\code{NA} if no minute is active or none is resting);
\code{ST}, the number of switches between the active and resting states.
}
