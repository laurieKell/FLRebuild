# =============================================================================
# Process-error / surplus-production year labelling
# =============================================================================
# Canonical interval for the transition from year t to t+1:
#
#   SP_t = B_{t+1} - B_t + C_t
#   PE_t = log(B_{t+1} / (B_t + SP_hat_t - C_t))   # after-catch location
#
# Default timing is the *start* of the interval (year t). The last year of a
# full-length series is NA. Use timing = "end" to store the same quantities on
# year t+1 (first year NA) when aligning with packages that label at the end
# of the interval (e.g. classic JABBA timeseries[,, "SPt"]).
#
# Biomass, catch and predicted production always enter as values at t; only the
# year index of the derived SP / PE series changes with timing.

#' Match timing for surplus-production / process-error year labels
#'
#' @param timing \code{"start"} (default) or \code{"end"} of the
#'   \eqn{t \to t+1} interval.
#' @return Matched timing string.
#' @keywords internal
#' @noRd
.peMatchTiming <- function(timing = c("start", "end")) {
  match.arg(timing)
}

#' Year labels for length-(n-1) interval quantities
#'
#' @param years Numeric or integer year vector of length \eqn{n}.
#' @param timing \code{"start"} uses \code{years[-n]}; \code{"end"} uses
#'   \code{years[-1]}.
#' @return Year vector of length \eqn{n-1}.
#' @export
peIntervalYears <- function(years, timing = c("start", "end")) {
  timing <- .peMatchTiming(timing)
  years <- as.numeric(years)
  n <- length(years)
  if (n < 2L)
    return(years[0L])
  if (identical(timing, "start")) years[-n] else years[-1L]
}

#' Realised surplus production on a biomass / catch series
#'
#' \eqn{SP = B_{t+1} - B_t + C_t}. By default the series is padded to length
#' \eqn{n} with the unused end year set to \code{NA}.
#'
#' @param B Numeric biomass vector (length \eqn{n}).
#' @param C Numeric catch vector (length \eqn{n}); catch in year \eqn{t} is
#'   taken over the interval that starts at \eqn{t}.
#' @param timing Year label for each interval: \code{"start"} (default) or
#'   \code{"end"}.
#' @param pad If \code{TRUE} (default), return length \eqn{n} with \code{NA}
#'   on the unused end; if \code{FALSE}, return length \eqn{n-1}.
#' @return Numeric surplus-production vector.
#' @seealso \code{\link{peIntervalYears}}, \code{\link{peRelabelTiming}},
#'   \code{\link{pe}}, \code{\link{jabbaPE}}, \code{\link{spictPE}}
#' @export
peIntervalSp <- function(B, C, timing = c("start", "end"), pad = TRUE) {
  timing <- .peMatchTiming(timing)
  B <- as.numeric(B)
  C <- as.numeric(C)
  n <- length(B)
  if (length(C) != n)
    stop("B and C must have the same length", call. = FALSE)
  if (n < 2L)
    stop("Need at least two years for surplus production", call. = FALSE)
  sp <- B[-1L] - B[-n] + C[-n]
  if (!isTRUE(pad))
    return(sp)
  out <- rep(NA_real_, n)
  if (identical(timing, "start"))
    out[seq_len(n - 1L)] <- sp
  else
    out[seq.int(2L, n)] <- sp
  out
}

#' Shift a start-labelled interval series to end-of-interval years
#'
#' Values are assumed to be stored on the start year with \code{NA} in the
#' last position (the FLRebuild / \code{\link{pe}} default). Timing
#' \code{"end"} moves each value one year forward and puts \code{NA} in the
#' first position.
#'
#' @param values Numeric vector labelled at the start of each interval.
#' @param timing \code{"start"} returns \code{values} unchanged;
#'   \code{"end"} shifts forward by one year.
#' @return Numeric vector of the same length as \code{values}.
#' @export
peRelabelTiming <- function(values, timing = c("start", "end")) {
  timing <- .peMatchTiming(timing)
  values <- as.numeric(values)
  if (identical(timing, "start"))
    return(values)
  n <- length(values)
  if (n < 2L)
    return(values)
  c(NA_real_, values[seq_len(n - 1L)])
}

#' Tag an object with its PE / SP year-label convention
#'
#' @param x Object to tag.
#' @param timing \code{"start"} or \code{"end"}.
#' @return \code{x} with attribute \code{pe.timing}.
#' @keywords internal
#' @noRd
.peTagTiming <- function(x, timing = c("start", "end")) {
  timing <- .peMatchTiming(timing)
  attr(x, "pe.timing") <- timing
  x
}
