#' Extract Production Function and Process Error from SPiCT Fit
#'
#' @description
#' Extracts production function parameters and process error information from
#' a SPiCT (Stochastic Production model in Continuous Time) model fit object.
#' This function calculates both the theoretical Pella-Tomlinson production
#' curve and the realized production trajectory from the fitted model.
#'
#' @param fit A SPiCT model fit object (typically from \code{fit.spict()})
#' @param xMax Numeric. Maximum relative biomass (B/K) for production function
#'   evaluation (default: 1.3). The production function is evaluated from
#'   0.01 to \code{xMax}.
#' @param nX Numeric. Number of points at which to evaluate the production
#'   function (default: 200). Higher values provide smoother curves but
#'   increase computation time.
#'
#' @return A list with two components:
#'   \item{pf}{A data.frame containing the theoretical production function
#'     with columns:
#'     \itemize{
#'       \item \code{bRel}: Relative biomass (B/K)
#'       \item \code{b}: Absolute biomass (B)
#'       \item \code{sp}: Surplus production (P)
#'     }}
#'   \item{traj}{A data.frame containing the realized production trajectory
#'     with columns:
#'     \itemize{
#'       \item \code{year}: Year of the interval (see \code{timing})
#'       \item \code{sp}: Realized surplus production
#'       \item \code{spHat}: Predicted surplus production
#'       \item \code{bRel}: Starting relative biomass (B/K)
#'       \item \code{b}: Starting absolute biomass
#'       \item \code{catch}: Observed catch
#'       \item \code{cHat}: Predicted catch
#'       \item \code{bRsdl}: Biomass residuals (from fit$process.resid)
#'       \item \code{fRsdl}: Fishing mortality residuals (from fit$process.resid)
#'     }}
#' @param timing Year label for interval quantities: \code{"start"} (default;
#'   year \eqn{t}) or \code{"end"} (year \eqn{t+1}). SPiCT process residuals
#'   are timed at the start of the interval; with \code{timing = "end"} the
#'   trajectory year is shifted but residual merge still uses the start-year
#'   times from SPiCT. This wrapper does not change the SPiCT package.
#'
#' @details
#' This function performs two main calculations:
#'
#' \strong{1. Production Function (Pella-Tomlinson):}
#' The theoretical production function is calculated as:
#' \deqn{P = \gamma \times MSY \times (x - x^n)}{P = gamma * MSY * (x - x^n)}
#'
#' where:
#' \itemize{
#'   \item \eqn{\gamma = \frac{1}{n-1} \times n^{n/(n-1)}}{gamma = (1/(n-1)) * n^(n/(n-1))}
#'   \item \eqn{x = B/K} (relative biomass)
#'   \item \eqn{n} is the shape parameter from SPiCT
#'   \item \eqn{MSY} is maximum sustainable yield
#'   \item \eqn{K} is carrying capacity
#' }
#'
#' \strong{2. Realized Production Trajectory:}
#' The realized production is calculated from the biomass dynamics:
#' \deqn{P_t = B_{t+1} - B_t + C_t}{P_t = B_{t+1} - B_t + C_t}
#'
#' where \eqn{C_t} is catch taken over the interval that starts at \eqn{t}.
#' Biomass and catch always enter at the start of the interval;
#' \code{timing} only chooses whether \code{year} is \eqn{t} or \eqn{t+1}
#' (see \code{\link{peIntervalYears}}). Default \code{"start"} matches
#' \code{\link{pe}} and \code{\link{jabbaPE}}.
#'
#' Catch is aligned by SPiCT catch times: each observation covers
#' \code{[timeC, timeC + dtc)}, and catches whose interval starts in
#' \code{[t, t+1)} are summed onto that biomass interval. Predicted catch
#' uses \code{inp$timeCpred} the same way. SPiCT process residuals from
#' \code{calc.process.resid()} are timed at the start of the interval
#' (\code{inp$time} without its last point, kept where \code{time \%\% dt == 0}),
#' so they merge on that same start year before any \code{timing} relabel.
#'
#' The function extracts:
#' \itemize{
#'   \item Model parameters (n, MSY, K) from the SPiCT fit
#'   \item Biomass estimates at integer years
#'   \item Observed and predicted catches
#'   \item Process residuals (biomass and fishing mortality)
#' }
#'
#' @note
#' This function requires the \code{spict} package and expects a SPiCT fit
#' object with the standard structure. The function uses \code{get.par()} from
#' the spict package to extract parameters.
#'
#' @examples
#' \dontrun{
#' library(spict)
#'
#' # Fit SPiCT model (example)
#' # data=list(obsC = catch_data, timeC = catch_years, ...)
#' # fit=fit.spict(data)
#'
#' # Extract production function and process error
#' pe_results=spictPE(fit, xMax = 1.5, nX = 300)
#'
#' # Plot production function
#' plot(pe_results$pf$bRel, pe_results$pf$sp, type = "l",
#'      xlab = "Relative Biomass (B/K)", ylab = "Surplus Production")
#'
#' # Plot realized trajectory
#' plot(pe_results$traj$bRel, pe_results$traj$sp,
#'      xlab = "Relative Biomass", ylab = "Realized Production")
#' points(pe_results$traj$bRel, pe_results$traj$spHat, col = "red")
#' }
#'
#' @seealso
#' \code{\link[spict]{fit.spict}} for fitting SPiCT models,
#' \code{\link[spict]{get.par}} for extracting SPiCT parameters
#'
#' @export
spictPE<-function(fit, xMax = 1.3, nX = 200, timing = c("start", "end")) {
  # Validate inputs
  if (is.null(fit)) {
    stop("'fit' cannot be NULL")
  }
  if (!is.numeric(xMax) || length(xMax) != 1 || xMax <= 0) {
    stop("'xMax' must be a positive numeric value")
  }
  if (!is.numeric(nX) || length(nX) != 1 || nX <= 0 || nX != round(nX)) {
    stop("'nX' must be a positive integer")
  }
  timing <- .peMatchTiming(timing)
  
  # Check if spict package is available
  if (!requireNamespace("spict", quietly = TRUE)) {
    stop("Package 'spict' is required but not installed")
  }
  
  # Extract parameters for Pella-Tomlinson curve
  # Note: get.par is from spict package
  n  =spict::get.par("logn", fit, exp = TRUE)[1, "est"]
  msy=spict::get.par("MSY", fit, exp = FALSE)[1, "est"]
  K  =spict::get.par("logK", fit, exp = TRUE)[1, "est"]
  
  # Validate extracted parameters
  if (is.na(n) || is.na(msy) || is.na(K)) {
    stop("Could not extract required parameters from SPiCT fit object")
  }
  if (n <= 1) {
    stop("Shape parameter 'n' must be greater than 1 for Pella-Tomlinson model")
  }
  
  # Create relative biomass sequence
  x=seq(0.01, xMax, length.out = nX)
  
  # Calculate gamma parameter for Pella-Tomlinson
  gamma=(1 / (n - 1)) * n^(n / (n - 1))
  
  # Calculate production function
  Pfun=gamma * msy * (x - x^n)
  
  # Create production function data.frame
  prod_fun=data.frame(
    bRel = x,
    b    = x * K,
    sp   = Pfun
  )
  
  # Extract realized production trajectory
  # Biomass on SPiCT grid
  Bfull=spict::get.par("logB", fit, exp = TRUE)[, "est"]
  tFull=fit$inp$time
  
  # Keep only integer years
  sel=(tFull - floor(tFull)) == 0
  B  =Bfull[sel]
  t  =tFull[sel]
  
  # Validate biomass extraction
  if (length(B) < 2) {
    stop("Insufficient biomass estimates for production calculation")
  }
  
  # Catch intervals start at timeC. Sum every catch whose start falls in
  # the biomass interval [t, t+1). A missing interval stays NA.
  C <- .spictCatchOnIntervals(fit$inp$obsC, fit$inp$timeC, t)

  # Predicted catch is timed by inp$timeCpred
  cHat <- rep(NA_real_, length(B) - 1L)
  logCpred <- try(spict::get.par("logCpred", fit, exp = FALSE), silent = TRUE)
  if (inherits(logCpred, "try-error") || !length(logCpred)) {
    warning("Predicted catches not found in fit object. Setting to NA.")
  } else {
    cHatRaw <- exp(as.numeric(logCpred[, "est"]))
    timePred <- fit$inp$timeCpred
    if (is.null(timePred) || length(timePred) != length(cHatRaw)) {
      warning("Predicted catch times do not match logCpred. Setting to NA.")
    } else {
      cHat <- .spictCatchOnIntervals(cHatRaw, timePred, t)
    }
  }

  # Realised SP uses start-of-interval B and C; year label follows timing.
  P    <- peIntervalSp(B, C, timing = "start", pad = FALSE)
  PHat <- B[-1] - B[-length(B)] + cHat

  prod_traj <- data.frame(
    year = peIntervalYears(t, timing = "start"),
    sp   = P,
    spHat= PHat,
    bRel = B[-length(B)] / K,
    b    = B[-length(B)],
    catch= C,
    cHat = cHat)

  # Merge residuals on start-year labels, then optionally relabel years.
  if (!is.null(fit$process.resid) && is.data.frame(fit$process.resid)) {
    prod_traj <- .spictMergeProcessResid(prod_traj, fit$process.resid, t)
  } else {
    warning("Process residuals not found in fit object. Trajectory will not include residuals.")
  }
  if (identical(timing, "end"))
    prod_traj$year <- peIntervalYears(t, timing = "end")

  prod_traj <- .peTagTiming(prod_traj, timing)
  .peTagTiming(list(pf = prod_fun, traj = prod_traj), timing)
}

# Sum catches whose interval starts in [t[i], t[i+1]).
.spictCatchOnIntervals <- function(value, time, t) {
  nI <- length(t) - 1L
  out <- rep(NA_real_, nI)
  if (is.null(value) || is.null(time) || !length(value) || !length(time))
    return(out)
  n <- min(length(value), length(time))
  value <- as.numeric(value)[seq_len(n)]
  time <- as.numeric(time)[seq_len(n)]
  for (i in seq_len(nI)) {
    hit <- which(is.finite(time) & time >= t[i] & time < t[i + 1L])
    if (length(hit) && any(is.finite(value[hit])))
      out[i] <- sum(value[hit], na.rm = TRUE)
  }
  out
}

# process.resid$time is the start of the SPiCT interval.
.spictMergeProcessResid <- function(traj, presid, t) {
  if (ncol(presid) < 3L) {
    warning("Process residuals structure unexpected. Skipping merge.")
    return(traj)
  }
  time <- if ("time" %in% names(presid)) {
    presid$time
  } else if ("year" %in% names(presid)) {
    presid$year
  } else {
    presid[[1L]]
  }
  bRsdl <- if ("B" %in% names(presid)) {
    presid$B
  } else if ("bRsdl" %in% names(presid)) {
    presid$bRsdl
  } else {
    presid[[2L]]
  }
  fRsdl <- if ("F" %in% names(presid)) {
    presid$F
  } else if ("fRsdl" %in% names(presid)) {
    presid$fRsdl
  } else {
    presid[[3L]]
  }
  nI <- nrow(traj)
  b_out <- rep(NA_real_, nI)
  f_out <- rep(NA_real_, nI)
  time <- as.numeric(time)
  for (i in seq_len(nI)) {
    hit <- which(is.finite(time) & time >= t[i] & time < t[i + 1L])
    if (length(hit)) {
      b_out[i] <- mean(as.numeric(bRsdl)[hit], na.rm = TRUE)
      f_out[i] <- mean(as.numeric(fRsdl)[hit], na.rm = TRUE)
      if (!is.finite(b_out[i])) b_out[i] <- NA_real_
      if (!is.finite(f_out[i])) f_out[i] <- NA_real_
    }
  }
  traj$bRsdl <- b_out
  traj$fRsdl <- f_out
  traj
}
