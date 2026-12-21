# curveSS lag, surplus sign, and start-of-interval year labels

.scaledPle4Brp <- function(ple4) {
  sr <- fmle(as.FLSR(ple4, model = bevholt), control = list(maxit = 200))
  brp(FLBRP(ple4, sr = sr))
}

test_that("curveSS stores surplus and process error on the start year", {
  library(FLCore)
  library(FLBRP)
  data(ple4)
  eq <- .scaledPle4Brp(ple4)
  cs <- curveSS(ple4, eq)
  ts <- cs$tseries
  n <- nrow(ts)

  expect_true(is.na(ts$sp[n]))
  expect_true(is.na(ts$pe[n]))
  expect_true(is.na(ts$pe2[n]))
  expect_true(is.finite(ts$sp[1]))
  expect_true(is.finite(ts$pe[1]))

  sp_expect <- ts$biomass[-1] - ts$biomass[-n] + ts$yield[-n]
  expect_equal(ts$sp[seq_len(n - 1L)], sp_expect, tolerance = 1e-8)

  den <- (ts$ssb - ts$yield + ts$pf)[seq_len(n - 1L)]
  pe_expect <- log(ts$ssb[-1] / den)
  pe2_expect <- (den - ts$ssb[-1]) / den
  expect_equal(ts$pe[seq_len(n - 1L)], pe_expect, tolerance = 1e-8)
  expect_equal(ts$pe2[seq_len(n - 1L)], pe2_expect, tolerance = 1e-8)
})

test_that("curveSS pe matches pe() year by year apart from interpolation", {
  library(FLCore)
  library(FLBRP)
  data(ple4)
  eq <- .scaledPle4Brp(ple4)
  cs <- curveSS(ple4, eq)
  pe_ref <- as.numeric(pe(ple4, eq, location = "after", scale = "log"))
  pe_cs <- cs$tseries$pe
  ok <- is.finite(pe_ref) & is.finite(pe_cs)
  expect_true(sum(ok) > 10)
  expect_equal(which(ok), which(is.finite(pe_ref)))
  expect_gt(cor(pe_cs[ok], pe_ref[ok]), 0.999)
  expect_lt(median(abs(pe_cs[ok] - pe_ref[ok])), 1e-3)
})

test_that("ptSp formula uses the forward biomass difference", {
  biomass <- c(10, 12, 11, 15)
  yield <- c(2, 3, 1, 4)
  sp <- tail(biomass, -1) - head(biomass, -1) + head(yield, -1)
  expect_equal(sp, c(12 - 10 + 2, 11 - 12 + 3, 15 - 11 + 1))
})

test_that("tseries surplus production is labelled at the start year", {
  library(FLCore)
  library(FLBRP)
  data(ple4)
  eq <- .scaledPle4Brp(ple4)
  ssb.obs(eq) <- ssb(ple4)
  fbar.obs(eq) <- fbar(ple4)
  landings.obs(eq) <- landings(ple4)
  discards.obs(eq) <- discards(ple4)
  attr(eq, "eb.obs") <- ebiomass(ple4)

  ts <- tseries(eq)
  yrs <- as.numeric(dimnames(ssb(ple4))$year)
  sp <- ts$spSSB
  sp_year <- as.numeric(dimnames(sp)$year)
  s <- as.numeric(ssb(ple4))
  cth <- as.numeric(catch.obs(eq))
  expect_equal(sp_year[1], yrs[1])
  expect_true(is.na(c(sp)[length(yrs)]))
  expect_equal(
    as.numeric(sp[, ac(yrs[1])]),
    s[2] - s[1] + cth[1],
    tolerance = 1e-6
  )
})

test_that("jabbaPE labels the trajectory with the start year", {
  years <- 2000:2004
  B <- c(100, 110, 105, 120, 115)
  C <- c(10, 12, 11, 9, 8)
  ts <- array(NA_real_, dim = c(length(years), 1, 1),
              dimnames = list(years, "mu", "B"))
  ts[, 1, 1] <- B
  fit <- list(
    pars_posterior = matrix(c(0.4, 200, 2), nrow = 5, ncol = 3, byrow = TRUE,
                            dimnames = list(NULL, c("r", "K", "m"))),
    timeseries = ts,
    est.catch = cbind(mu = C)
  )
  pe <- jabbaPE(fit, nX = 20)
  expect_equal(pe$traj$year, years[-length(years)])
  expect_equal(pe$traj$sp, B[-1] - B[-length(B)] + C[-length(C)])
  expect_equal(pe$traj$b, B[-length(B)])
  expect_equal(attr(pe, "pe.timing"), "start")

  pe_end <- jabbaPE(fit, nX = 20, timing = "end")
  expect_equal(pe_end$traj$year, years[-1])
  expect_equal(pe_end$traj$sp, pe$traj$sp)
  expect_equal(attr(pe_end, "pe.timing"), "end")
})

test_that("peInterval helpers agree on start and end labelling", {
  B <- c(10, 12, 11, 15)
  C <- c(2, 3, 1, 4)
  years <- 2000:2003
  sp_start <- peIntervalSp(B, C, timing = "start", pad = TRUE)
  sp_end <- peIntervalSp(B, C, timing = "end", pad = TRUE)
  expect_equal(sp_start, c(12 - 10 + 2, 11 - 12 + 3, 15 - 11 + 1, NA_real_))
  expect_equal(sp_end, c(NA_real_, 12 - 10 + 2, 11 - 12 + 3, 15 - 11 + 1))
  expect_equal(peRelabelTiming(sp_start, "end"), sp_end)
  expect_equal(peIntervalYears(years, "start"), years[-4])
  expect_equal(peIntervalYears(years, "end"), years[-1])
})

test_that("curveSS timing=end shifts sp and pe one year forward", {
  library(FLCore)
  library(FLBRP)
  data(ple4)
  eq <- .scaledPle4Brp(ple4)
  ts0 <- curveSS(ple4, eq, timing = "start")$tseries
  ts1 <- curveSS(ple4, eq, timing = "end")$tseries
  n <- nrow(ts0)
  expect_equal(attr(ts0, "pe.timing"), "start")
  expect_equal(attr(ts1, "pe.timing"), "end")
  expect_true(is.na(ts0$sp[n]))
  expect_true(is.na(ts1$sp[1]))
  expect_equal(ts1$sp[seq.int(2L, n)], ts0$sp[seq_len(n - 1L)])
  expect_equal(ts1$pe[seq.int(2L, n)], ts0$pe[seq_len(n - 1L)])
})

test_that("pe timing=end shifts the residual one year forward", {
  library(FLCore)
  library(FLBRP)
  data(ple4)
  eq <- .scaledPle4Brp(ple4)
  pe0 <- pe(ple4, eq, timing = "start")
  pe1 <- pe(ple4, eq, timing = "end")
  expect_equal(attr(pe0, "pe.timing"), "start")
  expect_equal(attr(pe1, "pe.timing"), "end")
  v0 <- as.numeric(pe0)
  v1 <- as.numeric(pe1)
  expect_true(is.na(v0[length(v0)]))
  expect_true(is.na(v1[1]))
  expect_equal(v1[-1], v0[-length(v0)])
})

test_that("spict catch helper aligns by catch start time", {
  fn <- FLRebuild:::.spictCatchOnIntervals
  expect_equal(
    fn(c(10, 20, 30), 1967:1969, 1965:1969),
    c(NA_real_, NA_real_, 10, 20)
  )
  expect_equal(
    fn(c(1, 2, 3, 4, 5), c(1965, 1965.25, 1965.5, 1965.75, 1966), 1965:1967),
    c(10, 5)
  )
})
