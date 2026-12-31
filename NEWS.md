# FLRebuild 0.2.8

## Bug fixes

* `fmsy()` returned `r / p`. It now returns `r / (p + 1)`, which equals MSY / BMSY, for numeric, `FLPar` and `PellaTomlinson` objects. The FMSY printed and plotted for `PellaTomlinson` objects changes accordingly; it was too high by a factor of `(p + 1) / p`.
* `fitFLICC()` works with FLicc 1.0.13, building its inputs with `FLicc::stocklen()`. Arguments in `...` go to `FLicc::fiticc()`. `compile` and the older names in `...` (`length_data`, `n_lengths`, `sel_fun`, `ref_length`, `model_name`) are removed, `refLength` defaults to length at 50% maturity, `catch` to 1, and only the first value of `mk` is used.
* `fitFLICC()` converts weight to length with `a = 1e-5` (kg and cm) in place of `a = 0.1`, which gave lengths of 2 or 3 cm. Use `lw` to change it.

# FLRebuild 0.2.7

## FLCore functions used in place of local copies

* `ebiomass()` calls `FLCore::exb()`. For `FLBRP` the result is rescaled so that selectivity peaks at 1, as for `FLStock`; it is now also defined at F = 0.
* `seasonalise()` uses `FLCore::adjust()`. Stocks with no discards previously returned seasonal catches summing to four times the annual catch.
* `ssmvln()` and `kobeProbsMVLN()` use `FLCore::cor2cov()`.
* `production()`, `msy()`, `bmsy()`, `fmsy()`, `r()` and `fwd()` are methods on the FLCore generics, so loading FLRebuild no longer hides FLCore's methods. Calls that name the first argument need `object=` (`production`), `x=` (`msy`, `bmsy`, `fmsy`) or `m=` (`r`) in place of `biomass=` or `params=`.
* `r()` for a numeric vector uses its own argument to find the shape parameter.
* `fitFLICC()` samples lengths with `FLCore::invALK()` and `FLCore::lenSamples()`, and no longer needs icesdata. `wt2len()` is called from FLife, where it is defined.
* Removed unused `sp()` and `loglAR1()`.

# FLRebuild 0.2.6

## Changes in behaviour

* `interp()` gains `continuous = TRUE`: the time at which biomass reaches the target is interpolated on the log scale within the crossing year. Previously the first whole year was returned, which made recovery time a step function of the initial state, so that inverting it at a whole-year horizon gave the middle of the band of initial states taking exactly that long rather than its lower edge. Use `continuous = FALSE` for the old behaviour.
* `rebuildTime()` (`FLStock` and `biodyn`) gains `continuous`, passed to `interp()`.
* `rebuild()` for `biodyn` now defaults to `truncate = FALSE`. The initial state is set directly, so there is no burn-in, and truncating discarded the first `burnin` years of recovery.

## New arguments

* `rebuildTime()` for `FLStock` gains `bmsy`. The default (`NULL`) keeps the first-year SSB of the last iteration; pass `refpts(eql)["msy", "ssb"]` to normalise by the reference point.

## Bug fixes

* `rebuildTime()` and `rebuild()` for `biodyn`: `mpb::fwd(harvest = harvest[, -1])` leaves year 2 equal to year 1, so recovery times were one year too long. The duplicated year is now dropped, and `rebuildTime()` numbers years from 1 at the initial state.
* `rebuildTime()` for `FLStock` warns when `bmsy` is not supplied. The default target, the first-year SSB of the last iteration of `rebuild()`, is the SSB in the first year without fishing and is typically well above SSB at MSY (median 1.4 times across ICES stocks), which lengthens recovery times. Results that used the default should be re-run with `bmsy = refpts(eql)["msy", "ssb"]`.

* `rebuildTime()` and `rebuild()` for `biodyn` use the first iteration of `refpts(object)["bmsy"]`, so they work with multi-iteration objects.
* Removed a second, unused definition of `rebuildTime()` for `biodyn` in `rebuild_biodyn.R` that was overridden at collation.

## Documentation

* `rebuild()` documents that, for `FLBRP` with `truncate = FALSE`, year `burnin` still carries the burn-in F; stochastic projections should start in year 1 of the truncated object.
