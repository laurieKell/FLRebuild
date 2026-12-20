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
