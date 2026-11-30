# nimbleTools

`nimbleTools` is an `R` package providing tools for running and diagnosing `NIMBLE` models.

This package is a continuation of the routines available at https://github.com/MigueBeneito/pNimble. Earlier versions of these routines were numbered `0.1`, `0.2`, and `0.3`, and the version history below starts at `0.4.0` with their development as an `R` package.

## Installation

`nimbleTools` can be installed from `GitHub` as follows:

```r
remotes::install_github("bsmiguelangel/nimbleTools")
```

To install specifically version `0.5.0`, use:

```r
remotes::install_github("bsmiguelangel/nimbleTools@v0.5.0")
```

## Current version

Version `0.5.0` of `nimbleTools` includes tools to run `NIMBLE` models in parallel, diagnose MCMC output, and use a Leroux CAR distribution in `NIMBLE` model code.

Main features currently included:

* `pNimble()`, a function to run independent `NIMBLE` MCMC chains in parallel and return posterior samples with optional summaries, WAIC, notifications, and total computation time.
* Optional posterior summaries using `MCMCvis`, with safe error handling so that posterior samples are still returned if summaries cannot be calculated.
* Optional calculation of WAIC from posterior samples, with safe error handling so that posterior samples are still returned if WAIC cannot be calculated.
* Optional use of HMC sampling through `nimbleHMC`.
* Support for replacing selected default `NIMBLE` samplers.
* Support for user-specified monitored variables.
* Notification system using `ntfy`.
* `MCMCmonitor()`, a function to identify parameters with problematic MCMC behaviour and optionally produce traceplots for problematic or user-selected parameters.
* `dcar_leroux()`, a Leroux CAR density function for use in `NIMBLE` models.
* `rcar_leroux()`, the corresponding random generation function required by `NIMBLE`. It currently generates independent normal values for compatibility with `NIMBLE`, not exact simulations from the Leroux CAR distribution.
* `lerouxObjects()`, a helper function to construct the objects required by `dcar_leroux()` from different neighbourhood representations, including a binary neighbourhood matrix, `WinBUGS` objects `adj` and `num`, and graph objects.
* Support for a zero-mean constraint in the Leroux CAR distribution through the `zero_mean` argument.
* Adaptation of the Leroux CAR distribution to support HMC methods, including the use of `ADbreak()` to avoid unnecessary derivatives.

## History

### Version `0.5.0`

* Fixed the `monitors` argument in `pNimble()` so that the returned posterior samples only include the variables requested by the user.
* Checked that, when `WAIC = TRUE`, `pNimble()` automatically adds the stochastic parent nodes of the data nodes to the internal monitored variables required for WAIC calculation.
* Added total computation time to the object returned by `pNimble()`.
* Improved memory management in `pNimble()` by stopping parallel workers immediately after the MCMC chains finish, before calculating posterior summaries and WAIC.
* Renamed `MCMCproblems()` to `MCMCmonitor()`.
* Improved `MCMCmonitor()` so that it uses the posterior summary stored in the `pNimble()` output when available, avoiding unnecessary recalculation of MCMC diagnostics.
* Added the `only.problematic` argument to `MCMCmonitor()`, allowing users to return and plot all selected parameters instead of only those with problematic MCMC behaviour.
* Improved the handling of indexed parameter names in `MCMCmonitor()`, such as `beta[1]`, when selecting parameters through the `params` argument.
* Suppressed unnecessary console messages produced when registering and deregistering the Leroux CAR distribution.
* Improved validity checks for neighbourhood structures used by the Leroux CAR distribution.

### Version `0.4.0`

* Confirmed compatibility with the CRAN version of `nimble`. The development version of `nimble` is no longer required for installing or using `nimbleTools`.
* Added safe error handling for WAIC and posterior summaries, so that posterior samples are still returned when these calculations fail.
* Added `MCMCproblems()` to identify parameters with problematic MCMC behaviour and optionally produce traceplots only for those parameters.
* Renamed the `sd.theta` argument in the Leroux CAR distribution to `sd`.
* Made the zero-mean constraint in the Leroux CAR distribution adaptive to the number of small areas.
* Added `lerouxObjects()` to construct the objects required by `dcar_leroux()` from different neighbourhood representations, including a binary neighbourhood matrix, `WinBUGS` objects `adj` and `num`, and graph objects.
* Added a simple random generation function for `rcar_leroux()` to improve compatibility with `NIMBLE` user-defined distributions.

## To do

### Before the first CRAN submission

* Make `pNimble()` work without requiring users to call `library(nimble)` or `library(nimbleHMC)` themselves. _Check standard MCMC and HMC in a fresh R session._
* Update `dcar_leroux()` to accept standard spatial neighbourhood inputs, similar to those used by `NIMBLE`'s ICAR distribution. _Explore using `nimbleFunction` setup code to compute `Lambda` and `from.to` once per model._
* Check whether `nimble::as.carAdjacency()` can help prepare the neighbourhood inputs. _Compare its output with the inputs needed by the new Leroux setup._
* Move the registration of the Leroux CAR distribution from `runParallel()` to package loading. _Check that the distribution is available in parallel workers._
* Return sampler-level computation times by default in `pNimble()`. _Check how to collect them with `getTimes()` and report them across chains. This may require changes to the way MCMC chains are run._
* Submit version `1.0.0` to CRAN. _Update the documentation and examples, test the changes, and run the final package checks before submission._

### Other tasks

* Assess the sensitivity of the adaptation parameter used in the zero-mean constraint, currently fixed at `10`. _It requires additional simulation studies._
* Implement exact random generation from the Leroux CAR distribution, following GMRF simulation methods such as those described by Rue and Held. _The current `rcar_leroux()` function is only included for `NIMBLE` compatibility._
* Explore the implementation of a BYM2 spatial prior in `NIMBLE`, alongside the Leroux CAR distribution. _Its implementation and compatibility with HMC need to be checked._
