# nimbleTools

`nimbleTools` is an `R` package providing tools for running and diagnosing `NIMBLE` models.

This package is a continuation of the routines available at https://github.com/MigueBeneito/pNimble. Earlier versions of these routines were numbered `0.1`, `0.2`, and `0.3`, and the version history below starts at `0.4.0` with their development as an `R` package.

## Installation

Version `1.0.0` of `nimbleTools` can be installed from `GitHub` as follows:

```r
remotes::install_github("bsmiguelangel/nimbleTools@v1.0.0")
```

## Current version

Version `1.0.0` of `nimbleTools` includes tools to run `NIMBLE` models sequentially or in parallel, diagnose MCMC output, and use a Leroux CAR distribution in `NIMBLE` model code.

Main features currently included:

* `pNimble()`, a function to run independent `NIMBLE` MCMC chains sequentially or in parallel and return posterior samples with optional summaries, WAIC, notifications, sampler-level computation times, and total computation time.
* Optional posterior summaries using `MCMCvis`, with safe error handling so that posterior samples are still returned if summaries cannot be calculated.
* Optional calculation of WAIC from posterior samples, with safe error handling so that posterior samples are still returned if WAIC cannot be calculated.
* Optional use of HMC sampling through `nimbleHMC`.
* Support for replacing selected default `NIMBLE` samplers.
* Support for user-specified monitored variables.
* Support for specialized `NIMBLE` objects through the `modelObjects` argument.
* Notification system using `ntfy`.
* `MCMCmonitor()`, a function to identify parameters with potential convergence or mixing problems based on `Rhat` and effective sample size, and optionally produce traceplots and posterior density plots for problematic or user-selected parameters.
* `lerouxCAR()`, a setup-based implementation of the Leroux CAR distribution that accepts standard neighbourhood inputs and precomputes the quantities required for density evaluation, providing `dcar()` and `rcar()` methods.
* `dcar_leroux()` and `rcar_leroux()`, the original density and random generation functions for the Leroux CAR distribution.
* `lerouxObjects()`, a helper function to construct the neighbourhood quantities used by both Leroux CAR implementations from different neighbourhood representations, including a binary neighbourhood matrix, `WinBUGS` vectors `adj` and `num`, and graph objects.
* Support for a stochastic zero-mean constraint in both Leroux CAR implementations through the `zero_mean` argument, with adjustable strength through the `zero_mean_strength` argument.
* Compatibility of both Leroux CAR implementations with standard MCMC and HMC sampling, sequential and parallel execution, and WAIC calculation.
* Auxiliary random generation functions for compatibility with `NIMBLE`, which generate independent normal values, centered when `zero_mean = 1`, rather than exact draws from the Leroux CAR distribution.

## History

### Version `1.0.0`

* Added automatic loading of `nimble` and `nimbleHMC` when loading `nimbleTools`, so users no longer need to load these packages separately.
* Added sampler-level computation times to the output of `pNimble()`, allowing users to identify computational bottlenecks in each MCMC chain.
* Added `lerouxCAR()`, a new setup-based implementation of the Leroux CAR distribution that accepts standard neighbourhood inputs (a binary neighbourhood matrix, `adj` and `num` vectors, or graph objects) and precomputes `Lambda` and `from.to`, simplifying model specification in `NIMBLE`.
* Added the `zero_mean_strength` argument to both Leroux CAR implementations, allowing users to control the strength of the zero-mean constraint. The default value is `100`.
* Added the `modelObjects` argument to `pNimble()` to support specialized `NIMBLE` objects in sequential and parallel MCMC execution and WAIC calculation.
* Preserved compatibility with the original `dcar_leroux()` and `rcar_leroux()` functions.
* Improved the documentation and examples for the package functions.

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

* Assess the sensitivity of the `zero_mean_strength` parameter used in the stochastic zero-mean constraint, currently set to `100` by default. _Additional simulation studies are required._
* Implement exact random generation from the Leroux CAR distribution, following GMRF simulation methods such as those described by Rue and Held. _The current random generation functions are only included for `NIMBLE` compatibility._
* Explore the implementation of a BYM2 spatial prior in `NIMBLE`, alongside the Leroux CAR distribution. _Its implementation and compatibility with HMC need to be checked._

## Funding

The development of `nimbleTools` has been supported by the projects PID2022-136455NB-I00, funded by the Ministerio de Ciencia, Innovación y Universidades of Spain (MCIN/AEI/10.13039/501100011033) and the European Regional Development Fund (FEDER, EU), and PID2025-172789NB-I00 (BAYESIANS-10.0), funded by the Ministerio de Ciencia, Innovación y Universidades of Spain (MICIU/AEI/10.13039/501100011033). Additional funding has been provided by the Dirección General de Ciencia e Investigación (Generalitat Valenciana) through project CIAICO/2026/165.
