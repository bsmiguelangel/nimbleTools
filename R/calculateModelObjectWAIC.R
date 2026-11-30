#' Calculate WAIC for models with specialized NIMBLE objects
#'
#' Rebuild and compile a NIMBLE model in an independent R worker using
#' fresh specialized objects, and calculate WAIC from previously obtained
#' posterior samples.
#'
#' @param control.model List of arguments passed to `nimble::nimbleModel()`.
#' @param modelObjectNames Character vector with the names of the specialized
#'   NIMBLE objects previously exported to the current worker.
#' @param samples Matrix containing the combined posterior samples from
#'   all MCMC chains, including the variables required for WAIC calculation.
#'
#' @returns The WAIC result returned by `nimble::calculateWAIC()`.
#'
#' @keywords internal
calculateModelObjectWAIC <- function(control.model, modelObjectNames, samples) {

  # Register the original Leroux CAR distribution for compatibility
  load_leroux()

  # Make the worker's specialized NIMBLE objects available to nimbleModel()
  control.model <- useModelObjects(control.model, modelObjectNames)

  # Disable initial model checks, calculations and automatic differentiation
  control.model$check <- FALSE
  control.model$calculate <- FALSE
  control.model$buildDerivs <- FALSE

  # Rebuild and compile the model for WAIC calculation
  model.nimble <- do.call(nimble::nimbleModel, control.model, quote = TRUE)
  cmodel <- nimble::compileNimble(model.nimble)

  # Calculate WAIC using the combined posterior samples
  nimble::calculateWAIC(samples, cmodel)
}
