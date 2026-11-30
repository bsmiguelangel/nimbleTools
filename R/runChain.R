#' Run one NIMBLE chain
#'
#' Build, configure, compile and run one NIMBLE MCMC chain, returning posterior
#' samples and sampler computation times.
#'
#' @param seed Numeric value used as seed for model initialization and MCMC
#'   sampling.
#' @param inits Optional function returning initial values for the chain.
#' @param control.model Optional list of arguments passed to
#'   `nimble::nimbleModel()`.
#' @param control.compile Optional list of arguments passed to
#'   `nimble::compileNimble()`.
#' @param control.configure Optional list of arguments passed to
#'   `nimble::configureMCMC()` or `nimbleHMC::configureHMC()`.
#' @param control.build Optional list of arguments passed to
#'   `nimble::buildMCMC()`.
#' @param HMC Logical value indicating whether HMC sampling should be used.
#' @param WAIC Logical value indicating whether the stochastic parent nodes of
#'   the data nodes should be added to the internal monitored variables for
#'   subsequent WAIC calculation.
#' @param replaceSamplers Optional list used to replace default NIMBLE samplers.
#' @param niter Total number of MCMC iterations. Defaults to `10000`.
#' @param nburnin Number of initial MCMC iterations to discard. Defaults to `0`.
#' @param ... Additional arguments passed to the compiled MCMC `run()` method,
#'   such as `thin`.
#' @param modelObjectNames Optional names of specialized NIMBLE objects already
#'   exported to the current worker by [pNimble()].
#'
#' @returns A list containing:
#' \describe{
#'   \item{samples}{Posterior samples as a matrix.}
#'   \item{sampler.times}{Data frame with the sampler type, target nodes
#'     and accumulated computation time in seconds for each sampler.}
#' }
#'
#' @keywords internal
runChain <- function(seed, inits = NULL, control.model, control.compile,
                     control.configure, control.build,
                     HMC, WAIC, replaceSamplers,
                     niter = 10000, nburnin = 0, ..., modelObjectNames = NULL) {

  # Set the seed for model initialization
  set.seed(seed)

  # Check that nimbleHMC is available when HMC sampling is requested
  if (HMC && !requireNamespace("nimbleHMC", quietly = TRUE)) {
    stop("Package 'nimbleHMC' is required when HMC = TRUE.")
  }

  # Register the original Leroux CAR distribution in the current R session
  load_leroux()

  # Create empty control lists when they are not provided
  if (is.null(control.configure)) control.configure <- list()
  if (is.null(control.compile)) control.compile <- list()
  if (is.null(control.build)) control.build <- list()

  # Generate initial values for this chain, if provided
  if (!is.null(inits)) control.model$inits <- inits()

  # Make the worker's specialized NIMBLE objects available to nimbleModel()
  if (!is.null(modelObjectNames)) {
    control.model <- useModelObjects(control.model, modelObjectNames)
  }

  # Build the NIMBLE model, enabling automatic differentiation when
  # HMC is requested
  model.nimble <- do.call(nimble::nimbleModel,
                          c(control.model, buildDerivs = HMC),
                          quote = TRUE)

  # Compile the NIMBLE model
  model.precompiled <- do.call(nimble::compileNimble,
                               c(model.nimble, control.compile),
                               quote = TRUE)

  # Add the stochastic parent nodes of the data nodes to the internal monitors
  # when WAIC is requested
  if (WAIC) {
    control.configure$monitors <- unique(c(control.configure$monitors,
                                           model.nimble$getParents(
                                             model.nimble$getNodeNames(dataOnly = TRUE),
                                             stochOnly = TRUE)))
  }

  # Configure the MCMC algorithm using standard NIMBLE samplers or HMC
  if (HMC) {
    model.configure <- do.call(nimbleHMC::configureHMC, c(model.nimble, control.configure), quote = TRUE)
  } else {
    model.configure <- do.call(nimble::configureMCMC, c(model.nimble, control.configure), quote = TRUE)
  }

  # Replace selected samplers when requested
  if (!is.null(replaceSamplers)) {
    for (i in seq_along(replaceSamplers[[1]])) {

      # Extract the arguments for the current sampler replacement
      theith <- lapply(replaceSamplers, function(y, j = i) {y[[j]]})

      # Omit arguments containing missing values
      theith <- Filter(Negate(anyNA), theith)

      # Replace the sampler for the specified target nodes
      do.call(model.configure$replaceSamplers, theith)
    }

    # Display the final sampler configuration
    model.configure$printSamplers()
  }

  # Build the MCMC algorithm from the final sampler configuration
  model.build <- do.call(nimble::buildMCMC, c(model.configure, control.build), quote = TRUE)

  # Compile the MCMC algorithm
  if (is.null(modelObjectNames)) {

    # Preserve the original compilation procedure
    model.compiled <- do.call(nimble::compileNimble, c(model.build, control.compile), quote = TRUE)

  } else {

    # Compile the MCMC in the same project as the model to reuse its
    # specialized NIMBLE objects
    control.mcmc.compile <- control.compile
    control.mcmc.compile$project <- model.nimble
    model.compiled <- do.call(nimble::compileNimble,
                              c(model.build, control.mcmc.compile), quote = TRUE)
  }

  # Reset the seed before running the MCMC
  set.seed(seed)

  # Run one MCMC chain and record computation times for individual samplers
  model.compiled$run(niter = niter, nburnin = nburnin, progressBar = FALSE, time = TRUE, ...)

  # Extract posterior samples from the primary set of monitors
  samples <- as.matrix(model.compiled$mvSamples)

  # Retrieve the sampler configurations and their accumulated computation times
  samplers <- model.configure$getSamplers()
  times <- model.compiled$getTimes()

  # Combine sampler types, target nodes and computation times in a data frame
  sampler.times <- data.frame(sampler = vapply(samplers, function(x) x$name, character(1)),
                              target = vapply(samplers, function(x) paste(x$target, collapse = ", "), character(1)),
                              seconds = as.numeric(times))

  return(list(samples = samples, sampler.times = sampler.times))
}
