#' Run NIMBLE MCMC chains
#'
#' Run NIMBLE MCMC chains sequentially or in parallel and return posterior
#' samples and sampler computation times, with summaries and WAIC when requested.
#'
#' @param code NIMBLE model code, usually created with `nimble::nimbleCode()`.
#' @param data Named list with the observed data used by the model.
#' @param constants Named list with model constants.
#' @param inits Optional function returning initial values for each MCMC chain.
#' @param nchains Positive integer specifying the number of MCMC chains to run.
#'   Defaults to `3`.
#' @param seeds Numeric or integer vector with one seed per chain. If `NULL`,
#'   seeds are set to `1:nchains`.
#' @param summary If `TRUE`, posterior summaries are calculated when
#'   multiple chains are available.
#' @param monitors Optional character vector with the names of the model
#'   variables to return in the posterior samples. If `NULL`, all variables
#'   monitored by the MCMC configuration are returned.
#' @param ntfyAccount Optional email address or ntfy topic used to send a
#'   notification when the model run finishes. If `NULL`, no notification
#'   is sent.
#' @param email Logical value indicating whether the notification should be
#'   sent by email (`TRUE`) or through the ntfy app (`FALSE`).
#'   The default is `FALSE`.
#' @param WAIC If `TRUE`, the WAIC is calculated from the posterior samples.
#'   The stochastic parent nodes of the data nodes are automatically added to
#'   the internal monitored variables required for WAIC calculation.
#' @param HMC If `TRUE`, the model is configured to use HMC sampling
#'   inside `runChain()`.
#' @param replaceSamplers Optional list used to replace selected NIMBLE samplers.
#' @param parallel If `TRUE`, chains are run in parallel using a cluster with
#'   one worker per chain. If `FALSE`, chains are run sequentially.
#' @param control.model Optional list of arguments passed to `nimble::nimbleModel()`.
#' @param control.compile Optional list of arguments passed to `nimble::compileNimble()`.
#' @param control.configure Optional list of arguments passed to
#'   `nimble::configureMCMC()` or `nimbleHMC::configureHMC()`.
#' @param control.build Optional list of arguments passed to
#'   `nimble::buildMCMC()`.
#' @param ... Additional MCMC run arguments passed through `runChain()`,
#'   such as `niter`, `nburnin` and `thin`.
#' @param modelObjects Optional named list of zero-argument functions creating
#'   fresh, uncompiled specialized NIMBLE objects, such as those created by
#'   [lerouxCAR()]. Names must match the objects used in the model code.
#'   Each model receives its own instances of these objects. When
#'   `parallel = FALSE`, chains using specialized objects are run sequentially
#'   in separate R worker sessions.
#'
#' @returns A list containing:
#' \describe{
#'   \item{samples}{Posterior samples as a `coda::mcmc.list` object.}
#'   \item{summary}{Posterior summary, if `summary = TRUE`, multiple chains
#'     are available and the summary is successfully calculated.}
#'   \item{WAIC}{WAIC result, if `WAIC = TRUE`. If the calculation fails,
#'     `NA` is returned in this element.}
#'   \item{sampler.times}{Named list of data frames containing the sampler type,
#'     target nodes and accumulated computation time in seconds for each
#'     MCMC chain.}
#'   \item{total.time}{Total elapsed time in seconds.}
#' }
#'
#' @examples
#' \dontrun{
#' code <- nimble::nimbleCode({
#'   for (i in 1:N) {
#'     y[i] ~ dnorm(mu, sd = sigma)
#'   }
#'   mu ~ dnorm(0, sd = 10)
#'   sigma ~ dunif(0, 10)
#' })
#'
#' data <- list(y = rnorm(50))
#' constants <- list(N = 50)
#' inits <- function() {
#'   list(mu = 0, sigma = 1)
#' }
#'
#' fit <- pNimble(code = code,
#'                data = data,
#'                constants = constants,
#'                inits = inits,
#'                nchains = 3,
#'                monitors = c("mu", "sigma"),
#'                parallel = TRUE)
#'
#' fit$samples
#' fit$summary
#' fit$sampler.times
#' fit$total.time
#' }
#'
#' @import nimble
#' @import nimbleHMC
#' @export
pNimble <- function(code = NULL, data = NULL, constants = NULL, inits = NULL,
                    nchains = 3, seeds = NULL, summary = TRUE, monitors = NULL,
                    ntfyAccount = NULL, email = FALSE, WAIC = FALSE, HMC = FALSE,
                    replaceSamplers = NULL, parallel = TRUE,
                    control.model = NULL, control.compile = NULL,
                    control.configure = NULL, control.build = NULL, ..., modelObjects = NULL) {

  # Record the starting time
  time.start <- Sys.time()

  # Send notification when the function exits, even if an error occurs
  on.exit({
    time.end <- Sys.time()
    total.time <- as.numeric(difftime(time.end, time.start,
                                      units = "secs"))
    notify(time = total.time,
           email = email,
           ntfyAccount = ntfyAccount,
           model = "NIMBLE model")
  }, add = TRUE)

  # Create the control lists when they are not provided by the user
  if (is.null(control.model)) control.model <- list()

  # Add model components to the control.model list when provided directly
  if (!is.null(code)) control.model$code <- code
  if (!is.null(data)) control.model$data <- data
  if (!is.null(constants)) control.model$constants <- constants

  # Add monitored variables to the MCMC configuration
  if (!is.null(monitors)) {
    if (is.null(control.configure)) {
      control.configure <- list()
    }
    control.configure$monitors <- monitors
  }

  # Create the remaining control lists when they are not provided by the user
  if (is.null(control.configure)) control.configure <- list()
  if (is.null(control.compile)) control.compile <- list()
  if (is.null(control.build)) control.build <- list()

  # Set default seeds when none are provided
  if (is.null(seeds)) seeds <- 1:nchains

  # Validate the main input arguments
  checkArguments(inits = inits, nchains = nchains, seeds = seeds, summary = summary,
                 monitors = monitors, ntfyAccount = ntfyAccount, email = email,
                 WAIC = WAIC, HMC = HMC, replaceSamplers = replaceSamplers, parallel = parallel,
                 control.model = control.model, control.compile = control.compile,
                 control.configure = control.configure, control.build = control.build)

  # Check that nimbleHMC is available when HMC sampling is requested
  if (HMC && !requireNamespace("nimbleHMC", quietly = TRUE)) {
    stop("Package 'nimbleHMC' is required when HMC = TRUE.")
  }

  # Validate the specialized model object specifications
  if (is.list(modelObjects) && length(modelObjects) == 0L) modelObjects <- NULL
  if (!is.null(modelObjects)) {
    objectNames <- names(modelObjects)
    if (!is.list(modelObjects) || is.null(objectNames) ||
        anyNA(objectNames) || any(!nzchar(objectNames)) ||
        anyDuplicated(objectNames) ||
        !all(vapply(modelObjects, is.function, logical(1)))) {
      stop("modelObjects must be a named list of zero-argument functions.")
    }
    if (any(objectNames %in% c("dcar_leroux", "rcar_leroux"))) {
      stop("modelObjects names cannot replace dcar_leroux or rcar_leroux.")
    }
  }

  # Run the MCMC chains
  if (!is.null(modelObjects)) {

    # The same worker infrastructure is used in both modes. In sequential
    # mode, each cluster has one worker and is stopped before the next chain.
    runChains <- function(chainSeeds) {
      cl <- startModelObjectWorkers(length(chainSeeds), modelObjects,
                                    show.output = !parallel)
      on.exit(parallel::stopCluster(cl), add = TRUE)
      parallel::parLapply(cl, chainSeeds, runChain, inits = inits,
                          control.model = control.model,
                          control.compile = control.compile,
                          control.configure = control.configure,
                          control.build = control.build,
                          HMC = HMC, replaceSamplers = replaceSamplers,
                          WAIC = WAIC, modelObjectNames = names(modelObjects), ...)
    }

    if (parallel) {
      resul <- runChains(seeds)
    } else {
      resul <- lapply(seeds, function(seed) runChains(seed)[[1L]])
    }

  } else if (parallel) {

    # A cluster with one worker per chain is created
    my.cluster <- parallel::makeCluster(nchains)

    # Ensure that the cluster is stopped if the function exits unexpectedly
    on.exit({if (!is.null(my.cluster))
      parallel::stopCluster(my.cluster)}, add = TRUE)

    # Load NIMBLE in each worker
    parallel::clusterEvalQ(my.cluster, {
      library(nimble)
    })

    # Export the Leroux distribution functions to each worker so that NIMBLE
    # can find them when processing model code in parallel
    parallel::clusterExport(my.cluster,
                            varlist = c("dcar_leroux", "rcar_leroux"),
                            envir = environment(dcar_leroux))

    # Load nimbleHMC in each worker when HMC sampling is requested
    if (HMC) {
      parallel::clusterEvalQ(my.cluster, {
        library(nimbleHMC)
      })
    }

    # Run one independent NIMBLE chain for each seed in parallel
    resul <- parallel::parLapply(cl = my.cluster, X = seeds, fun = runChain, inits = inits,
                                 control.model = control.model, control.compile = control.compile,
                                 control.configure = control.configure, control.build = control.build,
                                 HMC = HMC, replaceSamplers = replaceSamplers, WAIC = WAIC, ...)

    # Stop the cluster once all chains have finished
    parallel::stopCluster(my.cluster)
    my.cluster <- NULL

  } else {

    # Run one independent NIMBLE chain for each seed sequentially
    resul <- lapply(X = seeds, FUN = runChain, inits = inits,
                    control.model = control.model, control.compile = control.compile,
                    control.configure = control.configure, control.build = control.build,
                    HMC = HMC, replaceSamplers = replaceSamplers, WAIC = WAIC, ...)
  }

  # Organize the results from all MCMC chains

  # Name the outputs according to the chain number
  names(resul) <- paste0("chain", 1:length(resul))
  resul2 <- list()

  # Convert the raw samples into a coda mcmc.list object
  samples.all <- coda::as.mcmc.list(lapply(resul, function(x) {coda::as.mcmc(x$samples)}))

  # Store all posterior samples before applying the user's monitor selection
  resul2$samples <- samples.all

  # Add sampler computation times for each chain
  resul2$sampler.times <- lapply(resul, function(x) x$sampler.times)

  # Restrict the returned samples to the requested variables, while
  # retaining the complete samples for WAIC calculation
  if (!is.null(monitors)) {

    sample.names <- colnames(samples.all[[1]])

    selected <- unlist(lapply(monitors, function(monitor) {
      sample.names[sample.names == monitor |
                     startsWith(sample.names, paste0(monitor, "["))]
    }), use.names = FALSE)

    selected <- unique(selected)

    if (length(selected) == 0) {
      stop("None of the variables in monitors were found in the posterior samples.")
    }

    resul2$samples <- coda::as.mcmc.list(lapply(samples.all, function(x) {
      coda::as.mcmc(x[, selected, drop = FALSE])
    }))
  }

  if (summary) {

    # Try to calculate posterior summaries, but return posterior samples if summary fails
    summary.result <- tryCatch({

      # Summary is only calculated when several chains are available
      if (length(resul2$samples) > 1) {

        # Combine all chains to detect problematic variables
        AllSamples <- do.call(rbind, resul2$samples)

        # Identify variables with zero variance or undefined variance
        Var0s <- which(apply(AllSamples, 2, stats::var) == 0)
        NAs <- which(is.na(apply(AllSamples, 2, stats::var)))

        if (length(Var0s) > 0 | length(NAs) > 0) {

          # Remove problematic variables before calculating the standard summary
          aux <- lapply(resul2$samples, function(x) {x[, -c(Var0s, NAs), drop = FALSE]})
          summary.out <- MCMCvis::MCMCsummary(aux)

          if (length(Var0s) > 0) {

            # Add summary rows manually for variables with zero variance
            constant.values <- colMeans(AllSamples[, Var0s, drop = FALSE])

            newSummaries <- cbind(constant.values, rep(0, length(Var0s)),
                                  constant.values, constant.values,
                                  constant.values,
                                  rep(NA, length(Var0s)), rep(NA, length(Var0s)))

            rownames(newSummaries) <- colnames(AllSamples)[Var0s]
            colnames(newSummaries) <- colnames(summary.out)
            summary.out <- rbind(summary.out, newSummaries)
          }

          if (length(NAs) > 0) {

            # Add empty summary rows for variables with undefined variance
            newSummaries <- matrix(rep(NA, 7 * length(NAs)), ncol = 7)
            rownames(newSummaries) <- colnames(AllSamples)[NAs]
            colnames(newSummaries) <- colnames(summary.out)
            summary.out <- rbind(summary.out, newSummaries)
          }

          # Reorder the summary to match the original variable order
          summary.out <- summary.out[match(colnames(AllSamples),
                                           rownames(summary.out)), ]
        } else {

          # Standard summary when no problematic variables are found
          summary.out <- MCMCvis::MCMCsummary(resul2$samples)
        }

        summary.out

      } else {
        warning("Summary cannot be calculated with a single chain. Posterior samples are returned without summary.")
        NULL
      }

    }, error = function(e) {

      warning("Summary could not be calculated. Posterior samples are returned without summary. ",
              "Original error: ", conditionMessage(e))

      NULL
    })

    if (!is.null(summary.result)) {
      resul2$summary <- summary.result
    }
  }

  if (WAIC) {

    # Try to calculate WAIC, but return posterior samples if WAIC fails
    WAIC.result <- tryCatch({

      if (!is.null(modelObjects)) {
        # Create an independent worker with fresh specialized objects
        # to rebuild the model for WAIC calculation
        cl <- startModelObjectWorkers(1L, modelObjects, show.output = FALSE)
        tryCatch(
          parallel::clusterCall(cl, calculateModelObjectWAIC,
                                control.model, names(modelObjects),
                                do.call(rbind, samples.all))[[1L]],
          finally = parallel::stopCluster(cl)
        )
      } else {
        # Calculate WAIC without displaying informational console output
        invisible(utils::capture.output(
          waic <- suppressMessages({

            # Register the Leroux CAR distribution
            load_leroux()

            # Rebuild and compile the model using the original model specification
            control.waic.model <- control.model
            control.waic.model$check <- FALSE
            control.waic.model$calculate <- FALSE
            control.waic.model$buildDerivs <- FALSE

            model.nimble <- do.call(nimble::nimbleModel,
                                    control.waic.model,
                                    quote = TRUE)

            cmodel <- nimble::compileNimble(model.nimble)

            nimble::calculateWAIC(do.call(rbind, samples.all), cmodel)
          })
        ))

        waic
      }

    }, error = function(e) {

      warning("WAIC could not be calculated. Posterior samples are returned without WAIC. ",
              "Original error: ", conditionMessage(e))

      NA
    })

    resul2$WAIC <- WAIC.result
  }

  # Add total computation time to the output object
  time.end <- Sys.time()
  resul2$total.time <- as.numeric(difftime(time.end, time.start, units = "secs"))

  return(resul2)
}
