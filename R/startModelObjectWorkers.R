#' Start workers for specialized NIMBLE model objects
#'
#' Create a PSOCK cluster, initialize its R workers and export a fresh
#' uncompiled instance of each specialized NIMBLE object to each worker.
#'
#' @param n Number of workers to create.
#' @param modelObjects Named list of zero-argument functions creating
#'   fresh, uncompiled specialized NIMBLE objects.
#' @param show.output Logical value indicating whether worker console
#'   output should be displayed. By default, output is displayed when
#'   a single worker is created.
#'
#' @returns A PSOCK cluster with the initialized workers and their
#'   corresponding specialized NIMBLE objects. The calling function
#'   is responsible for stopping the cluster.
#'
#' @keywords internal
startModelObjectWorkers <- function(n, modelObjects,
                                    show.output = (n == 1L)) {

  # Create independent R worker sessions
  cl <- if (show.output) parallel::makePSOCKcluster(n, outfile = "") else
    parallel::makePSOCKcluster(n)

  # Stop the cluster if worker initialization fails
  ready <- FALSE
  on.exit(if (!ready) parallel::stopCluster(cl), add = TRUE)

  # Initialize each worker using the library paths of the main R session
  initialize <- function(paths) {
    .libPaths(paths)

    # Load nimbleTools and its dependencies without startup messages
    suppressPackageStartupMessages(library(nimbleTools))
    NULL
  }

  # Allow worker initialization before loading the package namespace
  environment(initialize) <- baseenv()
  parallel::clusterCall(cl, initialize, .libPaths())

  # Export the original Leroux distribution functions for compatibility
  parallel::clusterExport(cl,
                          varlist = c("dcar_leroux", "rcar_leroux"),
                          envir = environment(dcar_leroux))

  # Create and export independent specialized objects for each worker
  for (i in seq_len(n)) {

    # Create fresh objects and check that they are uncompiled
    objects <- lapply(modelObjects, function(factory) {
      object <- factory()
      if (!nimble::is.nf(object) || nimble::is.Cnf(object)) {
        stop("Each modelObjects function must create an uncompiled specialized nimbleFunction.")
      }
      object
    })

    # Export the objects from a temporary environment to the current worker
    objectsEnv <- list2env(objects, parent = emptyenv())
    parallel::clusterExport(cl[i], varlist = names(objects), envir = objectsEnv)
  }

  # Return the initialized cluster without stopping its workers
  ready <- TRUE
  cl
}
