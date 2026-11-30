#' Prepare specialized NIMBLE model objects
#'
#' Prepare the environment used by nimbleModel() to locate the specialized
#' objects previously exported to the current worker.
#'
#' @param control.model List of arguments passed to `nimble::nimbleModel()`.
#' @param modelObjectNames Character vector with the names of the specialized
#'   NIMBLE objects exported to the current worker.
#'
#' @returns The updated `control.model` list containing the environment
#'   required to locate the specialized NIMBLE objects.
#'
#' @keywords internal
useModelObjects <- function(control.model, modelObjectNames) {

  # Retrieve the existing specialized objects from the worker's global environment
  objects <- mget(modelObjectNames, envir = globalenv(), inherits = FALSE)

  # Preserve the environment supplied by the user, if any
  userEnv <- control.model$userEnv
  if (is.null(userEnv)) userEnv <- globalenv()

  # Create a new environment containing the same specialized objects,
  # without modifying the worker's global environment
  control.model$userEnv <- list2env(objects, parent = userEnv)

  control.model
}
