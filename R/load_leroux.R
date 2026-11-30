#' Register the Leroux CAR distribution
#'
#' Register the Leroux CAR distribution implemented by [dcar_leroux()] and
#' [rcar_leroux()] so that it can be used in NIMBLE model code. Any previous
#' registration of the distribution is removed before registering the current
#' definition.
#'
#' @returns No return value. Called for its side effect of registering the
#'   distribution in NIMBLE.
#'
#' @keywords internal
load_leroux <- function() {

  # Deregister previous Leroux definition, if any
  suppressMessages(
    suppressWarnings(
      try(nimble::deregisterDistributions("dcar_leroux"), silent = TRUE)
    )
  )

  # Register the Leroux distribution in NIMBLE
  suppressMessages(
    nimble::registerDistributions(list(
      dcar_leroux = list(
        BUGSdist = "dcar_leroux(rho, sd, Lambda, from.to, zero_mean, zero_mean_strength)",
        types = c(
          "value = double(1)",
          "rho = double(0)",
          "sd = double(0)",
          "Lambda = double(1)",
          "from.to = double(2)",
          "zero_mean = double(0)",
          "zero_mean_strength = double(0)"
        ),
        pqAvail = FALSE
      )
    ))
  )
}
