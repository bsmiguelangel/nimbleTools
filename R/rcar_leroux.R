utils::globalVariables(c("rnorm", "nimNumeric", "returnType"))

#' Random generation function associated with the Leroux CAR distribution
#'
#' Simple random generation function associated with [dcar_leroux()].
#'
#' This function is included for compatibility with NIMBLE user-defined
#' distributions. It generates independent normal values with mean zero and
#' standard deviation given by the `sd` argument, which are optionally centered
#' to have mean zero. Therefore, it should be understood as a simple generator
#' for initial or simulated values, not as an exact simulation from the Leroux
#' CAR distribution.
#'
#' @param n Argument included for compatibility with NIMBLE user-defined
#'   distributions. It should be set to `1`.
#' @param rho Spatial dependence parameter. Values close to 0 correspond to
#'   weak spatial dependence, while values close to 1 correspond to strong
#'   spatial dependence. This argument is included for compatibility and
#'   does not affect the generated values.
#' @param sd Positive scale parameter of the spatial random effects,
#'   corresponding to \eqn{\sigma} in the Leroux CAR distribution.
#'   It is used as the standard deviation of the normal values generated
#'   before applying the optional centering.
#' @param Lambda Numeric vector containing the eigenvalues of
#'   \eqn{\boldsymbol{D} - \boldsymbol{W}}, where \eqn{\boldsymbol{D}} is the
#'   diagonal matrix of the numbers of neighbours and \eqn{\boldsymbol{W}} is
#'   the neighbourhood matrix. This object can be constructed using
#'   [lerouxObjects()]. Its length determines the number of generated values.
#' @param from.to Matrix with two columns defining the distinct neighbouring
#'   pairs. Each row contains the indices of two neighbouring spatial units.
#'   The implementation assumes that each neighbouring pair is included once.
#'   This object can be constructed using [lerouxObjects()]. This argument is
#'   included for compatibility and does not affect the generated values.
#' @param zero_mean Numeric indicator. If `zero_mean = 1`, generated values are
#'   centered to have mean zero. If `zero_mean = 0`, generated values are not
#'   centered. The default is `0`.
#' @param zero_mean_strength Positive numeric factor controlling the strength
#'   of the stochastic zero-mean constraint in [dcar_leroux()]. The default
#'   is `100`. This argument is included for compatibility and does not
#'   affect the random generation function.
#'
#' @returns A numeric vector of generated values of length equal to the
#'   number of spatial units.
#'
#' @seealso [dcar_leroux()], [lerouxObjects()], [lerouxCAR()]
#'
#' @examples
#' # Binary neighbourhood matrix for three spatial units
#' W <- matrix(c(0, 1, 0,
#'               1, 0, 1,
#'               0, 1, 0),
#'             nrow = 3, byrow = TRUE)
#'
#' # Construct the neighbourhood objects
#' leroux.obj <- lerouxObjects(W)
#'
#' # Auxiliary random generator (not exact Leroux CAR draws)
#' set.seed(1)
#' x <- rcar_leroux(n = 1,
#'                  rho = 0.65,
#'                  sd = 0.1,
#'                  Lambda = leroux.obj$Lambda,
#'                  from.to = leroux.obj$from.to,
#'                  zero_mean = 1,
#'                  zero_mean_strength = 100)
#'
#' x
#'
#' @export
rcar_leroux <- nimble::nimbleFunction(
  name = "rcar_leroux",
  run = function(n = integer(0),
                 rho = double(0),
                 sd = double(0),
                 Lambda = double(1),
                 from.to = double(2),
                 zero_mean = double(0, default = 0),
                 zero_mean_strength = double(0, default = 100)) {

    # Number of small areas
    NAreas <- length(Lambda)

    # Simulated values
    x <- nimNumeric(NAreas)
    for (i in 1:NAreas) {
      x[i] <- rnorm(1, mean = 0, sd = sd)
    }

    # Center generated values when requested
    if (zero_mean == 1) {
      x.mean <- mean(x[1:NAreas])
      for (i in 1:NAreas) {
        x[i] <- x[i] - x.mean
      }
    }

    returnType(double(1))
    return(x)
  }
)
