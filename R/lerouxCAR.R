utils::globalVariables(c("ADbreak", "dnorm", "rnorm", "nimInteger",
                         "nimNumeric", "pow", "returnType"))

#' Leroux CAR distribution with precomputed neighbourhood information
#'
#' Create a Leroux conditional autoregressive distribution for use in NIMBLE
#' models. Neighbourhood information is supplied when the object is created,
#' rather than as arguments to the density in the model code.
#'
#' The Leroux CAR prior is a spatial prior for a vector of random effects
#' \eqn{\boldsymbol{\theta} = (\theta_1, \dots, \theta_K)}. Given a spatial
#' binary neighbourhood matrix \eqn{\boldsymbol{W}}, the model can be written
#' through the full conditional distributions
#'
#' \deqn{
#' \theta_k \mid \boldsymbol{\theta}_{-k}, \sigma^2, \rho
#' \sim
#' N\left(
#' \frac{\rho}{1 - \rho + \rho w_{k+}}
#' \sum_{j \sim k} \theta_j,
#' \frac{\sigma^2}{1 - \rho + \rho w_{k+}}
#' \right),
#' }
#'
#' where \eqn{w_{k+}} is the number of neighbours of spatial unit \eqn{k}.
#' The parameter \eqn{\rho} controls the amount of spatial dependence.
#'
#' Equivalently, the joint distribution can be written as
#'
#' \deqn{
#' \boldsymbol{\theta} \mid \sigma^2, \rho
#' \sim
#' N\left(
#' \boldsymbol{0},
#' \sigma^2
#' \left[
#' \rho(\boldsymbol{D} - \boldsymbol{W}) + (1 - \rho)\boldsymbol{I}
#' \right]^{-1}
#' \right),
#' }
#'
#' where \eqn{\boldsymbol{D}} is the diagonal matrix of row sums of
#' \eqn{\boldsymbol{W}}.
#'
#' The `setup` code calls [lerouxObjects()] to calculate the eigenvalues of
#' \eqn{\boldsymbol{D} - \boldsymbol{W}} and the distinct neighbouring pairs.
#' These quantities are stored in the resulting object and reused by its
#' density method, avoiding repeated neighbourhood preprocessing during MCMC.
#'
#' When `zero_mean = 1`, a stochastic zero-mean constraint is added through
#' a normal density for the mean of the spatial random effects, with mean zero
#' and standard deviation `sd / (zero_mean_strength * sqrt(NAreas))`, where
#' `NAreas` is the number of spatial units. Larger values of
#' `zero_mean_strength` impose a stronger constraint.
#'
#' @param W Optional binary neighbourhood matrix. Rows and columns must
#'   correspond to the same spatial units. The matrix must be square,
#'   symmetric, contain only `0` and `1` values, and have a zero diagonal.
#' @param adj Optional vector containing the indices of adjacent areas for each
#'   area, using the usual `WinBUGS` neighbourhood representation. Must be
#'   provided together with `num`.
#' @param num Optional vector giving the number of neighbours of each area,
#'   using the usual `WinBUGS` neighbourhood representation. Its length must
#'   equal the total number of areas. Must be provided together with `adj`.
#' @param graph Optional graph representation. This can be an `spdep` `nb`
#'   object (such as one produced by `spdep::poly2nb()`), a dense or sparse
#'   adjacency matrix (including those used in INLA), or an INLA-like graph
#'   object containing a list of neighbours in its `nbs` element (such as one
#'   returned by `INLA::inla.read.graph()`). For matrices supplied as `graph`,
#'   nonzero entries are treated as neighbours.
#'
#' @section Neighbourhood inputs:
#' Exactly one neighbourhood representation must be supplied: `W`, both `adj`
#' and `num`, or `graph`. The inputs have the same meaning as in
#' [lerouxObjects()], which also validates the neighbourhood structure.
#'
#' @section Density method (`leroux$dcar()`):
#' The returned object provides a `dcar` method with the following arguments:
#' \describe{
#'   \item{x}{Numeric vector of spatial random effects. Its length must equal
#'     the number of spatial units. In NIMBLE model code, this corresponds
#'     to the random variable on the left of `~`.}
#'   \item{rho}{Spatial dependence parameter. Values close to 0 correspond to
#'     weak spatial dependence, while values close to 1 correspond to strong
#'     spatial dependence.}
#'   \item{sd}{Positive scale parameter of the spatial random effects,
#'     corresponding to \eqn{\sigma} in the Leroux CAR distribution.}
#'   \item{zero_mean}{Numeric indicator. If `zero_mean = 1`, a stochastic
#'     zero-mean constraint is added to the spatial random effects. If
#'     `zero_mean = 0`, no constraint is added. The default is `0`.}
#'   \item{zero_mean_strength}{Positive numeric factor controlling the strength
#'     of the stochastic zero-mean constraint. Larger values impose a stronger
#'     constraint. The default is `100`. This argument has no effect when
#'     `zero_mean = 0`.}
#'   \item{log}{Logical or integer indicator. If `TRUE`, the log-density is
#'     returned. If `FALSE`, the density is returned. The default is `FALSE`.}
#' }
#'
#' Unlike [dcar_leroux()], the method does not require `Lambda` or `from.to`
#' as arguments because they have already been calculated during `setup`.
#' When using this distribution in NIMBLE model code, it is recommended to
#' specify `zero_mean` and `zero_mean_strength` explicitly.
#'
#' @section Random generation method (`leroux$rcar()`):
#' The object also provides an `rcar` method with arguments `n`, `rho`, `sd`,
#' `zero_mean`, and `zero_mean_strength`. The argument `n` is included for
#' compatibility with NIMBLE distribution methods and should be set to `1`.
#' The method returns a single vector of length equal to the number of spatial
#' units. The arguments `rho` and `zero_mean_strength` do not affect the
#' generated values.
#'
#' As in [rcar_leroux()], this method generates independent normal values with
#' mean zero and standard deviation `sd`. If `zero_mean = 1`, the generated
#' values are centered to have mean zero. This method is intended for
#' initialization or simple simulated values; it does **not** generate exact
#' draws from the Leroux CAR distribution.
#'
#' @returns A NIMBLE `nimbleFunction` object containing the precomputed
#'   neighbourhood information and the `dcar` and `rcar` methods. The `dcar`
#'   method returns the density or log-density of the Leroux CAR distribution.
#'   The `rcar` method returns a numeric vector of generated values.
#'
#' @seealso [dcar_leroux()], [rcar_leroux()], [lerouxObjects()]
#'
#' @examples
#' # Binary neighbourhood matrix for three spatial units
#' W <- matrix(c(0, 1, 0,
#'               1, 0, 1,
#'               0, 1, 0),
#'             nrow = 3, byrow = TRUE)
#'
#' # Alternative neighbourhood representations
#' adj <- c(2, 1, 3, 2)
#' num <- c(1, 2, 1)
#' graph <- list(nbs = list(2, c(1, 3), 2))
#' class(graph) <- "inla.graph"
#'
#' # Create a Leroux CAR object
#' leroux <- lerouxCAR(W = W)
#'
#' # Equivalent neighbourhood representations
#' leroux.adj <- lerouxCAR(adj = adj, num = num)
#' leroux.graph <- lerouxCAR(graph = graph)
#'
#' NAreas <- nrow(W)
#'
#' # Evaluate the density
#' leroux$dcar(x = c(-0.2, 0.1, 0.3),
#'             rho = 0.65,
#'             sd = 1,
#'             zero_mean = 0,
#'             zero_mean_strength = 100)
#'
#' # Specify a Leroux CAR prior in NIMBLE model code
#' modelCode <- nimble::nimbleCode({
#'   theta[1:NAreas] ~ leroux$dcar(rho = rho,
#'                                 sd = 1,
#'                                 zero_mean = 1,
#'                                 zero_mean_strength = 100)
#'
#'   rho ~ dunif(0, 1)
#' })
#'
#' # Auxiliary random generator (not exact Leroux CAR draws)
#' set.seed(1)
#' x <- leroux$rcar(n = 1,
#'                  rho = 0.65,
#'                  sd = 0.1,
#'                  zero_mean = 1,
#'                  zero_mean_strength = 100)
#'
#' x
#'
#' @import methods
#' @export
lerouxCAR <- nimble::nimbleFunction(
  setup = function(W = NULL, adj = NULL, num = NULL, graph = NULL) {

    # Prepare and validate the neighbourhood information once
    objects <- lerouxObjects(W = W, adj = adj, num = num, graph = graph)

    # Quantities stored for subsequent calls to dcar and rcar
    Lambda <- as.numeric(objects$Lambda)
    from.to <- matrix(as.integer(objects$from.to), ncol = 2)
    NAreas <- length(Lambda)
    NDist <- objects$NDist
  },
  methods = list(
    dcar = function(x = double(1), # Spatial random effect (vector)
                    rho = double(0), # Amount of spatial dependence (scalar)
                    sd = double(0), # Standard deviation (scalar)
                    zero_mean = double(0, default = 0), # Apply stochastic zero-mean constraint when 1
                    zero_mean_strength = double(0, default = 100), # Strength of the constraint
                    log = integer(0, default = 0)) {

      # Required vectors for distinct neighbouring pairs
      from <- nimInteger(NDist)
      to <- nimInteger(NDist)
      x.from <- nimNumeric(NDist)
      x.to <- nimNumeric(NDist)

      for (Dist in 1:NDist) {
        from[Dist] <- from.to[Dist, 1]
        to[Dist] <- from.to[Dist, 2]
        x.from[Dist] <- x[from[Dist]]
        x.to[Dist] <- x[to[Dist]]
      }

      # Log-determinant term
      logDet <- 0
      for (Area in 1:NAreas) {
        logDet <- logDet + log(rho * (Lambda[Area] - 1) + 1)
      }

      # Leroux CAR log-density using the stored neighbourhood information
      logDens <- sum(dnorm(x[1:NAreas], mean = 0,
                           sd = sd * pow(1 - rho, -1/2), log = TRUE)) -
        NAreas/2 * log(1 - rho) + logDet/2 -
        pow(sd, -2) * rho *
        sum(pow(x.from[1:NDist] - x.to[1:NDist], 2))/2

      # Add a stochastic zero-mean constraint when requested
      if (zero_mean == 1) {
        logDens <- logDens + dnorm(mean(x[1:NAreas]),
                                   mean = 0,
                                   sd = sd / (zero_mean_strength * pow(NAreas, 1/2)),
                                   log = TRUE)
      }

      returnType(double(0))
      if (log) {
        return(logDens)
      } else {
        return(exp(logDens))
      }
    },

    rcar = function(n = integer(0),
                    rho = double(0),
                    sd = double(0),
                    zero_mean = double(0, default = 0),
                    zero_mean_strength = double(0, default = 100)) {

      # Auxiliary generator, not an exact Leroux CAR simulator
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
  ),
  buildDerivs = list(dcar = list(ignore = c("Dist", "Area", "NAreas", "NDist")))
)
