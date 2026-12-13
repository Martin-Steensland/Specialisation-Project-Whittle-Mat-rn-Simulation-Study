library(rSPDE)

simulate_field <- function(mesh, alpha, d, sigma, rho, m) {
  #' Simulate a Latent Whittle-Matérn Field on a Mesh
  #'
  #' Simulates a spatial field using the finite-element representation of a
  #' Whittle-Matérn SPDE on a supplied two-dimensional mesh.
  #'
  #' The Matérn smoothness parameter is calculated as
  #' \eqn{\nu = \alpha - d/2}. The corresponding SPDE parameters are
  #' calculated from the marginal standard deviation \eqn{\sigma} and
  #' practical range \eqn{\rho}, using
  #' \deqn{\kappa = \frac{\sqrt{8\nu}}{\rho}}
  #' and
  #' \deqn{\tau = \sqrt{\frac{1}{4\pi\nu\kappa^{2\nu}\sigma^2}}.}
  #'
  #' The function uses `rspde::matern.operators()` to construct the
  #' discretized Matérn operators and `simulate()` to generate a realization.
  #' The returned field contains the simulated finite-element coefficients,
  #' which can be evaluated at arbitrary spatial locations using the mesh
  #' basis functions.
  #'
  #' @param mesh An `fm_mesh_2d` mesh object used for the finite-element
  #'   representation.
  #' @param alpha Positive numeric scalar specifying the order parameter
  #'   of the SPDE.
  #' @param d Positive numeric scalar specifying the spatial dimension.
  #'   For a two-dimensional spatial field, use `d = 2`.
  #' @param sigma Positive numeric scalar specifying the marginal standard
  #'   deviation of the Matérn field.
  #' @param rho Positive numeric scalar specifying the practical range
  #'   of the Matérn field.
  #' @param m Positive integer specifying the approximation order passed
  #'   to `rspde::matern.operators()`.
  #'
  #' @return A list containing:
  #' \describe{
  #'   \item{range}{The supplied practical range \eqn{\rho}.}
  #'   \item{sigma}{The supplied marginal standard deviation \eqn{\sigma}.}
  #'   \item{nu}{The Matérn smoothness parameter \eqn{\nu}.}
  #'   \item{alpha}{The supplied SPDE order parameter.}
  #'   \item{kappa}{The derived inverse-range parameter \eqn{\kappa}.}
  #'   \item{tau}{The derived scaling parameter \eqn{\tau}.}
  #'   \item{operator}{The operator object returned by
  #'     `rspde::matern.operators()`.}
  #'   \item{field}{A numeric vector of simulated finite-element
  #'     coefficients.}
  #' }
  #'
  #' @seealso [rspde::matern.operators()]
  #'
  #' @examples
  #' set.seed(123)
  #' locations <- generate_locations(n_obs = 100)
  #' mesh <- generate_2d_mesh(locations)
  #'
  #' result <- sim_true_latent_field(
  #'   mesh = mesh,
  #'   alpha = 2,
  #'   d = 2,
  #'   sigma = 1,
  #'   rho = 0.4,
  #'   m = 2
  #' )
  
  # Argument safety checks
  stopifnot(
    length(alpha) == 1,
    is.finite(alpha),
    alpha > 0,
    length(d) == 1,
    is.finite(d),
    d > 0,
    length(sigma) == 1,
    is.finite(sigma),
    sigma > 0,
    length(rho) == 1,
    is.finite(rho),
    rho > 0,
    length(m) == 1,
    is.finite(m),
    m >= 1,
    m == as.integer(m)
  )
  
  # Derive Matérn/SPDE parameters
  nu <- alpha - d / 2
  
  if (nu <= 0) {
    stop("The Matérn smoothness parameter nu = alpha - d/2 must be positive.")
  }
  
  kappa <- sqrt(8 * nu) / rho
  tau <- sqrt(1 / (4 * pi * nu * kappa^(2 * nu) * sigma^2))
  
  # Construct the discretized Matérn operators
  op <- rSPDE::matern.operators(
    mesh = mesh,
    nu = nu,
    range = rho,
    sigma = sigma,
    m = as.integer(m),
    parameterization = "matern"
  )
  
  # Generate a realization of the latent field
  u <- as.numeric(simulate(op))
  
  # Return the realization and its associated parameters
  result <- list(
    range = rho,
    sigma = sigma,
    nu = nu,
    alpha = alpha,
    kappa = kappa,
    tau = tau,
    operator = op,
    field = u
  )
  
  return(result)
}



simulate_observations <- function(mesh, locations, result, sigma_epsilon = 1) {
  #' Simulate Noisy Observations from a Latent Spatial Field
  #'
  #' Generates noisy observations of a simulated latent spatial field at
  #' specified spatial locations.
  #'
  #' The latent field is evaluated at the observation locations using the
  #' finite-element basis functions associated with the supplied mesh.
  #' Independent Gaussian observation noise is then added:
  #'
  #' \deqn{y_i = u(\mathbf{s}_i) + \varepsilon_i,}
  #' \deqn{\varepsilon_i \sim \mathcal{N}(0, \sigma_\varepsilon^2).}
  #'
  #' The function is intended to be used together with
  #' [simulate_field()] when generating synthetic datasets for
  #' parameter estimation, Bayesian inference, spatial prediction and
  #' model evaluation.
  #'
  #' @param mesh An `fm_mesh_2d` mesh object used for the finite-element
  #'   representation of the latent field.
  #' @param locations Numeric matrix or data frame containing the spatial
  #'   observation coordinates. Must have two columns representing the
  #'   x- and y-coordinates, in that order.
  #' @param result A list returned by [simulate_field()], containing
  #'   the simulated finite-element coefficients in `result$field`.
  #' @param sigma_epsilon Non-negative numeric scalar specifying the
  #'   standard deviation of the Gaussian observation noise.
  #'   Defaults to `1`.
  #'
  #' @return A data frame with one row per observation and the following
  #'   columns:
  #'   \describe{
  #'     \item{x, y}{Spatial coordinates of the observation locations.}
  #'     \item{u_true}{True latent field evaluated at each observation
  #'       location.}
  #'     \item{epsilon}{Simulated Gaussian observation noise.}
  #'     \item{y_obs}{Simulated noisy observations.}
  #'   }
  #'
  #' @seealso [simulate_field()]
  #'
  #' @examples
  #' set.seed(1)
  #'
  #' locations <- generate_locations(n_obs = 100)
  #' mesh <- generate_2d_mesh(locations)
  #'
  #' result <- simulate_field(
  #'   mesh = mesh,
  #'   alpha = 2,
  #'   d = 2,
  #'   sigma = 1,
  #'   rho = 0.4,
  #'   m = 2
  #' )
  #'
  #' observations <- simulate_observations(
  #'   mesh = mesh,
  #'   locations = locations,
  #'   result = result,
  #'   sigma_epsilon = 0.5
  #' )
  
  # Convert locations to a matrix if supplied as a data frame
  locations <- as.matrix(locations)
  
  # Argument safety checks
  stopifnot(
    is.numeric(locations),
    ncol(locations) == 2,
    nrow(locations) >= 1,
    all(is.finite(locations)),
    is.list(result),
    is.numeric(result$field),
    length(result$field) > 0,
    all(is.finite(result$field)),
    length(sigma_epsilon) == 1,
    is.finite(sigma_epsilon),
    sigma_epsilon >= 0
  )
  
  # Evaluate the latent field at the observation locations
  A_obs <- fmesher::fm_basis(mesh, loc = locations)
  
  u_true <- as.numeric(A_obs %*% result$field)
  
  # Generate independent Gaussian observation noise
  epsilon <- rnorm(n = nrow(locations), mean = 0, sd = sigma_epsilon)
  
  # Construct the noisy observations
  y_obs <- u_true + epsilon
  
  # Return the simulated dataset
  observations <- data.frame(
    x = locations[, 1],
    y = locations[, 2],
    u_true = u_true,
    epsilon = epsilon,
    y_obs = y_obs
  )
  
  return(observations)
}