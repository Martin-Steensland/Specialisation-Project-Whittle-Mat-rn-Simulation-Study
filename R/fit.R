library(rSPDE)


fit_matern_model <- function(
    observations,
    mesh,
    nu = NULL,
    m = 2,
    start = NULL,
    lower = NULL,
    upper = NULL,
    control = list(maxit = 500),
    estimate_nu = FALSE, 
    fix_nu_simple = TRUE
) {
  #' Fit a fractional Matérn SPDE model using maximum likelihood
  #'
  #' Fits a stationary Gaussian Matérn model to spatial observations using
  #' maximum likelihood estimation (ML). The latent field is represented using
  #' the covariance-based rational approximation implemented in the `rSPDE`
  #' package.
  #'
  #' The observation model is
  #' \deqn{
  #'   Y_i = u(\mathbf{s}_i) + \epsilon_i,
  #'   \qquad \epsilon_i \overset{\mathrm{iid}}{\sim}
  #'   N(0,\sigma_N^2),
  #' }
  #' where the latent field is a zero-mean Matérn Gaussian field with marginal
  #' standard deviation \eqn{\sigma}, range \eqn{\rho}, and smoothness
  #' \eqn{\nu}.
  #'
  #' By default the smoothness is treated as known and fixed, and the range,
  #' marginal standard deviation, and measurement-noise standard deviation are
  #' estimated jointly. With `estimate_nu = TRUE` the smoothness is estimated
  #' as well, jointly with the other three parameters. All estimated parameters
  #' are positive and are optimized on the logarithmic scale.
  #'
  #' @param observations Data frame containing columns `x`, `y`, and `y_obs`,
  #'   representing the observation coordinates and measured values.
  #' @param mesh Finite-element mesh used to construct the rational SPDE
  #'   approximation. Should be the same mesh used to simulate the latent field.
  #' @param nu Fixed Matérn smoothness parameter. **Ignored when
  #'   `estimate_nu = TRUE`**, so that a true value passed in by a simulation
  #'   driver (such as `run_inference()`) cannot leak into the fit. May be
  #'   `NULL` in that case.
  #' @param m Positive integer specifying the rational approximation order.
  #'   Should match the order used in the simulation if you want to avoid
  #'   introducing a difference in approximation order between simulation
  #'   and inference. Defaults to 2. It is held fixed, also when `nu` is
  #'   estimated.
  #' @param start Optional named list containing initial values for `sigma`,
  #'   `range`, and `sigma_e`, and, if `estimate_nu = TRUE`, `nu`. If omitted,
  #'   data-dependent starting values are used, and the starting smoothness is
  #'   0.8. When `nu` is estimated, the starting value must not make
  #'   \eqn{\alpha = \nu + d/2} an integer.
  #' @param lower Optional named numeric vector containing lower optimization
  #'   bounds for `sigma`, `range`, and `sigma_e` (and `nu`), on their natural
  #'   scales. When `estimate_nu = TRUE` and `nu` is missing, the default
  #'   smoothness bound (0.1) is used.
  #' @param upper Optional named numeric vector containing upper optimization
  #'   bounds, as for `lower`. The default upper bound for `nu` is 3.
  #' @param control Optional list passed to [stats::optim()].
  #' @param estimate_nu Logical; if `TRUE`, estimate the smoothness `nu`
  #'   instead of fixing it. Defaults to `FALSE`, which reproduces the earlier
  #'   fixed-smoothness behaviour.
  #' @param fix_nu_simple Logical; if `FALSE`, then true `nu` is used if not
  #'   estimated. Defaults to `TRUE`, which uses `nu=1`, simplest case when `nu`
  #'   isn't estimated.
  #'
  #' @return An object of class `matern_fit`, which is a list containing:
  #' \describe{
  #'   \item{operator}{Updated covariance-based rational Matérn SPDE object.}
  #'   \item{estimates}{Named vector of estimated `sigma`, `range`, and
  #'     `sigma_e` parameters, plus `nu` if it was estimated.}
  #'   \item{nu}{Smoothness used in the fitted operator: the fixed value, or
  #'     the estimate when `estimate_nu = TRUE`.}
  #'   \item{estimate_nu}{Whether the smoothness was estimated.}
  #'   \item{logLik}{Maximized marginal log-likelihood.}
  #'   \item{optim}{Complete optimization result returned by [stats::optim()].}
  #'   \item{at_bound}{Named logical vector, `TRUE` for each estimated parameter
  #'     that ended on (or within numerical tolerance of) its lower or upper
  #'     bound. Such estimates are limited by the bounds, not by the data.}
  #'   \item{A}{Observation matrix linking observations to the FEM basis.}
  #'   \item{y}{Observed response vector.}
  #'   \item{observations}{Original observation data frame.}
  #'   \item{mesh}{Finite-element mesh used for fitting.}
  #'   \item{m}{Rational approximation order.}
  #' }
  #'
  #' @details
  #' The likelihood is evaluated using [rSPDE::rSPDE.matern.loglike()].
  #' The rational approximation is constructed using
  #' [rSPDE::matern.operators()] with the Matérn parameterization.
  #'
  #' When `nu` is estimated, the initial operator is built at a starting
  #' smoothness for which \eqn{\alpha = \nu + d/2} is not an integer, so that
  #' it has the fractional (rational approximation) structure. The likelihood
  #' is then evaluated at each trial smoothness through
  #' [rSPDE::rSPDE.matern.loglike()]. The smoothness and range are only weakly
  #' identifiable from small samples, so estimates that end on a bound are
  #' common; check `at_bound`.
  #'
  #' If the likelihood cannot be evaluated at any parameter value the function
  #' stops with the underlying error message, instead of returning the starting
  #' values as if they were estimates.
  #'
  #' The returned fitted operator can be supplied directly to
  #' [predict_matern_field()].
  #'
  #' This function assumes a zero-mean stationary field. If a non-zero mean
  #' or spatial trend is required, the observation model and likelihood must
  #' be extended to include the corresponding mean structure.
  #'
  #' The optimization bounds are specified on the natural parameter scale
  #' but transformed internally to the logarithmic scale.
  #'
  #' @examples
  #' # Fixed smoothness `nu = 1`
  #' fit <- fit_matern_model(observations, mesh, nu = 1, m = 2)
  #'
  #' # Estimated smoothness (`nu` is ignored)
  #' fit <- fit_matern_model(observations, mesh, estimate_nu = TRUE)
  #' fit$estimates
  #' fit$at_bound
  #' }

  
  # Argument safety checks
  # ----------------------
  required_columns <- c("x", "y", "y_obs")
  
  if (!is.data.frame(observations) ||
      !all(required_columns %in% names(observations))) {
    stop(
      "`observations` must contain columns: ",
      paste(required_columns, collapse = ", "),
      call. = FALSE
    )
  }
  
  if (nrow(observations) < 2L ||
      any(!is.finite(as.matrix(observations[, required_columns])))) {
    stop("Observations must contain at least two finite observations.",
         call. = FALSE)
  }
  
  if (!is.logical(estimate_nu) || length(estimate_nu) != 1L ||
      is.na(estimate_nu)) {
    stop("`estimate_nu` must be TRUE or FALSE.", call. = FALSE)
  }
  
  if (!estimate_nu &&
      (length(nu) != 1L || !is.numeric(nu) || !is.finite(nu) || nu <= 0)) {
    stop("`nu` must be a positive finite number when `estimate_nu = FALSE`.",
         call. = FALSE)
  }
  
  if (length(m) != 1L || !is.finite(m) ||
      m < 1 || m != as.integer(m)) {
    stop("`m` must be a positive integer.", call. = FALSE)
  }
  
  if (!is.list(control)) {
    stop("`control` must be a list.", call. = FALSE)
  }
  
  # Other parameters
  d <- 2
  y <- observations$y_obs
  obs_locations <- as.matrix(observations[, c("x", "y")])
  
  data_sd <- sd(y)
  
  if (!is.finite(data_sd) || data_sd <= 0) {
    stop("The observed response must have positive variance.",
         call. = FALSE)
  }

  
  # Initial values and optimization bounds
  # --------------------------------------
  base_names <- c("sigma", "range", "sigma_e")
  parameter_names <- if (estimate_nu) c(base_names, "nu") else base_names
  
  domain_diameter <- sqrt(
    diff(range(obs_locations[, 1]))^2 +
      diff(range(obs_locations[, 2]))^2
  )
  
  if (!is.finite(domain_diameter) || domain_diameter <= 0) {
    stop("Observation locations must span a non-zero spatial distance.",
         call. = FALSE)
  }
  
  # Default start iterates if none others are supplied
  default_start <- list(
    sigma = data_sd,
    range = domain_diameter / 3,
    sigma_e = 0.2 * data_sd,
    nu = 0.8                       # alpha = 1.8: fractional, not an integer
  )
  
  # Default lower iterate bounds if none others are supplied
  default_lower <- c(
    sigma = data_sd * 1e-3,
    range = domain_diameter * 1e-3,
    sigma_e = data_sd * 1e-3,
    nu = 0.1
  )
  
  # Default upper iterate bounds if none others are supplied
  default_upper <- c(
    sigma = data_sd * 100,
    range = domain_diameter * 10,
    sigma_e = data_sd * 10,
    nu = 3
  )
  
  # More parameter safety checks
  if (is.null(start)) {
    start <- default_start
  }
  
  if (!is.list(start) || !all(base_names %in% names(start))) {
    stop("`start` must contain `sigma`, `range`, and `sigma_e`.",
         call. = FALSE)
  }
  
  if (estimate_nu && is.null(start[["nu"]])) {
    start[["nu"]] <- default_start[["nu"]]
  }
  
  start <- unlist(start[parameter_names])
  
  if (any(!is.finite(start)) || any(start <= 0)) {
    stop("All starting values must be positive and finite.",
         call. = FALSE)
  }
  
  if (is.null(lower)) {
    lower <- default_lower
  } else if (estimate_nu && !is.null(names(lower)) &&
             !"nu" %in% names(lower)) {
    lower <- c(lower, nu = default_lower[["nu"]])
  }
  
  if (is.null(upper)) {
    upper <- default_upper
  } else if (estimate_nu && !is.null(names(upper)) &&
             !"nu" %in% names(upper)) {
    upper <- c(upper, nu = default_upper[["nu"]])
  }
  
  if (is.null(names(lower)) || is.null(names(upper)) ||
      !all(parameter_names %in% names(lower)) ||
      !all(parameter_names %in% names(upper))) {
    stop("`lower` and `upper` must be named vectors containing ",
         paste0("`", parameter_names, "`", collapse = ", "), ".",
         call. = FALSE)
  }
  
  lower <- lower[parameter_names]
  upper <- upper[parameter_names]
  
  if (any(!is.finite(lower)) || any(!is.finite(upper)) ||
      any(lower <= 0) || any(upper <= lower) ||
      any(start < lower) || any(start > upper)) {
    stop("Invalid optimization bounds or starting values.",
         call. = FALSE)
  }
  
  if (estimate_nu) {
    alpha_start <- start[["nu"]] + d / 2
    if (abs(alpha_start - round(alpha_start)) < 1e-8) {
      stop("The starting `nu` makes alpha = nu + d/2 an integer; choose a ",
           "starting smoothness with a fractional alpha (for d = 2, not ",
           "1, 2, 3, ...).", call. = FALSE)
    }
  }
  
  
  # Construct observation matrix and initial rSPDE object
  # -----------------------------------------------------
  A <- fmesher::fm_basis(mesh, loc = obs_locations)
  
  nu_initial <- if (estimate_nu) unname(start["nu"]) else if (fix_nu_simple) 1 else nu
  
  operator <- rSPDE::matern.operators(
    mesh = mesh,
    nu = nu_initial,
    range = start["range"],
    sigma = start["sigma"],
    d = d,
    m = as.integer(m),
    parameterization = "matern",
    type = "covariance"
  )
  
  
  # Define negative marginal log-likelihood
  # ---------------------------------------
  last_error <- NULL
  
  negative_loglik <- function(log_parameters) {
    parameters <- exp(log_parameters)
    
    names(parameters) <- parameter_names
    
    # estimated nu or fixed true nu
    nu_value <- if (estimate_nu) unname(parameters["nu"]) else if (fix_nu_simple) 1 else nu
    
    loglik <- tryCatch(
      rSPDE::rSPDE.matern.loglike(
        object = operator,
        Y = y,
        A = A,
        sigma.e = parameters["sigma_e"],
        nu = nu_value,
        range = parameters["range"],
        sigma = parameters["sigma"]
      ),
      error = function(e) {
        last_error <<- conditionMessage(e)
        NA_real_
      }
    )
    
    if (length(loglik) != 1L || !is.finite(loglik)) {
      return(1e100)
    }
    
    return(-as.numeric(loglik))
  }
  
 
  # Maximize likelihood using L-BFGS-B
  # ----------------------------------
  optim_result <- stats::optim(
    par = log(start),
    fn = negative_loglik,
    method = "L-BFGS-B",
    lower = log(lower),
    upper = log(upper),
    control = control
  )
  
  # If the likelihood failed everywhere, optim returns the start untouched.
  if (!is.finite(optim_result$value) || optim_result$value >= 1e99) {
    stop(
      "The likelihood could not be evaluated at any parameter value.",
      if (!is.null(last_error)) paste0(" Last error: ", last_error) else "",
      call. = FALSE
    )
  }
  
  estimates <- exp(optim_result$par)
  names(estimates) <- parameter_names
  
  at_bound <- estimates <= lower * (1 + 1e-6) |
    estimates >= upper * (1 - 1e-6)
  names(at_bound) <- parameter_names
  

  # Update the operator with estimated parameters
  # ---------------------------------------------
  
  # estimated nu or fixed true nu
  nu_fitted <- if (estimate_nu) unname(estimates["nu"]) else if (fix_nu_simple) 1 else nu
  
  fitted_operator <- stats::update(
    operator,
    sigma = estimates["sigma"],
    range = estimates["range"],
    nu = nu_fitted
  )
  
  result <- list(
    operator = fitted_operator,
    estimates = estimates,
    nu = nu_fitted,
    estimate_nu = estimate_nu,
    logLik = -optim_result$value,
    optim = optim_result,
    at_bound = at_bound,
    A = A,
    y = y,
    observations = observations,
    mesh = mesh,
    m = as.integer(m)
  )
  
  class(result) <- "matern_fit"
  
  return(result)
}