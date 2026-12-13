
sample_matern_latent <- function(op, A, Aprd, Y, sigma.e, n_samples) {
  #' Generate conditional samples of a latent Matérn field
  #'
  #' Generates samples from the conditional distribution of a latent Gaussian
  #' Matérn field at specified prediction locations, given observed data and
  #' fixed model parameters. The conditional distribution is constructed using
  #' the posterior precision matrix of the latent field.
  #'
  #' For integer values of the SPDE parameter \eqn{\alpha}, the original
  #' observation and prediction matrices are used directly. For non-integer
  #' values, the matrices are expanded to account for the augmented latent
  #' representation used by the fractional-order SPDE approximation.
  #'
  #' @param op SPDE operator object containing the precision matrix Q and
  #'   the parameters nu, d, and m.
  #' @param A Observation matrix mapping the latent field to the observation
  #'   locations.
  #' @param Aprd Prediction matrix mapping the latent field to the prediction
  #'   locations.
  #' @param Y Numeric vector of observed values.
  #' @param sigma.e Positive numeric value specifying the standard deviation
  #'   of the independent Gaussian observation noise.
  #' @param n_samples Positive integer specifying the number of conditional
  #'   samples to generate.
  #'
  #' @return A numeric matrix containing conditional samples of the latent
  #'   field, with prediction locations in rows and samples in columns.
  #'
  #' @details
  #' Let \eqn{\mathbf{w}} denote the latent Gaussian field and
  #' \eqn{\mathbf{Y}} the observations. Assuming independent Gaussian
  #' observation errors with variance \eqn{\sigma_e^2}, the conditional
  #' distribution of the latent field is Gaussian:
  #' \deqn{
  #'   \mathbf{w} \mid \mathbf{Y}
  #'   \sim
  #'   N\left(
  #'     \mathbf{Q}_p^{-1}\mathbf{A}^\top
  #'     \mathbf{Q}_e\mathbf{Y},
  #'     \mathbf{Q}_p^{-1}
  #'   \right),
  #' }
  #' where
  #' \deqn{
  #'   \mathbf{Q}_p
  #'   =
  #'   \mathbf{Q}
  #'   + \mathbf{A}^\top\mathbf{Q}_e\mathbf{A},
  #'   \qquad
  #'   \mathbf{Q}_e = \sigma_e^{-2}\mathbf{I}.
  #' }
  #'
  #' Conditional samples are generated using the Cholesky factorization of
  #' the posterior precision matrix and subsequently mapped to the prediction
  #' locations using `Aprd`.
  #'
  #' The SPDE parameter is defined as
  #' \eqn{\alpha = \nu + d/2}. When \eqn{\alpha} is an integer, the original
  #' latent representation is used. Otherwise, the observation and prediction
  #' matrices are expanded according to the fractional-order approximation,
  #' with \eqn{k = m+1}.
  #'
  #' The function conditions on the supplied SPDE operator and observation
  #' noise standard deviation. It does not account for uncertainty in the
  #' estimated covariance parameters.
  #'
  #' Unlike [predict_matern_field()], this function generates conditional
  #' samples only and does not calculate prediction summaries or conditional
  #' variances.

  Q     <- op$Q
  n_obs <- nrow(A)
  n_mesh <- ncol(A)
  alpha <- op$nu + op$d / 2
  integer_alpha <- is.finite(alpha) && alpha == round(alpha)
  
  if (integer_alpha) {
    Abar     <- A
    Aprd_bar <- Aprd
    k <- 1L
  } else {
    k <- as.integer(op$m + 1)
    Abar     <- kronecker(matrix(1, 1, k), A)
    Aprd_bar <- kronecker(matrix(1, 1, k), Aprd)
  }
  
  if (nrow(Q) != n_mesh * k) {
    stop("Precision matrix has ", nrow(Q), " rows, but the ",
         if (integer_alpha) "integer-alpha" else "fractional-alpha",
         " case expects ", n_mesh * k, " (alpha = ", alpha, ", m = ", op$m, ").")
  }
  
  Qe <- Matrix::Diagonal(n_obs) / sigma.e^2
  Qp <- Matrix::forceSymmetric(Matrix::crossprod(Abar, Qe %*% Abar) + Q)
  mu <- Matrix::solve(Qp, Matrix::crossprod(Abar, Qe %*% as.matrix(Y)))
  
  R <- Matrix::chol(Qp)
  Z <- matrix(rnorm(nrow(Qp) * n_samples), ncol = n_samples)
  X <- as.matrix(Matrix::solve(R, Z)) +
    as.matrix(mu) %*% matrix(1, 1, n_samples)
  
  return(as.matrix(Aprd_bar %*% X))
}



predict_matern_field <- function(
    model,
    locations,
    compute_variances = TRUE,
    posterior_samples = TRUE,
    n_samples = 500
) {
  #' Predict a latent Matérn field using kriging
  #'
  #' Computes conditional predictions of a latent Gaussian Matérn field at
  #' specified spatial locations using a fitted model returned by
  #' [fit_matern_model()].
  #'
  #' Predictions are obtained using the kriging method implemented in the
  #' `rSPDE` package. The fitted covariance parameters are treated as fixed
  #' at their maximum likelihood estimates.
  #'
  #' @param model Fitted model object returned by [fit_matern_model()].
  #' @param locations Numeric matrix or data frame with two columns containing
  #'   the spatial coordinates at which predictions are required. The columns
  #'   should correspond to the x- and y-coordinates, respectively.
  #' @param compute_variances Logical; if `TRUE`, compute the conditional
  #'   kriging variances at the prediction locations. Defaults to `TRUE`.
  #' @param posterior_samples Logical; if `TRUE`, generate conditional samples
  #'   of the latent field. Defaults to `TRUE`.
  #' @param n_samples Positive integer specifying the number of conditional
  #'   samples to generate. Defaults to 500.
  #'
  #' @return A list containing:
  #' \describe{
  #'   \item{summary}{Data frame containing `x`, `y`, `mean`, `variance`,
  #'     and `sd` at each prediction location. Variance and standard deviation
  #'     are `NA` if `compute_variances = FALSE`.}
  #'   \item{samples}{Matrix of conditional latent-field samples, with
  #'     prediction locations in rows and samples in columns. `NULL` if
  #'     `posterior_samples = FALSE`.}
  #'   \item{raw}{The original prediction object returned by `rSPDE`.}
  #' }
  #'
  #' @details
  #' Let \eqn{\widehat{\theta}} denote the maximum likelihood estimates
  #' obtained during fitting. The predictions are conditional on these
  #' estimated parameters:
  #' \deqn{
  #'   \widehat{u}(\mathbf{s})
  #'   = E[u(\mathbf{s}) \mid \mathbf{Y};
  #'       \widehat{\theta}].
  #' }
  #'
  #' The conditional variances and samples describe uncertainty in the latent
  #' field given the observations and fitted parameters. They do not include
  #' additional uncertainty due to estimating the covariance parameters.
  #'
  #' When conditional samples are generated, they can be used to calculate
  #' the continuous ranked probability score (CRPS) using [crps()].
  #'
  #' The function predicts the latent field only, not future noisy
  #' observations.
  #'
  #' @examples
  #' prediction <- predict_matern_field(
  #'   model = fit,
  #'   locations = prediction_locations,
  #'   compute_variances = TRUE,
  #'   posterior_samples = TRUE,
  #'   n_samples = 1000
  #' )
  #'
  #' head(prediction$summary)
  #' dim(prediction$samples)

  # Validate inputs
  # ---------------
  if (!inherits(model, "matern_fit")) {
    stop("`model` must be an object returned by `fit_matern_model()`.",
         call. = FALSE)
  }
  
  if (!is.logical(compute_variances) ||
      length(compute_variances) != 1L ||
      is.na(compute_variances)) {
    stop("`compute_variances` must be TRUE or FALSE.", call. = FALSE)
  }
  
  if (!is.logical(posterior_samples) ||
      length(posterior_samples) != 1L ||
      is.na(posterior_samples)) {
    stop("`posterior_samples` must be TRUE or FALSE.", call. = FALSE)
  }
  
  if (length(n_samples) != 1L ||
      !is.numeric(n_samples) ||
      !is.finite(n_samples) ||
      n_samples < 1 ||
      n_samples != as.integer(n_samples)) {
    stop("`n_samples` must be a positive integer.", call. = FALSE)
  }
  
  if (!is.numeric(locations) && !is.data.frame(locations)) {
    stop("`locations` must be a numeric matrix or data frame.",
         call. = FALSE)
  }
  
  locations <- as.matrix(locations)
  
  if (ncol(locations) != 2L ||
      nrow(locations) < 1L ||
      !is.numeric(locations) ||
      any(!is.finite(locations))) {
    stop("`locations` must contain two finite numeric columns.",
         call. = FALSE)
  }
  
  # Construct prediction matrix
  # ---------------------------
  A_prediction <- fmesher::fm_basis(
    model$mesh,
    loc = locations
  )
  
  # Compute kriging predictions
  # ---------------------------
  prediction <- rSPDE:::predict.CBrSPDEobj(
    object = model$operator,
    A = model$A,
    Aprd = A_prediction,
    Y = as.numeric(model$y),
    sigma.e = unname(model$estimates["sigma_e"]),
    compute.variances = compute_variances,
    n_samples = as.integer(n_samples),
    only_latent = TRUE
  )

  
  # Extract prediction summaries
  # ----------------------------
  predicted_mean <- as.numeric(prediction$mean)
  
  if (length(predicted_mean) != nrow(locations) ||
      any(!is.finite(predicted_mean))) {
    stop("The prediction method returned invalid predicted means.",
         call. = FALSE)
  }
  
  if (compute_variances) {
    predicted_variance <- as.numeric(prediction$variance)
    
    if (length(predicted_variance) != nrow(locations) ||
        any(!is.finite(predicted_variance)) ||
        any(predicted_variance < -1e-10)) {
      stop("The prediction method returned invalid variances.",
           call. = FALSE)
    }
    
    # Protect against tiny negative values caused by numerical rounding.
    predicted_variance <- pmax(predicted_variance, 0)
    
    predicted_sd <- sqrt(predicted_variance)
  } else {
    predicted_variance <- rep(NA_real_, nrow(locations))
    predicted_sd <- rep(NA_real_, nrow(locations))
  }
  
  prediction_summary <- data.frame(
    x = locations[, 1],
    y = locations[, 2],
    mean = predicted_mean,
    variance = predicted_variance,
    sd = predicted_sd
  )
  
  # Extract conditional samples, if requested
  # -----------------------------------------
  
  samples <- NULL
  
  if (posterior_samples) {
    samples <- sample_matern_latent(
                  model$operator, 
                  model$A, A_prediction,
                  as.numeric(model$y), 
                  unname(model$estimates["sigma_e"]), 
                  n_samples
                  )

    if (!is.numeric(samples) ||
        nrow(samples) != nrow(locations) ||
        ncol(samples) != as.integer(n_samples) ||
        any(!is.finite(samples))) {
      stop("The prediction method returned invalid conditional samples.",
           call. = FALSE)
    }
  }
  
  prediction_summary$samples <- samples
  
  return(prediction_summary)
}