
rmse <- function(truth, estimate) {
  #' Calculate the Root Mean Squared Error
  #'
  #' Calculates the root mean squared error (RMSE) between true values and
  #' corresponding predicted values.
  #'
  #' The RMSE measures the average magnitude of prediction errors, with
  #' larger errors receiving a greater penalty due to squaring:
  #'
  #' \deqn{
  #' \operatorname{RMSE}
  #' =
  #' \sqrt{\frac{1}{n}\sum_{i=1}^{n}
  #' (\hat{y}_i-y_i)^2}.
  #' }
  #'
  #' Smaller RMSE values indicate more accurate predictions. The metric is
  #' expressed in the same units as the original variable.
  #'
  #' @param truth Numeric vector containing the true values.
  #' @param estimate Numeric vector containing the corresponding predicted
  #'   values. Must have the same length as `truth`.
  #'
  #' @return A single numeric value representing the RMSE.
  #'
  #' @examples
  #' truth <- c(1, 2, 3, 4, 5)
  #' estimate <- c(1.2, 1.8, 3.1, 3.7, 5.2)
  #'
  #' rmse(truth, estimate)
  
  # Argument safety checks
  stopifnot(
    is.numeric(truth),
    is.numeric(estimate),
    length(truth) > 0,
    length(truth) == length(estimate),
    all(is.finite(truth)),
    all(is.finite(estimate))
  )
  
  # Calculate RMSE
  score <- sqrt(mean((estimate - truth)^2))
  
  return(score)
}


crps <- function(truth, samples) {
  #' Calculate the Continuous Ranked Probability Score
  #'
  #' Calculates the empirical continuous ranked probability score (CRPS)
  #' for predictive distributions represented by Monte Carlo samples.
  #'
  #' The CRPS evaluates the quality of a predictive distribution by
  #' considering both its calibration and concentration around the true
  #' value. It is a strictly proper scoring rule, meaning that in
  #' expectation it favours the true predictive distribution.
  #'
  #' Given predictive samples X_1, ..., X_M and a true value y, the empirical
  #' CRPS is calculated as
  #'
  #' \deqn{
  #' \operatorname{CRPS}(F,y)
  #' =
  #' \frac{1}{M}\sum_{m=1}^{M}|X_m-y|
  #' -
  #' \frac{1}{2M^2}
  #' \sum_{m=1}^{M}\sum_{n=1}^{M}|X_m-X_n|.
  #' }
  #'
  #' The calculation uses an equivalent expression based on sorted samples,
  #' avoiding the construction of an M by M matrix of pairwise differences.
  #'
  #' When evaluating a spatial field, the function calculates the CRPS
  #' independently at each location. The returned vector can subsequently
  #' be averaged to obtain an overall spatial CRPS.
  #'
  #' @param truth Numeric vector containing the true values at the
  #'   evaluation locations.
  #' @param samples Numeric matrix of predictive samples. Each row
  #'   corresponds to one evaluation location, and each column corresponds
  #'   to one Monte Carlo sample from its predictive distribution.
  #'   Thus, the number of rows must equal `length(truth)`.
  #'
  #' @return A numeric vector containing one CRPS value per evaluation
  #'   location. Smaller values indicate better predictive distributions.
  #'
  #' @examples
  #' set.seed(1)
  #'
  #' # Simulate true values at five spatial locations
  #' truth <- rnorm(5)
  #'
  #' # Generate 1000 predictive samples per location
  #' samples <- matrix(
  #'   rnorm(5 * 1000, mean = rep(truth, each = 1000), sd = 0.5),
  #'   nrow = 5,
  #'   ncol = 1000,
  #'   byrow = TRUE
  #' )
  #'
  #' # Calculate CRPS at each location
  #' scores <- crps(truth, samples)
  #'
  #' # Calculate the mean spatial CRPS
  #' mean(scores)
  
  # Argument safety checks
  stopifnot(
    is.numeric(truth),
    is.matrix(samples),
    is.numeric(samples),
    length(truth) > 0,
    nrow(samples) == length(truth),
    ncol(samples) >= 1,
    all(is.finite(truth)),
    all(is.finite(samples))
  )
  
  
  n_samples <- ncol(samples)
  
  # Calculate CRPS independently at each evaluation location
  scores <- vapply(seq_along(truth), function(i) {
    
    # Predictive samples at the current location
    x <- sort(samples[i, ])
    
    # First term: mean absolute difference from the true value
    term_1 <- mean(abs(x - truth[i]))
    
    # Second term: half the mean pairwise absolute difference
    # This expression avoids explicitly calculating all sample pairs
    coefficients <- 2 * seq_len(n_samples) - n_samples - 1
    
    term_2 <- sum(coefficients * x) / n_samples^2
    
    # Empirical CRPS
    term_1 - term_2
    
  }, numeric(1))
  
  return(scores)
}