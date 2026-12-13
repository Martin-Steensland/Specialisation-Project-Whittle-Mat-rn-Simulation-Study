
create_simulation_design <- function(n_values, noise_variances, nu_values, n_replicates = 50) {
  #' Create a factorial simulation design
  #'
  #' Constructs a full factorial simulation design from specified levels of
  #' observation count, measurement-noise variance, and Matérn smoothness.
  #' Every combination of factor levels is expanded into the requested number
  #' of independent simulation replicates.
  #'
  #' The resulting data frame contains one row per simulation dataset. A unique
  #' `simulation_id` is assigned to every row, making it possible to identify,
  #' reproduce, save, and retrieve individual simulations.
  #'
  #' @param n_values Numeric vector containing the levels of the number of
  #'   observations to investigate.
  #' @param noise_variances Numeric vector containing the levels of the
  #'   measurement-noise variance, \eqn{\sigma_N^2}. Values must be non-negative.
  #' @param nu_values Numeric vector containing the levels of the Matérn
  #'   smoothness parameter, \eqn{\nu}. Values must be positive.
  #' @param n_replicates Positive integer specifying the number of independent
  #'   replicates for each unique combination of factor levels. Defaults to 50.
  #'
  #' @return A data frame with columns:
  #' \describe{
  #'   \item{n_obs}{Number of observation locations.}
  #'   \item{sigma_N2}{Measurement-noise variance.}
  #'   \item{nu}{Matérn smoothness parameter.}
  #'   \item{replicate}{Replicate number within each factor combination.}
  #'   \item{simulation_id}{Unique integer identifying the simulation dataset.}
  #' }
  #'
  #' @details
  #' The number of rows in the returned design is
  #' \deqn{
  #'   N_{\mathrm{sim}} =
  #'   n_{\mathrm{replicates}}
  #'   \times |n_{\mathrm{values}}|
  #'   \times |\mathrm{noise\_variances}|
  #'   \times |\nu_{\mathrm{values}}|.
  #' }
  #'
  #' This function only defines the experimental design; it does not generate
  #' locations, simulate fields, or perform inference.
  #'
  #' @examples
  #' design <- create_simulation_design(
  #'   n_values = c(100, 300, 600),
  #'   noise_variances = c(0.01, 0.1, 0.5),
  #'   nu_values = c(0.5, 1, 1.5),
  #'   n_replicates = 50
  #' )
  #'
  #' nrow(design) # 1350 simulation datasets

  n_values <- sort(n_values, decreasing = TRUE)
  
  design <- expand.grid(
    n_obs = n_values[1],
    sigma_N2 = noise_variances,
    nu = nu_values,
    replicate = seq_len(as.integer(n_replicates)),
    KEEP.OUT.ATTRS = FALSE
  )
  
  design$simulation_id <- seq_len(nrow(design))
  return(design)
}