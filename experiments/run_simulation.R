run_simulation <- function(
    design,
    mesh,
    prediction_locations,
    output_dir = "results/simulations",
    rho = 0.4,
    sigma = 1,
    d = 2,
    m = 2,
    domain = c(0, 1),
    seed = 1,
    overwrite = FALSE,
    stop_on_error = TRUE
) {

  #' Run and save a factorial spatial simulation study
  #'
  #' Generates the latent Matérn fields and noisy observations specified by a
  #' simulation design. Each row of the design produces one simulation dataset.
  #' The generated datasets are saved individually as RDS files, allowing the
  #' experiment to be interrupted and resumed without regenerating completed
  #' simulations.
  #'
  #' Each simulation receives a reproducible random seed derived from its
  #' `simulation_id`. Consequently, a simulation can be reproduced independently
  #' of the order in which the design rows are processed.
  #'
  #' @param design Data frame returned by [create_simulation_design()], containing
  #'   `simulation_id`, `n_obs`, `sigma_N2`, and `nu`.
  #' @param mesh Finite-element mesh used to construct and simulate the latent
  #'   Matérn fields.
  #' @param prediction_locations Numeric matrix or data frame with two columns
  #'   containing the spatial coordinates at which the true latent field should
  #'   be evaluated. The same locations should be used throughout the study.
  #' @param output_dir Directory in which individual simulation datasets will be
  #'   saved. Created if it does not already exist.
  #' @param rho True Matérn range parameter. Defaults to 0.4.
  #' @param sigma True marginal standard deviation of the latent field.
  #'   Defaults to 1.
  #' @param d Spatial dimension. Defaults to 2.
  #' @param m Approximation parameter passed to
  #'   [rspde::matern.operators()]. Defaults to 2.
  #' @param domain Numeric vector of length two defining the interval from which
  #'   observation coordinates are sampled. Defaults to `c(0, 1)`.
  #' @param seed Base random seed. The seed for simulation ID `i` is
  #'   `seed + i - 1`. Defaults to 1.
  #' @param overwrite Logical; if `FALSE`, existing simulation files are skipped.
  #'   If `TRUE`, existing files are regenerated. Defaults to `FALSE`.
  #' @param stop_on_error Logical; if `TRUE`, stop when a simulation fails.
  #'   Otherwise, record the failure and continue. Defaults to `TRUE`.
  #'
  #' @return A data frame summarising the execution status of each simulation,
  #'   with columns `simulation_id`, `file`, `status`, and `message`.
  #'
  #' @details
  #' For each design row, the function:
  #' \enumerate{
  #'   \item Generates the specified number of uniformly distributed observation
  #'     locations.
  #'   \item Simulates a latent fractional-order Matérn field using
  #'     \eqn{\alpha = \nu + d/2}.
  #'   \item Evaluates the latent field at the observation locations.
  #'   \item Adds independent Gaussian measurement noise with variance
  #'     \eqn{\sigma_N^2}.
  #'   \item Evaluates the true latent field at `prediction_locations`.
  #'   \item Saves the observations, true field, locations, and simulation
  #'     parameters in an individual RDS file.
  #' }
  #'
  #' The saved object contains `metadata`, `observations`, `prediction_locations`,
  #' `true_field`, and `true_coefficients`. The true field values are evaluated
  #' on the prediction grid and should be used as the reference when evaluating
  #' predictions.
  #'
  #' This function does not fit any statistical models.
  #'
  #' @examples
  #' design <- create_simulation_design(
  #'   n_values = c(100, 300, 600),
  #'   noise_variances = c(0.01, 0.1, 0.5),
  #'   nu_values = c(0.5, 1, 1.5),
  #'   n_replicates = 50
  #' )
  #'
  #' prediction_locations <- expand.grid(
  #'   x = seq(0, 1, length.out = 100),
  #'   y = seq(0, 1, length.out = 100)
  #' )
  #'
  #' status <- run_simulation(
  #'   design = design,
  #'   mesh = mesh,
  #'   prediction_locations = prediction_locations,
  #'   output_dir = "results/simulations"
  #' )

  required_columns <- c("simulation_id", "n_obs", "sigma_N2", "nu")
  
  if (!is.data.frame(design) ||
      !all(required_columns %in% names(design))) {
    stop(
      "`design` must contain: ",
      paste(required_columns, collapse = ", "),
      call. = FALSE
    )
  }
  
  if (anyDuplicated(design$simulation_id) ||
      anyNA(design$simulation_id) ||
      any(design$simulation_id < 1) ||
      any(design$simulation_id != as.integer(design$simulation_id))) {
    stop("`simulation_id` must contain unique positive integers.",
         call. = FALSE)
  }
  
  if (!is.numeric(prediction_locations) &&
      !is.data.frame(prediction_locations)) {
    stop("`prediction_locations` must be a numeric matrix or data frame.",
         call. = FALSE)
  }
  
  prediction_locations <- as.matrix(prediction_locations)
  
  if (ncol(prediction_locations) != 2L ||
      nrow(prediction_locations) < 1L ||
      !is.numeric(prediction_locations) ||
      any(!is.finite(prediction_locations))) {
    stop("`prediction_locations` must have two finite numeric columns.",
         call. = FALSE)
  }
  
  if (length(domain) != 2L || any(!is.finite(domain)) ||
      domain[1] >= domain[2]) {
    stop("`domain` must be a finite increasing interval.",
         call. = FALSE)
  }
  
  if (length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed != as.integer(seed)) {
    stop("`seed` must be a non-negative integer.", call. = FALSE)
  }
  
  if (length(rho) != 1L || !is.finite(rho) || rho <= 0 ||
      length(sigma) != 1L || !is.finite(sigma) || sigma <= 0 ||
      length(d) != 1L || !is.finite(d) || d <= 0 ||
      length(m) != 1L || !is.finite(m) || m <= 0) {
    stop("`rho`, `sigma`, `d`, and `m` must be positive finite values.",
         call. = FALSE)
  }
  
  if (any(!is.finite(design$n_obs)) ||
      any(design$n_obs < 1) ||
      any(design$n_obs != as.integer(design$n_obs)) ||
      any(!is.finite(design$sigma_N2)) ||
      any(design$sigma_N2 < 0) ||
      any(!is.finite(design$nu)) ||
      any(design$nu <= 0)) {
    stop("Invalid values found in the simulation design.", call. = FALSE)
  }
  
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Save the design used to generate the datasets.
  utils::write.csv(
    design,
    file = file.path(output_dir, "simulation_design.csv"),
    row.names = FALSE
  )
  
  status <- vector("list", nrow(design))
  
  for (i in seq_len(nrow(design))) {
    current <- design[i, ]
    id <- current$simulation_id
    filename <- sprintf("simulation_%05d.rds", id)
    filepath <- file.path(output_dir, filename)
    
    if (file.exists(filepath) && !overwrite) {
      status[[i]] <- data.frame(
        simulation_id = id,
        file = filename,
        status = "skipped",
        message = "File already exists"
      )
      next
    }
    
    result <- tryCatch({
      # Reproducible seed for this simulation ID.
      set.seed(as.integer(seed + id - 1L))
      
      locations <- generate_locations(
        n_obs = current$n_obs,
        domain = domain
      )
      
      latent <- simulate_field(
        mesh = mesh,
        alpha = current$nu + d / 2,
        d = d,
        sigma = sigma,
        rho = rho,
        m = m
      )
      
      observations <- simulate_observations(
        mesh = mesh,
        locations = locations,
        result = latent,
        sigma_epsilon = sqrt(current$sigma_N2)
      )
      
      A_prediction <- fmesher::fm_basis(
        mesh,
        loc = prediction_locations
      )
      
      true_field <- as.numeric(A_prediction %*% latent$field)
      
      # Avoid storing the operator object in every simulation file.
      latent$operator <- NULL
      
      simulation <- list(
        metadata = list(
          simulation_id = id,
          replicate = if ("replicate" %in% names(current)) {
            current$replicate
          } else {
            NA_integer_
          },
          n_obs = current$n_obs,
          sigma_N2 = current$sigma_N2,
          nu = current$nu,
          alpha = current$nu + d / 2,
          rho = rho,
          sigma = sigma,
          d = d,
          m = m,
          seed = as.integer(seed + id - 1L),
          mesh=mesh
        ),
        observations = observations,
        prediction_locations = prediction_locations,
        true_field = true_field,
        true_coefficients = latent$field
      )
      
      saveRDS(simulation, filepath)
      
      cat(sprintf("[sim %d/%d] saved %s | n_obs=%g, sigma_e=%.3g, nu=%g\n", 
                  i, 
                  nrow(design), 
                  filename, 
                  current$n_obs, 
                  sqrt(current$sigma_N2), 
                  current$nu))
      
      data.frame(
        simulation_id = id,
        file = filename,
        status = "completed",
        message = NA_character_
      )
    }, error = function(e) {
      data.frame(
        simulation_id = id,
        file = filename,
        status = "failed",
        message = conditionMessage(e)
      )
    })
    
    status[[i]] <- result
    
    if (result$status == "failed" && stop_on_error) {
      stop(
        sprintf(
          "Simulation %s failed: %s",
          id, result$message
        ),
        call. = FALSE
      )
    }
  }
  
  status <- do.call(rbind, status)
  utils::write.csv(
    status,
    file = file.path(output_dir, "simulation_status.csv"),
    row.names = FALSE
  )
  
  return(status)
}