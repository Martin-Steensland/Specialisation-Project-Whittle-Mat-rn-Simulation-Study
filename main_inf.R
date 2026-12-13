# Source project functions
source("R/fit.R")
source("R/predict.R")
source("R/score.R")
source("experiments/run_inference.R")


# Mesh used in simulated datasets
mesh <- readRDS("results/mesh.rds")
print(mesh)

# Different amounted of nested observations taken from simulations
n_values <- c(30, 90, 270)

# Compute model fitting, parameter estimates, grid predictions, and error scores
inference_status <- run_inference(
  simulation_dir = "results/simulations",  # takes simulation files from 'simulations'-folder
  output_dir = "results/inference_w_nu",   # creates a folder 'inference_w_nu' and computes data files 'inference_0001.rds', ...
  n_values = n_values,
  mesh = mesh,
  fit_function = fit_matern_model,         # MLE
  predict_function = predict_matern_field, # Kriging
  fit_args = list(estimate_nu = TRUE),     # TRUE = estimating smoothness as well
  overwrite = FALSE,
  simulation_ids = c(1:450)                # 450 files from the default simulation design
)

# Compute model fitting, parameter estimates, grid predictions, and error scores
inference_status <- run_inference(
  simulation_dir = "results/simulations",  # takes simulation files from 'simulations'-folder
  output_dir = "results/inference_wo_nu",  # creates a folder 'inference_wo_nu' and computes data files 'inference_0001.rds', ...
  n_values = n_values,
  mesh = mesh,
  fit_function = fit_matern_model,         # MLE
  predict_function = predict_matern_field, # Kriging
  fit_args = list(estimate_nu = FALSE),    # FALSE = drop estimating smoothness and use nu = 1
  overwrite = FALSE,
  simulation_ids = c(1:450)                # 450 files from the default simulation design
)