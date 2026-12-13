# Source project functions
source("R/mesh.R")
source("R/simulate.R")
source("R/plot_grf.R")
source("experiments/design.R")
source("experiments/run_simulation.R")


# Different amounted of nested observations taken from simulations
n_values <- c(30, 90, 270)

# Define experimental level design
design <- create_simulation_design(
  n_values = max(n_values),
  noise_variances = c(0.05, 0.25, 1.0),
  nu_values = c(0.667, 1, 1.333),
  n_replicates = 50
)

# Mesh generation
set.seed(1)

domain_vert <- cbind(c(0, 1, 1, 0), c(0, 0, 1, 1)) # vertices corresponding to unit square

rho = 0.4 # practical range

mesh <- generate_2d_mesh(
  loc.domain = domain_vert, 
  max.edge = c(rho / 10, rho / 2), # max.edge <= rho / 5, max.edge = (0.04, 0.2)
  cutoff = rho/50,                 # cutoff = max.edge / 5 = 0.008 
  offset = c(rho, 0.2)             # offset = (rho, 0.2) = (0.4, 0.2)
)

# Storing mesh for future use
# dir.create("results", showWarnings = FALSE)
# saveRDS(mesh, file = file.path("results", "mesh.rds"))


# Simulating and plotting a single Matérn field realisation
# result <- simulate_field(mesh = mesh, alpha = 2, d = 2, sigma = 1, rho = 0.4, m = 2)
# plot(plot_latent_field_2d_heatmap(n_grid = 1000, mesh = mesh, result = result, domain = c(0, 1), title = "1", file = "matern_true_latent_field_2d.png"))
# plot(plot_latent_field_3d_surface(n_grid = 1000, mesh = mesh, result = result, domain = c(0, 1), title = "2", file = "matern_true_latent_field_3d.png"))

# Generate common prediction grid
prediction_locations <- expand.grid(
  x = seq(0, 1, length.out = 100),
  y = seq(0, 1, length.out = 100)
)

# Run field simulations and extract observations (with noise), 
# creates a 'simulations' folder with simulation data files 'simulation_0001.rds', ...
simulation_status <- run_simulation(
  design = design,
  mesh = mesh,
  prediction_locations = prediction_locations,
  overwrite = TRUE
)