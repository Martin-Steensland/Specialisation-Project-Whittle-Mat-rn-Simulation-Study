# Simulation Study of Two-Dimensional Matérn Fields

## Overview

This repository contains the implementation of a simulation study investigating frequentist inference and prediction for two-dimensional Gaussian Matérn random fields constructed through fractional stochastic partial differential equations (SPDEs). The main objective is to investigate how the number of observations, measurement noise, and field smoothness affect parameter estimation and spatial prediction. Particular attention is given to the performance of fractional-order SPDE approximations, including both integer and non-integer values of the SPDE parameter. The study uses the `rSPDE` and `fmesher` R packages to construct Matérn models, generate latent fields, perform maximum likelihood estimation, and obtain conditional predictions.

## Mathematical framework

The simulated fields are defined through the Whittle–Matérn SPDE

\[
(\kappa^2-\Delta)^{\alpha/2}(\tau u(\mathbf{s}))
=
\mathcal{W}(\mathbf{s}),
\qquad \mathbf{s}\in D\subset\mathbb{R}^2,
\]

where:

- \(u(\mathbf{s})\) is the latent Gaussian random field.
- \(\mathcal{W}(\mathbf{s})\) is Gaussian white noise.
- \(\kappa>0\) controls the spatial range.
- \(\tau>0\) controls the marginal variance.
- \(\alpha>1\) determines the smoothness of the field.

The corresponding Matérn smoothness parameter is

\[
\nu=\alpha-\frac{d}{2}=\alpha-1,
\]

since the study considers two-dimensional fields (\(d=2\)).

The simulations are performed on the unit square,

\[
D=[0,1]^2.
\]

Observation locations are sampled independently from a uniform distribution over the domain. The latent field is generated on a sufficiently fine finite element mesh, providing a numerical approximation to the underlying continuous Gaussian random field. The observation model is

\[
y_i=u(\mathbf{s}_i)+\varepsilon_i,
\qquad
\varepsilon_i\overset{\text{iid}}{\sim}
N(0,\sigma_\varepsilon^2).
\]

## Simulation design

The experimental design investigates three factors:

1. Number of observations.
2. Measurement noise variance.
3. Matérn smoothness.

The study uses the following design:

| Factor | Experimental levels |
|---|---|
| Number of observations | 30, 90, 270 |
| Smoothness \(\alpha\) | 2/3, 1, 4/3 |
| Noise variance \(\sigma_\varepsilon^2\) | 0.05, 0.11, 0.25 |
| Replicates | 50 per combination |

The smoothness levels include both integer and fractional values of \(\alpha\). The marginal variance and range parameters of the underlying latent field are held fixed, \(\rho = 0.4, \sigma_u^2 = 1\) across the experimental design. The study was performed two times, once where \(\nu\) was estimated along with the other hyper parameters, and another where the simple \(\nu = 1\) was used. This way it could be tested whether estimating \(\nu\) (though much more computationally expensive) is worth it, or if the simple efficient case gave satisfactory results instead.

### Nested observation design

For each combination of smoothness and measurement noise, 50 independent latent fields are generated. For each realization, a set of 600 observation locations is sampled. The smaller observation sets are obtained as subsets of the same locations:

\[
\mathcal{S}_{30}
\subset
\mathcal{S}_{90}
\subset
\mathcal{S}_{270}.
\]

This nested design ensures that comparisons between different observation counts are based on the same underlying latent field and observation locations. Consequently, the complete simulation study consists of

\[
3\times 3\times 50=450
\]

independent latent-field realizations, and

\[
450\times 3=1350
\]

model-fitting experiments. With the two experiments that yields 2700 inference computations (still 1350 realisations only, since both studies could use the same observations).

## Simulation workflow

The simulation study is divided into the following stages.

### 1. Mesh construction

A finite element mesh is constructed over the spatial domain using `fmesher`. The mesh is used for generating the latent fields and constructing the SPDE approximations required for inference. The simulation separates the numerical resolutions used for:

- Generating the underlying latent field.
- Constructing the inference model.
- Evaluating spatial predictions.

### 2. Latent-field generation

For each simulation replicate, a latent Matérn field is generated using the specified covariance parameters and smoothness. The resulting field is evaluated at the observation locations, and independent Gaussian measurement noise is added to obtain the observations. The true latent field and its corresponding noisy observations are retained for subsequent inference and evaluation.

### 3. Parameter estimation

The observed data are used to fit a Matérn model through maximum likelihood estimation. The log-likelihood is constructed using the fractional SPDE approximation implemented in `rSPDE` using the conditional distribution on the observations. The resulting estimates are used for subsequent conditional prediction (Kriging).

### 4. Spatial prediction

Conditional predictions of the latent field are obtained at a fixed set of \(100 \times 100 = 10\,000\) equidistant prediction locations. Predictions are calculated using kriging, conditional on the fitted covariance parameters. In particular, the posterior predictive distribution of the latent field is used to obtain:

- Predicted means.
- Conditional variances.
- Conditional standard deviations.
- Conditional samples of the latent field.

The conditional samples can also be used to evaluate the uncertainty associated with spatial predictions.

### 5. Evaluation

The simulation results are evaluated from two main perspectives.

**Parameter estimation**

The estimated parameters are compared with their corresponding true values. This includes examining the estimation accuracy and variability across simulation replicates.

**Spatial prediction**

The predicted latent fields are compared with the true latent fields at the fixed prediction locations. The predictive performance is assessed using:

- Root Mean Squared Error (RMSE).
- Continuous Ranked Probability Score (CRPS).

RMSE evaluates the accuracy of the predicted conditional means, while CRPS evaluates the predictive distributions and accounts for both predictive accuracy and uncertainty.

## Repository structure

The main implementation is organized into separate R scripts according to their functionality.

```text
.
├── main_sim.R
├── main_inf.R
├── main_res.R
│
├── R/
│   ├── mesh.R
│   ├── simulate.R
│   ├── fit.R
│   ├── predict.R
│   ├── score.R
│   ├── plot_grf.R
│   ├── plot_inf
│  
├── experiments/  
│   ├── design.R
│   ├── run_simulation.R
│   ├── run_inference.R
│
├── results/
│   ├── mesh.rds
│   ├── res_w_nu.rds
│   └── res_wo_nu.rds
│
└── README.md
```

| File               | Description                                                                                       |
|--------------------|---------------------------------------------------------------------------------------------------|
| `main_sim.R`       | Relevant parameters are used and observations are simulated.                                      |
| `main_inf.R`       | MLE and prediction is computed in both cases; smoothness estimated and smoothness kept at `nu=1`. |
| `main_res.R`       | Results are gathered into data files and box-plots generated.                                     |
|                    |                                                                                                   |
| `mesh.R`           | Construction of the finite element meshes and spatial locations.                                  |
| `simulate.R`       | Generation of latent Matérn fields and noisy observations.                                        |
| `fit.R`            | Construction and fitting of Matérn models.                                                        |
| `predict.R`        | Conditional prediction and generation of latent-field samples.                                    |
| `score.R`          | Calculation of predictive performance metrics.                                                    | 
| `plot_grf.R`       | Visualisation of single realised fields.                                                          |
| `plot_inf.R`       | Visualisation of inference results and parameter estimates.                                       |
|                    |                                                                                                   |
| `design.R`         | Creating parameter design for factor level study as described above.                              |
| `run_simulation.R` | Simulation files containing simulation design are computed.                                       |
| `run_inference.R`  | Simulation files are read and inference files computed.                                           |
|                    |                                                                                                   |
| `mesh.rds`         | Data file containing the mesh that was used in the study.                                         |
| `res_w_nu.rds`     | Data file containing results found in the case when `nu` was estimated.                           |
| `run_inference.R`  | Data file containing results found in the case when `nu` wasn't estimated.                        |


## Requirements

The simulations are implemented in R. The main dependencies are:

- `rSPDE` – construction and inference for fractional SPDE models.
- `fmesher` – finite element mesh construction and basis matrices.
- `Matrix` – sparse matrix operations and linear algebra.
- `ggplot2` - plotting of realised fields as well as inference results.

Additional packages may be required for data manipulation, visualization, and result storage. The current development environment uses R 4.6.2.

## Running the simulations

The simulation scripts are designed to separate the generation of simulated data from model fitting, prediction, and evaluation. The general workflow is:

1. Construct the simulation design and spatial meshes.
2. Generate the latent fields and corresponding observations.
3. Fit the Matérn models for the different observation counts.
4. Perform conditional spatial prediction.
5. Calculate parameter estimation and predictive performance metrics.
6. Aggregate and visualize the results.

Simulation results are stored on disk to allow computationally expensive experiments to be resumed without regenerating previously completed simulations. For computationally intensive experiments, the scripts can be executed on a remote Linux server, and using `tmux` as was done in this case. Code is also made to be run in parallell which is highly recommended to make use of if runtime gets big, as is likely.

## Report

If more is wished to be known then check out the project report in the repository.

## References

- Lindgren, F., Rue, H., and Lindström, J. (2011). An explicit link between Gaussian fields and Gaussian Markov random fields: The stochastic partial differential equation approach. *Journal of the Royal Statistical Society: Series B*, 73(4), 423–498.
- Bolin, D. and Kirchner, K. (2020). The rational SPDE approach for Gaussian random fields with general smoothness. *Journal of Computational and Graphical Statistics*, 29(2), 274–285.
- Xiong, Z., Simas, A. B., and Bolin, D. (2024). [Reference to be completed according to the fractional Matérn approximation used in the study.]
