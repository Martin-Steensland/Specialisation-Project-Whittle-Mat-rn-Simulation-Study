# Source project functions
source("R/plot_inf.R")

# Collecting, and saving, estimates and prediction errors for inference with smoothness estimates
res_w_nu <- load_inference_results("results/inference_w_nu")
saveRDS(res_w_nu, file = file.path("results", "res_w_nu.rds"))


# Collecting, and saving, estimates and prediction errors for inference without smoothness estimates
res_wo_nu <- load_inference_results("results/inference_wo_nu")
saveRDS(res_wo_nu, file = file.path("results", "res_wo_nu.rds"))

# If already saved results then load them here
# res_w_nu <- readRDS("results/res_w_nu.rds")
# res_wo_nu <- readRDS("results/res_wo_nu.rds")


# Computing box plots
plot(plot_score_boxplot(res = res_w_nu, res2 = res_wo_nu , score = "RMSE", labels = c("nu (est)", "nu = 1"), title="RMSPE by sample size"))
plot(plot_score_boxplot(res = res_w_nu, res2 = res_wo_nu , score = "CRPS", labels = c("nu (est)", "nu = 1")))
plot(plot_estimate_boxplot(res= res_w_nu, "nu", res2 = res_wo_nu, labels = c("nu (est)", "nu = 1"), show_outliers=FALSE))
plot(plot_estimate_boxplot(res = res_w_nu, "sigma", res2 = res_wo_nu, labels = c("nu (est)", "nu = 1"), show_outliers=FALSE))
plot(plot_estimate_boxplot(res = res_w_nu, "rho", res2 = res_wo_nu, labels = c("nu (est)", "nu = 1"), show_outliers=FALSE))
plot(plot_estimate_boxplot(res = res_w_nu, "sigma_e", res2 = res_wo_nu, labels = c("nu (est)", "nu = 1"), show_outliers=FALSE))    