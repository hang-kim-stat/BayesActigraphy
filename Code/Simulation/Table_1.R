# Table 1 of the main text: bias and root mean square error (RMSE) of the activity metrics
# AE, ST and DI over the 100 simulated datasets, for the cHMM (metrics of its estimated
# states) and the proposed method with the exponential and the Matern 3/2 kernels
# (posterior means), compared with the true values.
# Run from the top directory of this repository.

# Posterior means of the metrics from the stored outputs of fit_activity()
post_means <- function(kernel_dir) {
  t(sapply(1:100, function(r) {
    fit <- readRDS(file.path("Output", "Simulation", kernel_dir, sprintf("rep_%03d.rds", r)))
    colMeans(fit$metric_draws[, c("AE", "DI", "ST")])
  }))
}
est <- list(cHMM        = as.matrix(readRDS(file.path("Output", "Simulation", "cHMM", "cHMM_results.rds"))[, c("AE", "DI", "ST")]),
            Exponential = post_means("Exponential"),
            Matern      = post_means("Matern"))
truth <- as.matrix(read.csv(file.path("Data", "True_Metrics.csv"))[, c("AE", "DI", "ST")])

metrics <- c("AE", "ST", "DI")
bias <- sapply(est, function(e) colMeans(e[, metrics] - truth[, metrics]))
rmse <- sapply(est, function(e) sqrt(colMeans((e[, metrics] - truth[, metrics])^2)))
cat("Bias\n"); print(round(bias, 3))
cat("\nRMSE\n"); print(round(rmse, 3))
