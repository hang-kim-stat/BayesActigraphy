# Fit the proposed method to one simulated dataset (Section 5 of the main text).
rep_no <- 1                   # simulated dataset to fit: a number between 1 and 100
kernel <- "exponential"       # "exponential" or "matern32"

# Run from the top directory of this repository, after installing the package:
#   install.packages("BayesActigraphy", repos = NULL, type = "source")
library(BayesActigraphy)

sim <- readRDS("Data/SimulationData.rds")       # list of 100 simulated datasets
y <- sim[[rep_no]]$y                            # minute-level counts (T = 1440)

# Settings of the simulation study: c = 5, 60000 iterations, burn-in 30000, K = 50.
# Seeds: 90000 + rep_no (exponential kernel), 70000 + rep_no (Matern 3/2 kernel).
seed <- if (kernel == "exponential") 90000 + rep_no else 70000 + rep_no
fit <- fit_activity(y, kernel = kernel, n_iter = 60000, burnin = 30000, thin = 1, K = 50, c = 5,
                    seed = seed, verbose = TRUE)
fit

# Save the result next to the stored outputs (a new file name, so the stored file is kept).
out_dir <- file.path("Output", "Simulation", if (kernel == "exponential") "Exponential" else "Matern")
saveRDS(fit, file.path(out_dir, sprintf("my_rep_%03d.rds", rep_no)))

# Compare with the stored output for the same dataset. Differences of order 1e-14 can occur
# across operating systems (floating-point rounding); all.equal() allows for them.
stored <- readRDS(file.path(out_dir, sprintf("rep_%03d.rds", rep_no)))
check <- c(p_active     = isTRUE(all.equal(fit$p_active, stored$p_active)),
           draws        = isTRUE(all.equal(fit$draws, stored$draws)),
           metric_draws = isTRUE(all.equal(fit$metric_draws, stored$metric_draws)))
print(check)
if (all(check)) cat("Reproduced: the result matches the stored output.\n") else cat("The result differs from the stored output.\n")

# Posterior means of the activity metrics and their true values
truth <- read.csv("Data/True_Metrics.csv")
rbind(estimate = colMeans(fit$metric_draws[, c("AE", "DI", "ST")]),
      truth = unlist(truth[truth$rep_id == rep_no, c("AE", "DI", "ST")]))
