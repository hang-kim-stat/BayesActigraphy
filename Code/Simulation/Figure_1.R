# Figure 1 of the main text: box plots of the activity metrics AE, ST and DI over the 100
# simulated datasets, for the cHMM, the proposed method with the exponential and the
# Matern 3/2 kernels (posterior means), and the true values.
# Run from the top directory of this repository. Needs the package ggplot2.
library(ggplot2)

# Posterior means of the metrics from the stored outputs of fit_activity()
post_means <- function(kernel_dir) {
  t(sapply(1:100, function(r) {
    fit <- readRDS(file.path("Output", "Simulation", kernel_dir, sprintf("rep_%03d.rds", r)))
    colMeans(fit$metric_draws[, c("AE", "DI", "ST")])
  }))
}
expo   <- post_means("Exponential")
matern <- post_means("Matern")
chmm   <- readRDS(file.path("Output", "Simulation", "cHMM", "cHMM_results.rds"))  # estimated states
truth  <- read.csv(file.path("Data", "True_Metrics.csv"))

res <- rbind(data.frame(method = "cHMM",        chmm[, c("AE", "DI", "ST")]),
             data.frame(method = "Exponential", expo),
             data.frame(method = "Matern",      matern),
             data.frame(method = "True",        truth[, c("AE", "DI", "ST")]))
long <- data.frame(method = factor(rep(res$method, 3), levels = c("cHMM", "Exponential", "Matern", "True")),
                   metric = factor(rep(c("AE", "ST", "DI"), each = nrow(res)), levels = c("AE", "ST", "DI")),
                   value  = c(res$AE, res$ST, res$DI))

p <- ggplot(long, aes(method, value)) +
  geom_boxplot(outlier.size = 1) +
  facet_wrap(~metric, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p)   # the manuscript's figure is this plot at 8 x 4 inches
