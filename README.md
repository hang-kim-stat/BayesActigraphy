# **Supplementary Materials for "Bayesian Estimation of Physical Activity from Wearable Sensor Measurements"**

This repository contains the R package `BayesActigraphy`, which implements the proposed method, together with the simulated data and the outputs of the simulation study in Section 5 of the main text.

The materials are organised so that a reader can

1. **confirm reproducibility**: run the package on one of the provided simulated datasets (e.g., the first) and check that the result is identical to the stored output for that dataset; and
2. **reuse the stored outputs**: once reproducibility is confirmed, reproduce Figure 1 and Table 1 of the main text from the stored outputs for all 100 simulated datasets, without rerunning the whole simulation study.

## Repository structure

| Directory | Contents |
|---|---|
| `BayesActigraphy/` | Source of the R package |
| `Code/` | R scripts that fit the proposed method to one simulated dataset and reproduce Figure 1 and Table 1 of the main text (see `Code/README_code.md`) |
| `Data/` | The 100 simulated datasets and their true activity metrics (see `Data/README_data.md`) |
| `Output/` | Outputs of the proposed method for all 100 simulated datasets, with the exponential and Matern 3/2 kernels, and the estimates of the comparison method cHMM (see `Output/README_output.md`) |

## Step 0: Install the package

The package needs R (>= 4.0.0), the package `Rcpp`, and a C++ compiler (Rtools on Windows; the Xcode command line tools on macOS). From the top directory of this repository, in R:

```r
install.packages("Rcpp")
install.packages("BayesActigraphy", repos = NULL, type = "source")
```

The main function is `fit_activity()`; see `?fit_activity`. The function `activity_metrics()` computes the activity metrics AE, DI and ST of a sequence of minutes labelled active or resting. Its arguments are the data `y`, the kernel (`"exponential"` or `"matern32"`), the numbers of iterations `n_iter` and `burnin`, the thinning interval `thin`, the truncation level `K` of the resting-state mixture, the minimum interval length `c`, and the random seed. All other settings (prior distributions, starting values, proposal distributions and move probabilities) are fixed as described in the main text and the Supplementary Material; they are listed in `BayesActigraphy/R/settings.R` and stored in every output (`fit$settings$fixed`).

## Step 1: Confirm reproducibility for one simulated dataset

Run `Code/Simulation/Fit_Simulation.R` from the top directory of this repository:

```r
source("Code/Simulation/Fit_Simulation.R")
```

With the default setting (`rep_no <- 1` and `kernel <- "exponential"` in Lines 2-3), the script

- fits the proposed method with the exponential kernel to the **1st** simulated dataset, with the settings of the simulation study (60,000 iterations including 30,000 burn-in iterations, K = 50, c = 5, seed 90001);
- saves the result as `Output/Simulation/Exponential/my_rep_001.rds`; and
- compares it with the stored output `Output/Simulation/Exponential/rep_001.rds` and prints `Reproduced: the result matches the stored output.` when the posterior probabilities of the active state, the posterior draws of the parameters and the posterior draws of the activity metrics all agree.

One fit takes about 4 minutes with the exponential kernel and about 2 minutes with the Matern 3/2 kernel on a recent desktop computer. To check another dataset or the Matern 3/2 kernel, change `rep_no` (1 to 100) or set `kernel <- "matern32"`.

On the same platform the result is identical to the stored output. Across operating systems, floating-point rounding can cause differences of order 10^-14 in the parameter draws, which `all.equal()` in the script allows for.

## Step 2: Reproduce Figure 1 and Table 1 from the stored outputs

The directory `Output/Simulation/` contains the outputs of `fit_activity()` for all 100 simulated datasets with both kernels, produced exactly as in Step 1 (`rep_001.rds`, ..., `rep_100.rds`), and the estimates of the cHMM, the comparison method of Section 5. From the top directory of this repository, in R:

```r
source("Code/Simulation/Figure_1.R")   # draws Figure 1 (needs the package ggplot2)
source("Code/Simulation/Table_1.R")    # prints Table 1
```

`Figure_1.R` draws the box plots of the activity metrics AE, ST and DI in Figure 1, and `Table_1.R` prints the bias and the root mean square error (RMSE) of the metrics in Table 1. For the proposed method, both use the posterior means of the metrics computed from the stored outputs; for the cHMM, the metrics of its estimated state sequences.
