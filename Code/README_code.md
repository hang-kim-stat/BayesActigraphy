# `Code` directory

## `Simulation/Fit_Simulation.R`

Fits the proposed method to one simulated dataset of Section 5 of the main text and compares the result with the stored output. Run it from the top directory of the repository after installing the package (see the top-level `README.md`).

- **Line 2** `rep_no`: the simulated dataset to fit, a number between 1 and 100 (default 1).
- **Line 3** `kernel`: `"exponential"` (default) or `"matern32"` (Matern 3/2).
- Settings of the simulation study: 60,000 iterations with 30,000 burn-in iterations, no thinning, truncation K = 50 of the resting-state mixture, minimum interval length c = 5.
- Seeds: 90000 + `rep_no` for the exponential kernel and 70000 + `rep_no` for the Matern 3/2 kernel. These are the seeds used for the stored outputs.
- The result is saved as `Output/Simulation/[Kernel]/my_rep_XXX.rds` and compared with the stored output `Output/Simulation/[Kernel]/rep_XXX.rds`.

The authors fitted all 100 datasets with the same settings and seeds in parallel to produce the stored outputs.

## `Simulation/Figure_1.R`

Draws Figure 1 of the main text: box plots of the activity metrics AE, ST and DI over the 100 simulated datasets for the cHMM, the proposed method with the exponential and the Matern 3/2 kernels (posterior means of the metrics in `Output/Simulation/Exponential/` and `Output/Simulation/Matern/`), and the true values (`Data/True_Metrics.csv`). Needs the package `ggplot2`.

## `Simulation/Table_1.R`

Prints Table 1 of the main text: the bias and the root mean square error (RMSE) of AE, ST and DI over the 100 simulated datasets for the same three methods.

Both scripts read the stored outputs only and take a few seconds. Run them from the top directory of the repository.
