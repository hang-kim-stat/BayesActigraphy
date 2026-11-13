# `Code` directory

## `Simulation/Fit_Simulation.R`

Fits the proposed method to one simulated dataset of Section 5 of the main text and compares the result with the stored output. Run it from the top directory of the repository after installing the package (see the top-level `README.md`).

- **Line 2** `rep_no`: the simulated dataset to fit, a number between 1 and 100 (default 1).
- **Line 3** `kernel`: `"exponential"` (default) or `"matern32"` (Matern 3/2).
- Settings of the simulation study: 60,000 iterations with 30,000 burn-in iterations, no thinning, truncation K = 50 of the resting-state mixture, minimum interval length c = 5.
- Seeds: 90000 + `rep_no` for the exponential kernel and 70000 + `rep_no` for the Matern 3/2 kernel. These are the seeds used for the stored outputs.
- The result is saved as `Output/Simulation/[Kernel]/my_rep_XXX.rds` and compared with the stored output `Output/Simulation/[Kernel]/rep_XXX.rds`.

The authors fitted all 100 datasets with the same settings and seeds in parallel to produce the stored outputs.
