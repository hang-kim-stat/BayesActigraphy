# `Output` directory

## `Simulation/Exponential` and `Simulation/Matern`

`rep_XXX.rds` is the output of `fit_activity()` for the XXX-th simulated dataset (out of 100) with the exponential kernel (`Exponential/`) or the Matern 3/2 kernel (`Matern/`), produced by `Code/Simulation/Fit_Simulation.R` with `rep_no` = XXX. Each file is an object of class `"BayesActigraphy"` (read with `readRDS()`), a list with

| Element | Description |
|---|---|
| `p_active` | Posterior probability that each minute is in the active state (length 1,440) |
| `draws` | 30,000 posterior draws (after burn-in) of the active-state mean `mu`, variance `sigma2` and range `l`, the Dirichlet-multinomial concentration `gap_alpha`, the number of intervals `n_intervals`, and whether the first interval is active (`start_active`) |
| `metric_draws` | 30,000 posterior draws of the activity metrics AE, DI and ST (see `Data/README_data.md`) |
| `acceptance` | Acceptance rates of the Metropolis-Hastings updates and of the moves on the change points |
| `final` | State of the Markov chain at the last iteration |
| `call`, `settings` | The function call and the settings used, including all fixed settings (`settings$fixed`) and the run time |

## `Simulation/cHMM`

`cHMM_results.rds` holds the estimates of the circadian hidden Markov model (cHMM), the comparison method of Section 5 of the main text, for the 100 simulated datasets: a data frame with the columns `rep_id` and the activity metrics `AE`, `DI` and `ST` of the state sequence estimated by the cHMM (see Section 5.2 of the main text for its settings). The cHMM itself is not part of this repository.
