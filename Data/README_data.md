# `Data` directory

## `SimulationData.rds`

A list of the 100 simulated datasets used in Section 5 of the main text (read with `readRDS()`). Each element is a data frame with T = 1,440 rows (one day of minute-level measurements) and the columns

| Column | Description |
|---|---|
| `y` | Activity count at minute t (non-negative integer) |
| `t` | Minute, 1, ..., 1440 |
| `true_state` | True state used to generate the data: 1 = sleep, 2 = rest, 3 = active. Sleep and rest are both the resting state of the model; only `y` is used for fitting. |
| `rep_id` | Index of the simulated dataset, 1, ..., 100 |

The data-generating design is described in Section 5.1 of the main text.

## `True_Metrics.csv`

The true activity metrics of each simulated dataset, computed from `true_state` (active = state 3):

| Column | Description |
|---|---|
| `rep_id` | Index of the simulated dataset |
| `AE` | Mean length of the active intervals (minutes) |
| `DI` | Share of resting minutes with counts below the median count of the active minutes |
| `ST` | Number of switches between the active and resting states |
| `n_intervals` | Number of intervals (ST + 1) |
