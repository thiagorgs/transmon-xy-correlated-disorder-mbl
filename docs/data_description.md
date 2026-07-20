# Data description

This folder contains processed data used to reproduce the theoretical figures.

## Static summaries

`data/processed/static/` contains aggregated static entanglement summaries for system sizes L = 8, 10, 12, and 14. The main columns include `Delta_phi_actual`, `SvN_mean`, `SvN_var`, `S2_mean`, and `S2_var`.

## Dynamic summaries

`data/processed/dynamics/final_time_memory.csv` is the single canonical dynamic
table. It contains the domain-wall memory evaluated at `t = 320 ns` for
`L = 8, 10, 12, 14, 16`, with one row per disorder value and size. The file
stores the paired-orientation disorder mean, standard deviation, SEM, sample
count, and physical final time. No temporal average is included.

## Plot data and fit parameters

`data/processed/fits/` contains compact CSV files used directly by the plotting
scripts. Dynamic files provide the final-time tanh parameters, dense memory-fit
curves, dense absolute-derivative curves, and classified crossings. Static files
provide the entropy/variance curves and fit information used by the static
figures.

## Finite-size pseudocritical points

`data/processed/finite_size/` contains the finite-size pseudocritical-point table extracted from maxima of static fluctuation curves and dynamic response curves.

Raw per-realization outputs and restart files are intentionally not included.
