# Data description

This folder contains processed data used to reproduce the theoretical figures.

## Static summaries

`data/processed/static/` contains aggregated static entanglement summaries for system sizes L = 8, 10, 12, and 14. The main columns include `Delta_phi_actual`, `SvN_mean`, `SvN_var`, `S2_mean`, and `S2_var`.

## Dynamic summaries

`data/processed/dynamics/` contains aggregated domain-wall memory summaries for L = 8, 10, 12, 14, and 16. These files include the disorder axis, state labels, late-time memory estimates, and associated summary statistics.

## Plot data and fit parameters

`data/processed/fits/` contains compact CSV files used directly by the plotting scripts, including static entropy/variance data, dynamic memory data, tanh-fit parameters for the dynamic response, and static variance peak values used in captions.

## Finite-size pseudocritical points

`data/processed/finite_size/` contains the finite-size pseudocritical-point table extracted from maxima of static fluctuation curves and dynamic response curves.

Raw per-realization outputs and restart files are intentionally not included.
