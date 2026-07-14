# Validation report

This report validates that the staging repository can regenerate the main
theoretical figures from processed CSV files only.

## Scripts inspected

- `scripts/figures/make_dynamic_memory_figure.py`
- `scripts/figures/make_static_entropy_variance_figures.py`
- `scripts/analysis/make_finite_size_peak_paper_figures.py`
- `scripts/analysis/finite_size_peak_analysis.py`

## Path corrections

- `make_dynamic_memory_figure.py`
  - changed repository root detection to `Path(__file__).resolve().parents[2]`;
  - changed dynamic inputs to `data/processed/dynamics/`;
  - changed fit/plot-data inputs to `data/processed/fits/`;
  - changed output figure path to `figures/main/`;
  - disabled rewriting processed CSV files during figure regeneration.

- `make_static_entropy_variance_figures.py`
  - changed repository root detection to the staging repository root;
  - changed static inputs to `data/processed/static/`;
  - changed fit/plot-data paths to `data/processed/fits/`;
  - changed output figure paths to `figures/main/`;
  - removed legacy fallback to `static_scan_production/`;
  - disabled rewriting processed CSV files during figure regeneration.

- `finite_size_peak_analysis.py`
  - changed static discovery to `data/processed/static/`;
  - changed dynamic-memory input to `data/processed/fits/dynamic_memory_plot_data.csv`;
  - changed tanh-fit input to `data/processed/fits/dynamic_memory_fit_summary.csv`;
  - changed default output to `figures/supplement/finite_size_peak_analysis_results/`.

- `make_finite_size_peak_paper_figures.py`
  - changed default output to `figures/supplement/`;
  - added fallback support for `data/processed/finite_size/finite_size_pseudocritical_points_table.csv`;
  - removed destructive deletion of the whole output folder before writing figures.

## Scripts tested

All commands were run from the staging repository root.

| script | command | result |
|---|---|---|
| dynamic figure | `python scripts/figures/make_dynamic_memory_figure.py` | success |
| static figures | `python scripts/figures/make_static_entropy_variance_figures.py` | success |
| finite-size paper figures | `python scripts/analysis/make_finite_size_peak_paper_figures.py` | success |
| finite-size peak analysis | `python scripts/analysis/finite_size_peak_analysis.py` | success |

The finite-size peak analysis produced non-fatal SciPy covariance warnings for
some drift fits, but completed successfully and generated its outputs.

## Generated figures and outputs

Main figures regenerated:

- `figures/main/Fig1_dynamic_memory_correlated.pdf`
- `figures/main/Fig2a_static_SvN_entropy_with_variance_inset.pdf`
- `figures/main/Fig2b_static_S2_entropy_with_variance_inset.pdf`
- `figures/main/Fig2c_static_VarSvN_with_entropy_inset.pdf`
- `figures/main/Fig2d_static_VarS2_with_entropy_inset.pdf`

Finite-size supplemental outputs regenerated under:

- `figures/supplement/`
- `figures/supplement/finite_size_peak_analysis_results/`

## Processed-data integrity

Hashes of all CSV files under `data/processed/` were compared before and after
the validation run.

- changed processed CSV files: none
- missing processed CSV files after validation: none
- new processed CSV files after validation: none

## External-path audit

The scripts were searched for local absolute paths, old package names, legacy
production-folder names, legacy dynamic summary filenames, and parent-directory
escapes. No active external data dependency remains. The only remaining matches
are internal filenames under `data/processed/fits/`, such as
`dynamic_memory_plot_data.csv`.

## Conclusion

The staging repository can regenerate the main static, dynamic, and finite-size
indicator figures from files contained inside the staging folder. No Trotter or
Qiskit material was added, no raw/checkpoint data were used, and no processed
CSV files were modified.
