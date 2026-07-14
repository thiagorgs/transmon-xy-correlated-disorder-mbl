# Staging report

This staging folder was created by copying selected processed data, plotting scripts, analysis scripts, and final figures. Original source files were not modified, moved, or deleted.

## Files copied

- `correlated_disorder_static_dynamic_data\input_summaries\static\L08_static_summary.csv` -> `data/processed/static/L08_static_summary.csv`
- `correlated_disorder_static_dynamic_data\input_summaries\static\L10_static_summary.csv` -> `data/processed/static/L10_static_summary.csv`
- `correlated_disorder_static_dynamic_data\input_summaries\static\L12_static_summary.csv` -> `data/processed/static/L12_static_summary.csv`
- `correlated_disorder_static_dynamic_data\input_summaries\static\L14_static_summary.csv` -> `data/processed/static/L14_static_summary.csv`
- `correlated_disorder_static_dynamic_data\input_summaries\dynamics\L08_dynamic_summary.csv` -> `data/processed/dynamics/L08_dynamic_summary.csv`
- `correlated_disorder_static_dynamic_data\input_summaries\dynamics\L10_dynamic_summary.csv` -> `data/processed/dynamics/L10_dynamic_summary.csv`
- `correlated_disorder_static_dynamic_data\input_summaries\dynamics\L12_dynamic_summary.csv` -> `data/processed/dynamics/L12_dynamic_summary.csv`
- `correlated_disorder_static_dynamic_data\input_summaries\dynamics\L14_dynamic_summary.csv` -> `data/processed/dynamics/L14_dynamic_summary.csv`
- `correlated_disorder_static_dynamic_data\input_summaries\dynamics\L16_dynamic_summary.csv` -> `data/processed/dynamics/L16_dynamic_summary.csv`
- `correlated_disorder_static_dynamic_data\plot_data\dynamic_memory_plot_data.csv` -> `data/processed/fits/dynamic_memory_plot_data.csv`
- `correlated_disorder_static_dynamic_data\plot_data\dynamic_memory_fit_summary.csv` -> `data/processed/fits/dynamic_memory_fit_summary.csv`
- `correlated_disorder_static_dynamic_data\plot_data\static_entropy_variance_plot_data.csv` -> `data/processed/fits/static_entropy_variance_plot_data.csv`
- `correlated_disorder_static_dynamic_data\plot_data\static_fit_parameters.csv` -> `data/processed/fits/static_fit_parameters.csv`
- `correlated_disorder_static_dynamic_data\plot_data\static_L14_variance_peaks_for_caption.csv` -> `data/processed/fits/static_L14_variance_peaks_for_caption.csv`
- `finite_size_peak_paper_figures\finite_size_pseudocritical_points_table.csv` -> `data/processed/finite_size/finite_size_pseudocritical_points_table.csv`
- `correlated_disorder_static_dynamic_data\scripts\make_dynamic_memory_figure.py` -> `scripts/figures/make_dynamic_memory_figure.py`
- `correlated_disorder_static_dynamic_data\scripts\make_static_entropy_variance_figures.py` -> `scripts/figures/make_static_entropy_variance_figures.py`
- `make_finite_size_peak_paper_figures.py` -> `scripts/analysis/make_finite_size_peak_paper_figures.py`
- `finite_size_peak_analysis.py` -> `scripts/analysis/finite_size_peak_analysis.py`
- `correlated_disorder_static_dynamic_data\figures\Fig1_dynamic_memory_correlated.pdf` -> `figures/main/Fig1_dynamic_memory_correlated.pdf`
- `correlated_disorder_static_dynamic_data\figures\Fig2a_static_SvN_entropy_with_variance_inset.pdf` -> `figures/main/Fig2a_static_SvN_entropy_with_variance_inset.pdf`
- `correlated_disorder_static_dynamic_data\figures\Fig2b_static_S2_entropy_with_variance_inset.pdf` -> `figures/main/Fig2b_static_S2_entropy_with_variance_inset.pdf`
- `correlated_disorder_static_dynamic_data\figures\Fig2c_static_VarSvN_with_entropy_inset.pdf` -> `figures/main/Fig2c_static_VarSvN_with_entropy_inset.pdf`
- `correlated_disorder_static_dynamic_data\figures\Fig2d_static_VarS2_with_entropy_inset.pdf` -> `figures/main/Fig2d_static_VarS2_with_entropy_inset.pdf`
- `finite_size_peak_paper_figures\finite_size_pseudocritical_main_2column_refined.pdf` -> `figures/supplement/finite_size_pseudocritical_main_2column_refined.pdf`
- `finite_size_peak_paper_figures\finite_size_pseudocritical_main_single_column_refined.pdf` -> `figures/supplement/finite_size_pseudocritical_main_single_column_refined.pdf`

## Files created

- `README.md`
- `LICENSE`
- `CITATION.cff`
- `requirements.txt`
- `environment.yml`
- `docs/data_description.md`
- `notebooks/01_reproduce_dynamic_results.ipynb`
- `notebooks/02_reproduce_static_entanglement_results.ipynb`
- `notebooks/03_reproduce_finite_size_indicators.ipynb`

## Files not found

- None.

## Files excluded intentionally

- Trotter/Qiskit scripts and outputs were intentionally excluded.
- Raw per-realization files were intentionally excluded.
- Checkpoint directories were intentionally excluded.
- Large production outputs and logs were intentionally excluded.
- Notebook execution outputs were intentionally excluded; only placeholder notebooks were created.

## Recommended next steps

1. Replace placeholder citation metadata with final manuscript information.
2. Decide whether the MIT license is appropriate before public release.
3. Refactor plotting scripts, if needed, so paths are relative to the repository root.
4. Fill notebooks with minimal reproducibility workflows.
5. Run the figure scripts inside a clean environment using `requirements.txt` or `environment.yml`.
