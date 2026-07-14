# Transmon XY Correlated Disorder MBL

This repository accompanies a manuscript in preparation on many-body localization diagnostics in an effective transmon/XY model with correlated disorder.

The notebooks and scripts are intended to reproduce the theoretical figures in the main text and supplement from processed CSV data.

The complete raw production outputs and restart files are not included because they are large. Full production runs require high-performance computing resources.

This repository does not include Trotter, Qiskit, or hardware-simulation materials.

## Contents

- `data/processed/static/`: aggregated static entanglement summaries.
- `data/processed/dynamics/`: aggregated domain-wall memory summaries.
- `data/processed/fits/`: processed plotting data and fit parameters.
- `data/processed/finite_size/`: finite-size pseudocritical-point table.
- `scripts/figures/`: scripts used to generate the main static and dynamic figures.
- `scripts/analysis/`: scripts used for finite-size peak diagnostics.
- `figures/main/`: final PDF figures for the main theoretical results.
- `figures/supplement/`: selected supplemental finite-size diagnostic figures.
- `notebooks/`: executable notebooks for lightweight figure reproduction.

## Reproducing figures

Run the following commands from the repository root:

```bash
python scripts/figures/make_dynamic_memory_figure.py
python scripts/figures/make_static_entropy_variance_figures.py
python scripts/analysis/make_finite_size_peak_paper_figures.py
```

Optional finite-size diagnostic regeneration:

```bash
python scripts/analysis/finite_size_peak_analysis.py
```

The figure scripts read only processed CSV files under `data/processed/` and
write figures under `figures/main/` or `figures/supplement/`.

## Reproducing with notebooks

Open the notebooks from the repository root:

```bash
jupyter notebook notebooks/01_reproduce_dynamic_results.ipynb
jupyter notebook notebooks/02_reproduce_static_entanglement_results.ipynb
jupyter notebook notebooks/03_reproduce_finite_size_indicators.ipynb
```

The notebooks are lightweight reproductions that read only processed CSV files
under `data/processed/` and write figures under `figures/main/` or
`figures/supplement/`. They do not run heavy production simulations.
