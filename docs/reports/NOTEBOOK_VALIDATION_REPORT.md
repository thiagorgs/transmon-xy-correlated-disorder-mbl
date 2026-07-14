# Notebook validation report

This report documents the replacement of placeholder notebooks with lightweight,
executable reproducibility notebooks.

## Notebooks created

- `notebooks/01_reproduce_dynamic_results.ipynb`
- `notebooks/02_reproduce_static_entanglement_results.ipynb`
- `notebooks/03_reproduce_finite_size_indicators.ipynb`

Each notebook uses repository-relative paths discovered from the local
`data/processed/` and `figures/` folders. No absolute paths are required.

## Execution commands

The notebooks were executed in place with:

```bash
jupyter nbconvert --to notebook --execute notebooks/01_reproduce_dynamic_results.ipynb --inplace
jupyter nbconvert --to notebook --execute notebooks/02_reproduce_static_entanglement_results.ipynb --inplace
jupyter nbconvert --to notebook --execute notebooks/03_reproduce_finite_size_indicators.ipynb --inplace
```

## Execution results

| notebook | status |
|---|---|
| `01_reproduce_dynamic_results.ipynb` | success |
| `02_reproduce_static_entanglement_results.ipynb` | success |
| `03_reproduce_finite_size_indicators.ipynb` | success |

The local Jupyter run emitted a standard warning that the kernel communication
was running over unencrypted local TCP. This is a notebook execution warning and
does not affect the generated figures.

## Figures generated

- `figures/main/Fig1_dynamic_memory_correlated_from_notebook.pdf`
- `figures/main/static_entanglement_from_notebook/SvN_entropy_with_variance_inset_from_notebook.pdf`
- `figures/main/static_entanglement_from_notebook/S2_entropy_with_variance_inset_from_notebook.pdf`
- `figures/main/static_entanglement_from_notebook/VarSvN_with_entropy_inset_from_notebook.pdf`
- `figures/main/static_entanglement_from_notebook/VarS2_with_entropy_inset_from_notebook.pdf`
- `figures/supplement/finite_size_pseudocritical_from_notebook.pdf`

## Processed-data integrity

Hashes of all CSV files under `data/processed/` were compared before and after
executing the notebooks.

- changed processed CSV files: none
- missing processed CSV files after notebook execution: none
- new processed CSV files after notebook execution: none

## External-path audit

The notebooks and scripts were searched for local absolute paths, old package
names, legacy production-folder names, legacy dynamic summary filenames, raw
data names, checkpoint names, and Trotter/Qiskit references.

No external data dependency was found.

## Conclusion

The notebooks reproduce the dynamic, static, and finite-size indicator figures
from processed CSV files inside the staging repository. No simulations are run,
no raw/checkpoint data are used, no Trotter/Qiskit material is added, and no
processed CSV files are modified.
