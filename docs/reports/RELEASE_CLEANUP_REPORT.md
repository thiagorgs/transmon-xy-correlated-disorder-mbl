# Release cleanup report

This report documents the final cleanup pass before turning the staging folder
into a public GitHub repository.

## Files altered

- `README.md`
  - changed notebook description from placeholder notebooks to executable notebooks;
  - kept script-based and notebook-based reproduction sections;
  - clarified that notebooks reproduce figures from processed CSVs and do not run heavy production simulations.

- `CITATION.cff`
  - updated provisional title to `Transmon XY Correlated Disorder MBL`;
  - replaced placeholder author metadata with the manuscript author list;
  - kept the citation provisional and did not invent a DOI.

- `.gitignore`
  - added Python, notebook-checkpoint, OS, virtual-environment, log/temp, raw-data, and checkpoint ignores;
  - explicitly keeps processed CSV files, PDF figures, and notebooks.

- `notebooks/01_reproduce_dynamic_results.ipynb`
- `notebooks/02_reproduce_static_entanglement_results.ipynb`
- `notebooks/03_reproduce_finite_size_indicators.ipynb`
  - changed kernelspec from the local validation kernel to a generic Python 3 kernel;
  - scientific cells and data-loading logic were not changed.

## Notebook kernelspec update

| notebook | before | after |
|---|---|---|
| `01_reproduce_dynamic_results.ipynb` | `name: oqupy_portfolio`, `display_name: Python (oqupy_portfolio)` | `name: python3`, `display_name: Python 3` |
| `02_reproduce_static_entanglement_results.ipynb` | `name: oqupy_portfolio`, `display_name: Python (oqupy_portfolio)` | `name: python3`, `display_name: Python 3` |
| `03_reproduce_finite_size_indicators.ipynb` | `name: oqupy_portfolio`, `display_name: Python (oqupy_portfolio)` | `name: python3`, `display_name: Python 3` |

## Processed-data integrity

Hashes of all CSV files under `data/processed/` were compared before and after
this cleanup pass.

- changed processed CSV files: none
- missing processed CSV files after cleanup: none
- new processed CSV files after cleanup: none

## Exclusion checks

- Trotter/Qiskit code or data were not added.
- Raw per-realization data were not added.
- Checkpoint directories were not added.
- Heavy production outputs were not added.

The `.gitignore` excludes common raw/checkpoint/log/temp patterns while keeping:

- `data/processed/**/*.csv`
- `figures/**/*.pdf`
- `notebooks/*.ipynb`

## License

The repository already used the MIT License, and it was left unchanged.

## Next steps for GitHub

1. Review whether the MIT License is the desired license for public release.
2. Replace or complete citation metadata once the manuscript/preprint details are available.
3. Initialize the Git repository from inside `transmon-xy-correlated-disorder-mbl_staging/`.
4. Run `git status` and verify that only intended public files are tracked.
5. Optionally rerun:

   ```bash
   python scripts/figures/make_dynamic_memory_figure.py
   python scripts/figures/make_static_entropy_variance_figures.py
   python scripts/analysis/make_finite_size_peak_paper_figures.py
   ```

6. Create the GitHub repository and push the staging folder contents.
