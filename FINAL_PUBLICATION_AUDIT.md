# Final publication audit

This is the final pre-GitHub cleanup audit for the public repository staging
folder.

## Files moved

The following historical reports were moved into `docs/reports/`:

- `STAGING_REPORT.md` -> `docs/reports/STAGING_REPORT.md`
- `VALIDATION_REPORT.md` -> `docs/reports/VALIDATION_REPORT.md`
- `NOTEBOOK_VALIDATION_REPORT.md` -> `docs/reports/NOTEBOOK_VALIDATION_REPORT.md`
- `RELEASE_CLEANUP_REPORT.md` -> `docs/reports/RELEASE_CLEANUP_REPORT.md`

## README update

- Replaced `This staging repository does not include...` with
  `This repository does not include...`.
- Kept the scientific description unchanged.
- Kept script-based and notebook-based reproduction sections.
- Reworded the raw-output exclusion sentence to avoid public-facing checkpoint
  terminology.

## Textual audit

Audited public-facing files:

- `README.md`
- `CITATION.cff`
- `environment.yml`
- `requirements.txt`
- `scripts/**/*.py`
- `notebooks/**/*.ipynb`
- `docs/*.md`
- `docs/reports/*.md`

Search terms:

- local absolute paths;
- local validation kernel name;
- Qiskit/Trotter terms;
- raw/checkpoint production terms;
- legacy production-folder names;
- staging terminology.

Results:

- problematic occurrences in scripts, notebooks, README, or main docs: none;
- acceptable historical occurrences in `docs/reports/`: present only as audit
  history;
- acceptable README occurrence: the statement that this repository does not
  include Trotter/Qiskit/hardware-simulation material.

## Processed-data integrity

Hashes of all CSV files under `data/processed/` were compared before and after
this cleanup.

- changed processed CSV files: none;
- missing processed CSV files: none;
- new processed CSV files: none.

## Exclusion confirmations

- No Trotter/Qiskit material was added.
- No raw per-realization data were added.
- No checkpoint directories were added.
- No new data files were added.
- No simulations were run.

## Recommendation

Ready for `git init`.

Suggested next commands:

```bash
cd transmon-xy-correlated-disorder-mbl_staging
git init
git status
git add .
git status
```

Before pushing publicly, review the license choice and update citation metadata
when the manuscript/preprint record is available.
