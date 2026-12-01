# Step 01: NHANES 2013–2014 data cleaning

Run from the repository root after installing dependencies:

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python 01_data_cleaning.py --raw-dir . --verify-known-five
```

This repository stores exactly six original CSV files at root: `demographic.csv`, `examination.csv`, `labs.csv`, `diet.csv`, `questionnaire.csv`, and `medications.csv`. The first five have been verified byte-identical to the five previously uploaded to the project. **The content/columns of medications.csv must be confirmed by an actual full six-file run.** It contains non-UTF-8 bytes and was not readable through the GitHub text connector; the script tries UTF-8 then Latin-1 when necessary.

The script identifies the source type from NHANES variable columns, not filename alone; it expects the medications file to have RXDUSE and either RXDCOUNT or RXDDRUG. Medication is potentially one-to-many by SEQN and must be summarised before merging. It will fail loudly rather than falsely matching or silently dropping an unrecognised file.

Generated outputs (after successful full-data validation) are placed in `data/processed/`:

- `nhanes_cleaned.csv`: all demographic participants, exactly one row per SEQN.
- `nhanes_adults_20plus.csv`: adults aged 20+; pregnancies **not yet removed**.
- `source_manifest_sha256.csv`: per-file checksums, source structure and merge coverage.
- `cleaning_audit.csv`: sample flow and missingness counts.
- `missingness_summary.csv`: key variables and missingness.

This is *not* the final 7-marker scored data. No pregnancy exclusion, WBC screening, high-risk cut-offs or complete-covariate selection is performed here. Task 02, Task 06 and Task 11 should reuse this common cleaned base and apply their own explicit analytic filters.

To validate locally with the five original files only, use `--allow-five-for-validation` (testing only; not a valid final six-file output).
