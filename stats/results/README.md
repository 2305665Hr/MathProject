# NHANES statistics

These aggregate tables come from the 2013–2014 NHANES files in this repository. The statistics use the primary scenario exported by Step 02, with confirmed pregnancies excluded and high-risk albumin masked when white blood cell count exceeds the study threshold.

## Reproduce the tables

From the repository root, with Python 3.13:

```sh
python -m pip install -r stats/requirements.txt
python 01_data_cleaning.py --raw-dir .
python 02_risk_score_construction.py --strict-report-check
python stats/run_statistics.py
```

Step 02 writes participant-level scores to `data/processed/nhanes_scored.csv` locally. The last command reads that file and writes the aggregate tables in this directory. Use `--input` and `--output` to override those paths.

## Read the results

- [Sample flow](sample_flow.csv), [risk groups](risk_group_counts.csv), and [scoring sensitivity counts](scoring_sensitivity_counts.csv) document the denominators and the four Step 02 scoring scenarios.
- [Design-based Wald tests](08_15_design_based_pvalues.csv) relate the continuous, unrounded partial score to seven variables. The tests use the adjustments specified in the table.
- [Model specifications](09_10_model_comparison.csv) and [coefficient estimates](09_10_model_coefficients.csv) cover binary and ordinal Logistic regression. Each scoring strategy uses the same participants across M0–M3. The outcomes are 0 versus 1+ and the ordered groups 0, 1, and 2+.
- [M3 fit metrics](m3_fit_metrics.csv) and [confusion matrices](m3_confusion_matrices.csv) use the fitted sample, with a 0.5 cutoff for binary predictions and the most probable group for ordinal predictions. Use the metrics to describe apparent fit within this sample.
- [Threshold coefficients](09_10_ordinal_threshold_checks.csv) give the separate threshold fits and within-model education and income tests. [Threshold slope tests](m3_threshold_slope_tests.csv) compare the education and poverty-income ratio slope blocks across the two thresholds, accounting for the shared participants and survey design. These two tests address the proportional odds assumption for the named predictors.
- [Run audit](inference_audit.json) records the survey design, analysis counts, and package versions.

The current Step 02 output has 2,453 people at complete score 0 and 1,667 at score 1. The 24 November report lists 2,455 and 1,665 under its earlier blood pressure averaging rule. The statistics here use the current Step 02 scores, including the unrounded score that is now exported for Wald tests.

Survey inference uses the NHANES examination weights, masked strata, and PSUs with Taylor linearization. [NHANES variance estimation guidance](https://wwwn.cdc.gov/nchs/nhanes/tutorials/varianceestimation.aspx)
