#!/usr/bin/env python3
"""Step 02: NHANES 2013-2014 adapted 7-marker biological risk scoring.

Run from the GitHub repository root:
    python 02_risk_score_construction.py

Uses data/processed/nhanes_adults_20plus.csv from Step 01. If not present,
imports the CURRENT 01_data_cleaning.py and merges the six original CSVs
in memory (without adding any intermediate files to GitHub).
Writes locally: data/processed/nhanes_scored.csv

The outcome is a count of high-risk biomarker indicators, not a diagnosis.
Risk thresholds reflect the research team's November 2026 analysis and
should be checked against cited methods before final submission.
"""

# VISUAL GUIDE (view in GitHub): https://github.com/2305665Hr/MathProject/blob/main/visuals/02_risk_score.svg
# Diagram illustrates this module's existing logic; it does not affect calculations.

from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

MARKERS = {
    "risk_sbp": ("SBP_MEAN", ">=", 140.0),
    "risk_dbp": ("DBP_MEAN", ">=", 90.0),
    "risk_pulse": ("BPXPLS", ">=", 90.0),
    "risk_hba1c": ("LBXGH", ">=", 6.4),
    "risk_total_chol": ("LBXTC", ">=", 240.0),
    "risk_hdl": ("LBDHDD", "<", 40.0),
    "risk_albumin": ("LBXSAL", "<", 3.8),
}
CARDIO = ["risk_sbp", "risk_dbp", "risk_pulse"]
METABOLIC = ["risk_hba1c", "risk_total_chol", "risk_hdl"]
ALL = [*CARDIO, *METABOLIC, "risk_albumin"]
MODEL_FIELDS = [
    "RIDAGEYR", "RIAGENDR", "RIDRETH3", "EDUCATION_CLEAN",
    "PIR_CLEAN", "SMOKING_STATUS", "ACTIVITY_ANY_LISTED",
    "WTMEC2YR", "SDMVSTRA", "SDMVPSU",
]
# (adult N, complete N, partial N, masked high-risk albumin N, partial 2+ N)
REPORT = {
    "primary": (5704, 5031, 5035, 62, 912),
    "no_wbc": (5704, 5091, 5096, 0, 959),
    "include_pregnancy": (5769, 5065, 5069, 87, 919),
    "include_pregnancy_no_wbc": (5769, 5146, 5151, 0, 980),
}


def load_adults(root: Path, raw_dir: Path, input_csv: Path) -> pd.DataFrame:
    if input_csv.exists():
        adults = pd.read_csv(input_csv, low_memory=False)
        print(f"Using Step 01 output: {input_csv}")
    else:
        path = root / "01_data_cleaning.py"
        if not path.exists():
            raise FileNotFoundError(f"Neither {input_csv} nor {path} exists")
        spec = importlib.util.spec_from_file_location("step01", path)
        if spec is None or spec.loader is None:
            raise RuntimeError("Could not load Step 01")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        combined, _ = mod.load_and_merge(raw_dir, allow_five=False)
        cleaned = mod.add_clean_fields(combined)
        adults = cleaned.loc[cleaned["IS_ADULT_20PLUS"]].copy()
        print("Generated adult base in memory from the six original CSVs")
    needed = (
        {"SEQN", "RIDAGEYR", "RIDEXPRG", "LBXWBCSI", *MODEL_FIELDS}
        | {column for column, _, _ in MARKERS.values()}
    )
    missing = sorted(needed - set(adults.columns))
    if missing:
        raise ValueError(f"Missing required columns from Step 01: {missing}")
    if adults.SEQN.isna().any() or not adults.SEQN.is_unique:
        raise ValueError("SEQN must be unique and nonmissing")
    if pd.to_numeric(adults.RIDAGEYR, errors="coerce").lt(20).any():
        raise ValueError("Step 02 input must contain adults aged 20 or older")
    return adults.sort_values("SEQN").reset_index(drop=True)


def biomarker_flags(adults: pd.DataFrame) -> pd.DataFrame:
    flags = pd.DataFrame(index=adults.index)
    for name, (field, operation, cut_off) in MARKERS.items():
        values = pd.to_numeric(adults[field], errors="coerce")
        high = values.lt(cut_off) if operation == "<" else values.ge(cut_off)
        flags[name] = high.astype(float).where(values.notna())
    return flags


def calculate_scores(flags: pd.DataFrame) -> pd.DataFrame:
    cardiovascular_n = flags[CARDIO].notna().sum(axis=1)
    metabolic_n = flags[METABOLIC].notna().sum(axis=1)
    complete_ok = flags[ALL].notna().all(axis=1)
    partial_ok = (
        cardiovascular_n.ge(2) & metabolic_n.ge(2)
        & flags["risk_albumin"].notna()
    )
    complete = flags[ALL].sum(axis=1).where(complete_ok)
    cardiovascular_scaled = (
        3 * flags[CARDIO].sum(axis=1)
        / cardiovascular_n.replace(0, np.nan)
    )
    metabolic_scaled = (
        3 * flags[METABOLIC].sum(axis=1)
        / metabolic_n.replace(0, np.nan)
    )
    scaled = cardiovascular_scaled + metabolic_scaled + flags["risk_albumin"]
    # Explicit half-up rounding: e.g., 1.5 -> 2, not bankers rounding.
    partial = np.floor(scaled + 0.5).where(partial_ok).clip(0, 7)
    if not complete.loc[complete_ok].equals(partial.loc[complete_ok]):
        raise AssertionError("The two scoring approaches disagree on complete cases")
    return pd.DataFrame({
        "score_complete": complete,
        "score_partial": partial,
        "score_partial_raw": scaled.where(partial_ok),
        "risk3_complete": complete.clip(upper=2),
        "risk3_partial": partial.clip(upper=2),
        "eligible_complete": complete_ok,
        "eligible_partial": partial_ok,
        "cardiovascular_n_observed": cardiovascular_n,
        "metabolic_n_observed": metabolic_n,
    }, index=flags.index)


def main() -> None:
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="NHANES seven-biomarker risk score")
    parser.add_argument("--raw-dir", type=Path, default=root)
    parser.add_argument("--input", type=Path, default=root / "data/processed/nhanes_adults_20plus.csv")
    parser.add_argument("--output", type=Path, default=root / "data/processed/nhanes_scored.csv")
    parser.add_argument("--strict-report-check", action="store_true",
                        help="Error if summary figures differ from November 24 report")
    args = parser.parse_args()

    adults = load_adults(root, args.raw_dir, args.input)
    flags = biomarker_flags(adults)
    result = pd.concat([adults, flags], axis=1)
    result["IS_CONFIRMED_PREGNANT"] = result["RIDEXPRG"].eq(1)
    covariate_ok = result[MODEL_FIELDS].notna().all(axis=1)
    covariate_ok &= pd.to_numeric(result.WTMEC2YR, errors="coerce").gt(0)
    result["eligible_model_covariates"] = covariate_ok

    cases = [
        ("primary", True, True),
        ("no_wbc", True, False),
        ("include_pregnancy", False, True),
        ("include_pregnancy_no_wbc", False, False),
    ]
    print("Scenario                       Adults Complete Partial Albumin_masked Partial_2plus")
    warnings = []
    for label, exclude_pregnancy, apply_wbc in cases:
        in_scope = (
            ~result.IS_CONFIRMED_PREGNANT
            if exclude_pregnancy else pd.Series(True, index=result.index)
        )
        filtered = flags.copy()
        masked = (
            in_scope
            & pd.to_numeric(result.LBXWBCSI, errors="coerce").gt(10)
            & filtered.risk_albumin.eq(1)
        ) if apply_wbc else pd.Series(False, index=result.index)
        filtered.loc[masked, "risk_albumin"] = np.nan
        scores = calculate_scores(filtered)
        result[f"{label}_in_scenario"] = in_scope
        result[f"{label}_albumin_masked"] = masked
        for field in [
            "score_complete", "score_partial", "score_partial_raw",
            "risk3_complete", "risk3_partial",
        ]:
            result[f"{label}_{field}"] = scores[field].where(in_scope)
        for field in ["eligible_complete", "eligible_partial"]:
            result[f"{label}_{field}"] = scores[field] & in_scope
            result[f"{label}_model_{field}"] = (
                result[f"{label}_{field}"] & result.eligible_model_covariates
            )
        count = (
            int(in_scope.sum()),
            int(result[f"{label}_eligible_complete"].sum()),
            int(result[f"{label}_eligible_partial"].sum()),
            int(masked.sum()),
            int(result[f"{label}_risk3_partial"].eq(2).sum()),
        )
        print(f"{label:29s} {str(count)}")
        if count != REPORT[label]:
            warnings.append(f"{label}: observed {count}, report {REPORT[label]}")

    model_counts = (
        int(result.primary_model_eligible_partial.sum()),
        int(result.primary_model_eligible_complete.sum()),
    )
    print(f"Primary regression sample: partial={model_counts[0]}, complete={model_counts[1]}")
    if model_counts != (4645, 4641):
        warnings.append(f"model: observed {model_counts}, report (4645, 4641)")
    # The November 24 report contains a small 0/1 distribution discrepancy:
    # the currently implemented cut-offs give complete 0=2453, 1=1667
    # rather than the report's 2455,1665. Do not silently alter records.
    complete_0 = int(result.primary_risk3_complete.eq(0).sum())
    complete_1 = int(result.primary_risk3_complete.eq(1).sum())
    if (complete_0, complete_1) != (2455, 1665):
        print(f"NOTE: Complete score 0/1 counts={complete_0}/{complete_1}; "
              "November 24 report says 2455/1665. Review BP/threshold rules.")

    if warnings:
        for warning in warnings:
            print("WARNING:", warning)
        if args.strict_report_check:
            raise AssertionError("Scoring differs from the report; output not saved")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.output, index=False)
    print(f"Saved {len(result):,} adults to {args.output}")


if __name__ == "__main__":
    main()
