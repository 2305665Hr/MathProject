"""Adapt the Step 02 primary risk scenario to the statistical model schema."""

# VISUAL GUIDE (view in GitHub): https://github.com/2305665Hr/MathProject/blob/main/visuals/03_prepare_scores.svg
# Diagram illustrates this module's existing logic; it does not affect calculations.


from __future__ import annotations

import numpy as np
import pandas as pd


RAW_PARTIAL_SCORE = "primary_score_partial_raw"
STRATEGIES = ("complete", "partial")
SCORE_COLUMNS = [
    f"primary_{field}_{strategy}"
    for strategy in STRATEGIES
    for field in ("score", "risk3", "eligible", "model_eligible")
]
REQUIRED_COLUMNS = {
    "SEQN",
    "RIDAGEYR",
    "RIAGENDR",
    "RIDRETH3",
    "EDUCATION_CLEAN",
    "PIR_CLEAN",
    "SMOKING_STATUS",
    "ACTIVITY_ANY_LISTED",
    "WTMEC2YR",
    "SDMVSTRA",
    "SDMVPSU",
    "primary_in_scenario",
    RAW_PARTIAL_SCORE,
    *SCORE_COLUMNS,
}


def read_flag(data: pd.DataFrame, column: str) -> pd.Series:
    """Parse the Boolean fields from a Step 02 CSV without treating NA as false."""
    text = data[column].astype("string").str.strip().str.lower()
    flag = text.map(
        {"true": True, "false": False, "1": True, "0": False, "1.0": True, "0.0": False}
    )
    if flag.isna().any():
        raise ValueError(f"Step 02 flag {column} must contain only True or False.")
    return flag.astype(bool)


def read_number(data: pd.DataFrame, column: str) -> pd.Series:
    """Preserve missing observations and reject invalid published score values."""
    number = pd.to_numeric(data[column], errors="coerce")
    if (data[column].notna() & ~np.isfinite(number).fillna(False)).any():
        raise ValueError(f"Step 02 column {column} must contain finite numbers or be blank.")
    return number


def prepare_scores(scored: pd.DataFrame) -> pd.DataFrame:
    """Use Step 02 scores, groups and flags without recalculating biomarkers."""
    if scored.columns.has_duplicates:
        raise ValueError("Duplicate column names in the Step 02 input.")
    if RAW_PARTIAL_SCORE not in scored:
        raise ValueError(
            f"Missing Step 02 column {RAW_PARTIAL_SCORE}. "
            "Re-run the latest 02_risk_score_construction.py to export the unrounded score."
        )
    missing = REQUIRED_COLUMNS - set(scored.columns)
    if missing:
        raise ValueError("Missing Step 02 columns: " + ", ".join(sorted(missing)))

    seqn = read_number(scored, "SEQN")
    if seqn.isna().any() or seqn.le(0).any() or seqn.mod(1).ne(0).any():
        raise ValueError("Step 02 SEQN must contain positive integer participant IDs.")
    if not seqn.is_unique:
        raise ValueError("Duplicate SEQN values in the Step 02 input.")

    in_scope = read_flag(scored, "primary_in_scenario")
    if not in_scope.any():
        raise ValueError("Step 02 contains no participants in the primary scenario.")
    numeric_scores = {
        name: read_number(scored, name)
        for name in [RAW_PARTIAL_SCORE, *[c for c in SCORE_COLUMNS if "eligible" not in c]]
    }
    for strategy in STRATEGIES:
        score = numeric_scores[f"primary_score_{strategy}"]
        group = numeric_scores[f"primary_risk3_{strategy}"]
        eligible = read_flag(scored, f"primary_eligible_{strategy}")
        if (
            not eligible.eq(score.notna()).all()
            or not eligible.eq(group.notna()).all()
            or (eligible & ~in_scope).any()
        ):
            raise ValueError(f"Step 02 {strategy} eligibility, score and risk group disagree.")
        valid = score.loc[eligible]
        if (
            not valid.between(0, 7).all()
            or valid.mod(1).ne(0).any()
            or not group.loc[eligible].eq(valid.clip(upper=2)).all()
        ):
            raise ValueError(f"Step 02 {strategy} score and 0/1/2+ risk group disagree.")

    raw_partial = numeric_scores[RAW_PARTIAL_SCORE]
    rounded_partial = numeric_scores["primary_score_partial"]
    if (
        not raw_partial.notna().eq(rounded_partial.notna()).all()
        or not raw_partial.dropna().between(0, 7).all()
        or not np.floor(raw_partial.dropna() + 0.5).eq(rounded_partial.dropna()).all()
    ):
        raise ValueError("The Step 02 unrounded and rounded partial scores disagree.")

    raw = scored.loc[in_scope]
    data = pd.DataFrame(index=raw.index)
    data["SEQN"] = seqn.loc[in_scope].astype("int64")
    data["Age"] = read_number(raw, "RIDAGEYR")
    if not data["Age"].ge(20).fillna(False).all():
        raise ValueError("The Step 02 primary scenario must contain only adults aged 20+.")
    data["Sex"] = read_number(raw, "RIAGENDR").map({1: "Male", 2: "Female"})
    data["Race/ethnicity"] = read_number(raw, "RIDRETH3").map(
        {
            1: "Mexican American",
            2: "Other Hispanic",
            3: "NH White",
            4: "NH Black",
            6: "NH Asian",
            7: "Other/multiracial",
        }
    )
    data["Education"] = read_number(raw, "EDUCATION_CLEAN").map(
        {
            1: "<9th grade",
            2: "9–11th grade",
            3: "High school/GED",
            4: "Some college/AA",
            5: "College graduate+",
        }
    )
    pir = read_number(raw, "PIR_CLEAN")
    data["PIR"] = pir.where(pir.between(0, 5))
    data["Income (PIR)"] = pd.cut(
        data["PIR"],
        [-0.00001, 1, 2, 3, 4, 5, np.inf],
        labels=["<1", "1–<2", "2–<3", "3–<4", "4–<5", "5+"],
        right=False,
    ).astype(object)
    data["Smoking"] = raw["SMOKING_STATUS"].where(
        raw["SMOKING_STATUS"].isin(["Never", "Former", "Current"])
    )
    data["Listed activity"] = read_number(raw, "ACTIVITY_ANY_LISTED").map(
        {0: "None listed", 1: "Any listed"}
    )
    weight = read_number(raw, "WTMEC2YR")
    data["wt"] = weight.where(weight.gt(0))
    data["strata"] = read_number(raw, "SDMVSTRA")
    data["psu"] = read_number(raw, "SDMVPSU")
    data["score_partial_raw"] = raw_partial.loc[in_scope]
    data["score_complete"] = numeric_scores["primary_score_complete"].loc[in_scope]
    data["score_partial_rounded"] = rounded_partial.loc[in_scope]

    model_covariates = [
        "Age",
        "Sex",
        "Race/ethnicity",
        "Education",
        "Income (PIR)",
        "Smoking",
        "Listed activity",
        "wt",
        "strata",
        "psu",
    ]
    covariate_complete = data[model_covariates].notna().all(axis=1)
    for strategy in STRATEGIES:
        group = numeric_scores[f"primary_risk3_{strategy}"].loc[in_scope]
        model_eligible = read_flag(scored, f"primary_model_eligible_{strategy}")
        if (
            model_eligible.loc[~in_scope].any()
            or not model_eligible.loc[in_scope].eq(covariate_complete & group.notna()).all()
        ):
            raise ValueError(f"Step 02 {strategy} model eligibility disagrees with model inputs.")
        data[f"group_{strategy}"] = group.map({0: "0", 1: "1", 2: "2+"})
        data[f"any_{strategy}"] = group.gt(0).astype(float).where(group.notna())

    return data.reset_index(drop=True)
