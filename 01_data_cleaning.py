#!/usr/bin/env python3
"""Prepare the NHANES 2013–2014 participant data.

Run from the repository root:
    python 01_data_cleaning.py --raw-dir .

The default input folder is data/raw/. The script saves a full dataset, an
adult subset and three audit CSVs in data/processed/. Pregnancy and WBC
exclusions and risk scoring belong to the next step.
"""

# VISUAL GUIDE (view in GitHub): https://github.com/2305665Hr/MathProject/blob/main/visuals/01_data_cleaning.svg
# Diagram illustrates this module's existing logic; it does not affect calculations.

from __future__ import annotations

import argparse
import hashlib
import warnings
from pathlib import Path

import numpy as np
import pandas as pd


# Columns used by the analysis and audit outputs.
SBP_COLUMNS = [f"BPXSY{i}" for i in range(1, 5)]
DBP_COLUMNS = [f"BPXDI{i}" for i in range(1, 5)]
ACTIVITY_COLUMNS = ["PAQ605", "PAQ620", "PAQ650", "PAQ665"]
COLUMNS = {
    "demographic": [
        "RIDAGEYR", "RIDSTATR", "RIAGENDR", "RIDRETH1", "RIDRETH3",
        "RIDEXPRG", "DMDEDUC2", "INDFMPIR", "WTINT2YR", "WTMEC2YR",
        "SDMVSTRA", "SDMVPSU",
    ],
    "examination": [
        "BMXBMI", "BMXWAIST", "BMXHT", "BMXWT", "BPXPLS", "BPXCHR",
        *SBP_COLUMNS, *DBP_COLUMNS,
    ],
    "laboratory": ["LBXSAL", "LBXTC", "LBDHDD", "LBXGH", "LBXWBCSI"],
    "questionnaire": ["SMQ020", "SMQ040", *ACTIVITY_COLUMNS],
    "dietary": ["DR1TKCAL", "DR1TPROT", "DR1TTFAT", "DR1TCARB", "WTDRD1"],
    "medication": ["RXDUSE", "RXDCOUNT"],
}
REQUIRED = {
    "demographic": {
        "RIDAGEYR", "RIAGENDR", "RIDRETH3", "RIDEXPRG", "DMDEDUC2",
        "INDFMPIR", "WTMEC2YR", "SDMVSTRA", "SDMVPSU",
    },
    "examination": {"BPXPLS", *SBP_COLUMNS, *DBP_COLUMNS},
    "laboratory": set(COLUMNS["laboratory"]),
    "questionnaire": set(COLUMNS["questionnaire"]),
    "dietary": {"DR1TKCAL", "WTDRD1"},
    "medication": {"RXDUSE"},
}
SOURCE_SIGNATURES = {
    "demographic": {"RIDAGEYR", "RIAGENDR", "SDMVPSU"},
    "examination": {"BPXSY1", "BPXDI1", "BPXPLS"},
    "laboratory": {"LBXSAL", "LBXGH", "LBXWBCSI"},
    "questionnaire": {"SMQ020", "PAQ605", "PAQ665"},
    "dietary": {"DR1TKCAL", "WTDRD1"},
}
NUMERIC_COLUMNS = {column for columns in COLUMNS.values() for column in columns}


def read_source(path: Path) -> pd.DataFrame:
    try:
        data = pd.read_csv(path, low_memory=False, encoding="utf-8")
    except UnicodeDecodeError:
        # The medication file contains some drug names encoded in Latin-1.
        warnings.warn(f"{path.name}: decoding with Latin-1")
        data = pd.read_csv(path, low_memory=False, encoding="latin-1")

    data.columns = data.columns.str.strip().str.upper()
    if data.columns.has_duplicates:
        raise ValueError(f"{path.name}: duplicated CSV headers")
    if "SEQN" not in data:
        raise ValueError(f"{path.name}: missing participant ID (SEQN)")

    ids = pd.to_numeric(data["SEQN"], errors="coerce")
    if not np.isfinite(ids).all() or (ids <= 0).any() or (ids % 1 != 0).any():
        raise ValueError(f"{path.name}: SEQN must contain positive integers")
    data["SEQN"] = ids.astype("int64")
    return data


def identify_role(filename: str, columns: set[str]) -> str:
    matches = [role for role, signature in SOURCE_SIGNATURES.items() if signature <= columns]
    if "RXDUSE" in columns and {"RXDCOUNT", "RXDDRUG"} & columns:
        matches.append("medication")
    if len(matches) != 1:
        raise ValueError(f"{filename}: expected one NHANES source type, found {matches}")
    return matches[0]


def first_consistent_numeric(series: pd.Series, field: str) -> float:
    values = pd.to_numeric(series, errors="coerce").dropna().unique()
    if len(values) > 1:
        raise ValueError(f"Medication file has inconsistent {field} values for a SEQN")
    return float(values[0]) if len(values) else np.nan


def summarise_prescriptions(data: pd.DataFrame) -> pd.DataFrame:
    """Reduce the drug-level RXQ_RX file to one row per person."""
    summaries = {
        "RX_RECORD_ROWS": ("SEQN", "size"),
        "RXDUSE": ("RXDUSE", lambda values: first_consistent_numeric(values, "RXDUSE")),
    }
    if "RXDCOUNT" in data:
        summaries["RXDCOUNT"] = (
            "RXDCOUNT", lambda values: first_consistent_numeric(values, "RXDCOUNT")
        )
    # RXDCOUNT is the reported drug count. RX_RECORD_ROWS records source rows.
    return data.groupby("SEQN", sort=False).agg(**summaries).reset_index()


def load_and_merge(
    raw_dir: Path, allow_five: bool, verify_known_five: bool = False
) -> tuple[pd.DataFrame, pd.DataFrame]:
    paths = sorted(raw_dir.glob("*.csv"))
    roles = list(COLUMNS)
    if allow_five:
        roles.remove("medication")
    if len(paths) != len(roles):
        raise ValueError(f"Expected {len(roles)} original CSVs in {raw_dir}; found {len(paths)}")

    sources = {}
    audit = {}
    for path in paths:
        data = read_source(path)
        role = identify_role(path.name, set(data.columns))
        if role in sources:
            raise ValueError(f"{path.name}: repeated {role} source")
        missing = REQUIRED[role] - set(data.columns)
        if missing:
            raise ValueError(f"{path.name}: missing required columns {sorted(missing)}")

        duplicate_ids = int(data["SEQN"].duplicated().sum())
        if duplicate_ids and role != "medication":
            raise ValueError(f"{path.name}: {duplicate_ids} repeated SEQN rows")

        audit[role] = describe_source(path, role, data, duplicate_ids, verify_known_five)
        if role == "medication":
            sources[role] = summarise_prescriptions(data)
        else:
            fields = ["SEQN", *[name for name in COLUMNS[role] if name in data]]
            sources[role] = data[fields].copy()
        print(f"{path.name}: {len(data):,} source rows ({role})")

    missing_roles = set(roles) - sources.keys()
    if missing_roles:
        raise ValueError(f"Missing required NHANES sources: {sorted(missing_roles)}")

    # Start with everyone in the demographic file. Missing measurements stay blank.
    participants = sources["demographic"].copy()
    for role in roles:
        source = sources[role]
        matched = participants["SEQN"].isin(source["SEQN"]).sum()
        audit[role]["matched_demographic_participants"] = float(matched)
        audit[role]["unmatched_demographic_participants"] = float(len(participants) - matched)
        if role == "demographic":
            continue
        overlap = (set(participants.columns) & set(source.columns)) - {"SEQN"}
        if overlap:
            raise ValueError(f"{role}: unexpected overlapping columns {sorted(overlap)}")
        participants = participants.merge(source, on="SEQN", how="left", validate="one_to_one")

    return participants, pd.DataFrame(audit.values())


def mean_bp(row: np.ndarray, is_diastolic: bool) -> tuple[float, float, int]:
    """Return the GitHub-rule mean, the mean of all usable values, and their count."""
    readings = np.asarray(row, dtype=float)
    usable = np.isfinite(readings) & (readings >= 0 if is_diastolic else readings > 0)
    if is_diastolic and np.any(usable & (readings > 0)):
        # Exclude zeros when there is at least one positive diastolic reading.
        usable &= readings > 0
    values = readings[usable]
    if len(values) == 0:
        return np.nan, np.nan, 0

    # The GitHub rule omits slot 1 when it is usable and there is another reading.
    averaged = values[1:] if usable[0] and len(values) > 1 else values
    return float(averaged.mean()), float(values.mean()), len(values)


def add_bp_means(data: pd.DataFrame) -> None:
    for fields, name, is_diastolic in [
        (SBP_COLUMNS, "SBP_MEAN", False), (DBP_COLUMNS, "DBP_MEAN", True)
    ]:
        readings = data.reindex(columns=fields).apply(pd.to_numeric, errors="coerce")
        summaries = [mean_bp(row, is_diastolic) for row in readings.to_numpy(dtype=float)]
        columns = [name, f"{name}_ALL_VALID", f"{name}_N_READINGS"]
        data[columns] = pd.DataFrame(summaries, index=data.index, columns=columns)


def add_clean_fields(data: pd.DataFrame) -> pd.DataFrame:
    for column in sorted(NUMERIC_COLUMNS.intersection(data.columns)):
        raw = data[column]
        numeric = pd.to_numeric(raw, errors="coerce")
        if (raw.notna() & numeric.isna()).any():
            raise ValueError(f"{column}: expected numeric values")
        data[column] = numeric

    data["IS_ADULT_20PLUS"] = data["RIDAGEYR"].ge(20).fillna(False)
    data["IS_CONFIRMED_PREGNANT"] = data["RIDEXPRG"].eq(1).fillna(False)
    education = data["DMDEDUC2"]
    data["EDUCATION_CLEAN"] = education.where(education.isin([1, 2, 3, 4, 5]))
    data["PIR_CLEAN"] = data["INDFMPIR"].where(data["INDFMPIR"].ge(0))

    ever_smoked = data["SMQ020"].eq(1)
    smoking_frequency = data["SMQ040"]
    smoking = pd.Series(pd.NA, index=data.index, dtype="string")
    smoking.loc[data["SMQ020"].eq(2)] = "Never"
    smoking.loc[ever_smoked & smoking_frequency.eq(3)] = "Former"
    smoking.loc[ever_smoked & smoking_frequency.isin([1, 2])] = "Current"
    data["SMOKING_STATUS"] = smoking

    activity_answers = data[ACTIVITY_COLUMNS]
    activity = pd.Series(pd.NA, index=data.index, dtype="Int64")
    activity.loc[activity_answers.eq(1).any(axis=1)] = 1
    activity.loc[activity_answers.eq(2).all(axis=1)] = 0
    data["ACTIVITY_ANY_LISTED"] = activity

    data["WBC_1000_PER_UL"] = data["LBXWBCSI"]
    add_bp_means(data)
    return data


def write_outputs(data: pd.DataFrame, manifest: pd.DataFrame, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    participants = data.sort_values("SEQN").reset_index(drop=True)
    if not participants["SEQN"].is_unique:
        raise AssertionError("Non-unique SEQN in the cleaned data")

    adults = participants.loc[participants["IS_ADULT_20PLUS"]]
    participants.to_csv(out_dir / "nhanes_cleaned.csv", index=False)
    adults.to_csv(out_dir / "nhanes_adults_20plus.csv", index=False)
    manifest.to_csv(out_dir / "source_manifest_sha256.csv", index=False)

    audit = {
        "demographic_participants": len(participants),
        "adults_20plus": len(adults),
        "confirmed_pregnant_adults": int(adults["IS_CONFIRMED_PREGNANT"].sum()),
        "adults_excluding_confirmed_pregnancy": int((~adults["IS_CONFIRMED_PREGNANT"]).sum()),
        "adult_missing_wbc": int(adults["LBXWBCSI"].isna().sum()),
        "adult_missing_PIR": int(adults["PIR_CLEAN"].isna().sum()),
        "adult_missing_activity": int(adults["ACTIVITY_ANY_LISTED"].isna().sum()),
    }
    pd.DataFrame(audit.items(), columns=["metric", "count"]).to_csv(
        out_dir / "cleaning_audit.csv", index=False
    )

    fields = [
        "LBXSAL", "LBXTC", "LBDHDD", "LBXGH", "LBXWBCSI", "BPXPLS",
        "SBP_MEAN", "DBP_MEAN", "EDUCATION_CLEAN", "PIR_CLEAN",
        "SMOKING_STATUS", "ACTIVITY_ANY_LISTED",
    ]
    missing = adults[fields].isna()
    summary = pd.DataFrame({
        "variable": fields,
        "adult_n": len(adults),
        "missing_n": missing.sum().to_numpy(),
        "missing_pct": missing.mean().mul(100).round(4).to_numpy(),
    })
    summary.to_csv(out_dir / "missingness_summary.csv", index=False)

    print(f"Saved {len(participants):,} participants and {len(adults):,} adults to {out_dir}")


# File provenance. The reference values identify five previously shared exports.
KNOWN_FIVE_SHA256 = {
    "demographic.csv": "0b261c8cb09b947ed8acfb79b1c10c63bdbf86091c0fd9cb5a930d78e43ad87f",
    "examination.csv": "8f687a309b8380fad7e5e2eb58550dbc2c7f75864019e717d5839775a6922abd",
    "labs.csv": "638d9601cc7041260921338c9ee0cbd40257626392a690019c225f0fc2103930",
    "diet.csv": "2877e514f96aa731b59404e872ec58aebed7ef894f27f4bf5b6c97e6ac315d12",
    "questionnaire.csv": "e175e9361f1049c87fbf15932e55214dbef8a1c8ffb252ebe0ca9d7d5fdcde3f",
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def describe_source(
    path: Path, role: str, data: pd.DataFrame, duplicate_ids: int, strict: bool
) -> dict:
    fingerprint = sha256(path)
    reference = KNOWN_FIVE_SHA256.get(path.name)
    matches_reference = fingerprint == reference if reference else None
    if matches_reference is False:
        message = f"{path.name}: file differs from the previously shared export"
        if strict:
            raise ValueError(message)
        warnings.warn(message)
    return {
        "source_file": path.name,
        "identified_role": role,
        "bytes": path.stat().st_size,
        "sha256": fingerprint,
        "previously_shared_hash_match": matches_reference,
        "source_rows": len(data),
        "unique_seqn": data["SEQN"].nunique(),
        "repeated_seqn_rows": duplicate_ids,
        "source_columns": len(data.columns),
    }


def main() -> None:
    project = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="Prepare NHANES 2013–2014 data and audit CSVs.")
    parser.add_argument("--raw-dir", type=Path, default=project / "data" / "raw")
    parser.add_argument("--out-dir", type=Path, default=project / "data" / "processed")
    parser.add_argument("--allow-five-for-validation", action="store_true",
                        help="Validate the five core sources without the medication CSV")
    parser.add_argument("--verify-known-five", action="store_true",
                        help="Require known filenames to match their reference file fingerprints")
    args = parser.parse_args()
    if not args.raw_dir.is_dir():
        parser.error(f"Raw CSV directory not found: {args.raw_dir}")

    data, manifest = load_and_merge(args.raw_dir, args.allow_five_for_validation, args.verify_known_five)
    write_outputs(add_clean_fields(data), manifest, args.out_dir)


if __name__ == "__main__":
    main()
