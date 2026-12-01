#!/usr/bin/env python3
"""NHANES 2013–2014 | Step 01: data preparation, no analytical exclusions.

Repository layout:
    data/raw/        Exactly six ORIGINAL .csv inputs (do not include derived CSVs)
    data/processed/  Generated outputs and source verification manifest

Run from repository root:
    python 01_data_cleaning.py

If the six CSVs are in the repository root (not data/raw):
    python 01_data_cleaning.py --raw-dir .

Optional local check when only the five previously shared CSVs are available:
    python 01_data_cleaning.py --allow-five-for-validation

The default requires exactly six original CSV files. The five previously
received components are DEMOGRAPHIC, EXAMINATION, LABORATORY, QUESTIONNAIRE
and DIETARY. This implementation expects a sixth RXQ_RX prescription file.
If the sixth GitHub CSV is of a different type, the script intentionally
stops rather than silently ignoring or incorrectly merging its rows.

Does NOT remove pregnant participants, apply a WBC screen, apply biomarker
thresholds, impute marker values, or drop records for complete-covariate models.
These steps belong to downstream scoring and sensitivity analysis.

Official documentation:
    https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/DEMO_H.htm
    https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/BPX_H.htm
    https://wwwn.cdc.gov/nchs/data/nhanes/public/2013/manuals/Phys_Exam_Manual_2013.pdf
    https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/CBC_H.htm
    https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/RXQ_RX_H.htm
"""
from __future__ import annotations

import argparse
import hashlib
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

# Variables retained for the seven-marker score, NHANES survey design, and
# covariate / sensitivity analyses. Raw CSVs are never modified.
COLUMNS = {
    "demographic": [
        "RIDAGEYR", "RIDSTATR", "RIAGENDR", "RIDRETH1", "RIDRETH3",
        "RIDEXPRG", "DMDEDUC2", "INDFMPIR", "WTINT2YR", "WTMEC2YR",
        "SDMVSTRA", "SDMVPSU",
    ],
    "examination": [
        "BMXBMI", "BMXWAIST", "BMXHT", "BMXWT", "BPXPLS", "BPXCHR",
        *[f"BPXSY{i}" for i in range(1, 5)],
        *[f"BPXDI{i}" for i in range(1, 5)],
    ],
    "laboratory": ["LBXSAL", "LBXTC", "LBDHDD", "LBXGH", "LBXWBCSI"],
    "questionnaire": ["SMQ020", "SMQ040", "PAQ605", "PAQ620", "PAQ650", "PAQ665"],
    "dietary": ["DR1TKCAL", "DR1TPROT", "DR1TTFAT", "DR1TCARB", "WTDRD1"],
    "medication": ["RXDUSE", "RXDCOUNT"],
}
REQUIRED = {
    "demographic": {"RIDAGEYR", "RIAGENDR", "RIDEXPRG", "DMDEDUC2", "INDFMPIR", "WTMEC2YR", "SDMVSTRA", "SDMVPSU"},
    "examination": {"BPXPLS", "BPXSY1", "BPXSY2", "BPXSY3", "BPXDI1", "BPXDI2", "BPXDI3"},
    "laboratory": {"LBXSAL", "LBXTC", "LBDHDD", "LBXGH", "LBXWBCSI"},
    "questionnaire": {"SMQ020", "SMQ040", "PAQ605", "PAQ620", "PAQ650", "PAQ665"},
    "dietary": {"DR1TKCAL", "WTDRD1"},
    "medication": {"RXDUSE"},
}
SOURCE_SIGNATURES = {
    "demographic": {"RIDAGEYR", "RIAGENDR", "SDMVPSU"},
    "examination": {"BPXSY1", "BPXDI1", "BPXPLS"},
    "laboratory": {"LBXSAL", "LBXGH", "LBXWBCSI"},
    "questionnaire": {"SMQ020", "PAQ605", "PAQ665"},
    "dietary": {"DR1TKCAL", "WTDRD1"},
    "medication": {"RXDUSE", "RXDCOUNT"},
}
MANDATORY_ROLES = {"demographic", "examination", "laboratory", "questionnaire", "dietary"}

# SHA-256 of the five exact raw files previously shared in this conversation.
# These are reference BYTES, not official CDC checksums. The sixth file is
# unavailable for verification here, so no sixth hash is manufactured.
KNOWN_FIVE_SHA256 = {
    "demographic.csv": "0b261c8cb09b947ed8acfb79b1c10c63bdbf86091c0fd9cb5a930d78e43ad87f",
    "examination.csv": "8f687a309b8380fad7e5e2eb58550dbc2c7f75864019e717d5839775a6922abd",
    "labs.csv": "638d9601cc7041260921338c9ee0cbd40257626392a690019c225f0fc2103930",
    "diet.csv": "2877e514f96aa731b59404e872ec58aebed7ef894f27f4bf5b6c97e6ac315d12",
    "questionnaire.csv": "e175e9361f1049c87fbf15932e55214dbef8a1c8ffb252ebe0ca9d7d5fdcde3f",
}



def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_source(path: Path) -> pd.DataFrame:
    # Medication exports can contain non-UTF-8 characters in drug names.
    # Keep the original raw bytes intact; only decoded data are processed.
    try:
        df = pd.read_csv(path, low_memory=False, encoding="utf-8")
    except UnicodeDecodeError:
        warnings.warn(f"{path.name}: non-UTF-8 source; decoding with latin-1 fallback")
        df = pd.read_csv(path, low_memory=False, encoding="latin-1")
    df.columns = [str(name).strip().upper() for name in df.columns]
    if df.columns.duplicated().any():
        raise ValueError(f"{path.name}: duplicated CSV headers")
    if "SEQN" not in df:
        raise ValueError(f"{path.name}: missing SEQN; file may not be person-linked NHANES")
    seqn = pd.to_numeric(df["SEQN"], errors="coerce")
    if seqn.isna().any() or not np.isfinite(seqn.to_numpy()).all():
        raise ValueError(f"{path.name}: missing/non-numeric SEQN")
    if (seqn <= 0).any() or (seqn % 1 != 0).any():
        raise ValueError(f"{path.name}: SEQN must contain positive integers")
    df["SEQN"] = seqn.astype("int64")
    return df


def identify_role(filename: str, columns: set[str]) -> str:
    matched = [role for role, signature in SOURCE_SIGNATURES.items() if signature <= columns]
    # Some RXQ_RX extracts have RXDUSE + RXDDRUG, but not RXDCOUNT.
    if {"RXDUSE", "RXDDRUG"} <= columns and "medication" not in matched:
        matched.append("medication")
    if len(matched) != 1:
        raise ValueError(
            f"{filename}: cannot uniquely identify source type (matched {matched}). "
            "Check that the file is an original NHANES extract, and confirm "
            "the sixth file is RXQ_RX prescription medication data."
        )
    return matched[0]


def first_consistent_numeric(series: pd.Series, field: str) -> float:
    nonmissing = pd.to_numeric(series, errors="coerce").dropna().unique()
    if len(nonmissing) > 1:
        raise ValueError(f"Medication file has inconsistent {field} values for a SEQN")
    return float(nonmissing[0]) if len(nonmissing) else np.nan


def summarise_prescriptions(df: pd.DataFrame) -> pd.DataFrame:
    # CDC documents RXQ_RX as drug-level: SEQN is NOT unique. Use RXDCOUNT
    # (NCHS-derived count) rather than counting rows as number of medicines.
    # RXDUSE=2 means no prescription reported; missing rows do NOT imply no use.
    out = df.groupby("SEQN", sort=False).agg(
        RX_RECORD_ROWS=("SEQN", "size"),
        RXDUSE=("RXDUSE", lambda s: first_consistent_numeric(s, "RXDUSE")),
    ).reset_index()
    if "RXDCOUNT" in df:
        count = df.groupby("SEQN", sort=False)["RXDCOUNT"].agg(
            lambda s: first_consistent_numeric(s, "RXDCOUNT")
        ).rename("RXDCOUNT").reset_index()
        out = out.merge(count, on="SEQN", validate="one_to_one")
    return out


def load_and_merge(raw_dir: Path, allow_five: bool, verify_known_five: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
    paths = sorted(raw_dir.glob("*.csv"))
    expected_n = 5 if allow_five else 6
    if len(paths) != expected_n:
        raise ValueError(
            f"Expected exactly {expected_n} source CSVs, found {len(paths)} in {raw_dir}. "
            "Do not put generated/derived CSVs in data/raw/."
        )
    files: dict[str, pd.DataFrame] = {}
    manifest = []
    for path in paths:
        df = read_source(path)
        role = identify_role(path.name, set(df.columns))
        if role in files:
            raise ValueError(f"Two CSVs identified as {role}. Remove duplicates/revisions.")
        missing = REQUIRED[role] - set(df.columns)
        if missing:
            raise ValueError(f"{path.name}: required {role} columns missing: {sorted(missing)}")
        duplicate_n = int(df["SEQN"].duplicated().sum())
        if role != "medication" and duplicate_n:
            raise ValueError(f"{path.name}: unexpected repeated SEQN ({duplicate_n} rows)")
        current_hash = sha256(path)
        reference_hash = KNOWN_FIVE_SHA256.get(path.name)
        hash_match = (current_hash == reference_hash) if reference_hash else None
        if reference_hash and not hash_match:
            message = (
                f"{path.name}: file bytes differ from the five CSVs earlier "
                "provided in this chat. Inspect the source rather than assuming "
                "it is identical."
            )
            if verify_known_five:
                raise ValueError(message)
            warnings.warn(message)
        manifest.append({
            "source_file": path.name, "identified_role": role,
            "bytes": path.stat().st_size, "sha256": current_hash,
            "previously_shared_hash_match": hash_match,
            "source_rows": len(df), "unique_seqn": df.SEQN.nunique(),
            "repeated_seqn_rows": duplicate_n, "source_columns": len(df.columns),
        })
        keep = ["SEQN"] + [name for name in COLUMNS[role] if name in df]
        files[role] = summarise_prescriptions(df) if role == "medication" else df[keep].copy()
        print(f"[OK] {role:13} {path.name:32} rows={len(df):,}, ids={df.SEQN.nunique():,}")
    if not MANDATORY_ROLES <= files.keys():
        raise ValueError(f"Missing required file types: {sorted(MANDATORY_ROLES - files.keys())}")
    if not allow_five and "medication" not in files:
        raise ValueError("Sixth CSV must be RXQ_RX medication data; none recognised")
    base = files["demographic"].copy()
    counts = []
    for role in ["examination", "laboratory", "questionnaire", "dietary", "medication"]:
        if role not in files:
            continue
        right = files[role]
        overlap = set(base.columns) & set(right.columns) - {"SEQN"}
        if overlap:
            raise ValueError(f"Unexpected overlapping variables between files: {sorted(overlap)}")
        left_size = len(base)
        matched = int(base.SEQN.isin(right.SEQN).sum())
        base = base.merge(right, how="left", on="SEQN", validate="one_to_one", sort=False)
        if len(base) != left_size or not base.SEQN.is_unique:
            raise AssertionError(f"Participant count changed when merging {role}")
        counts.append({"role": role, "matched_demographic_participants": matched,
                       "unmatched_demographic_participants": left_size - matched})
    manifest_df = pd.DataFrame(manifest)
    for entry in counts:
        idx = manifest_df.index[manifest_df.identified_role == entry["role"]][0]
        for key in ("matched_demographic_participants", "unmatched_demographic_participants"):
            manifest_df.loc[idx, key] = entry[key]
    manifest_df.loc[manifest_df.identified_role == "demographic", "matched_demographic_participants"] = len(base)
    manifest_df.loc[manifest_df.identified_role == "demographic", "unmatched_demographic_participants"] = 0
    return base, manifest_df


def mean_bp(row: np.ndarray, is_diastolic: bool) -> tuple[float, float, int]:
    """Return (project-method mean, all-valid mean, number of usable readings).

    For >1 usable readings, omit the first SCHEDULED reading if it is usable;
    otherwise retain later available readings. Keep sole usable reading.
    This rule matches the group's documented processing choice and is
    distinct from a possible 'first observed reading' interpretation.

    DBP zero: discard zero when any positive DBP exists; retain all-zero DBP.
    """
    vals = np.asarray(row, dtype="float64")
    valid = np.isfinite(vals) & (vals >= 0 if is_diastolic else vals > 0)
    if is_diastolic and np.any(valid & (vals > 0)):
        valid &= vals > 0
    idx = np.flatnonzero(valid)
    if not len(idx):
        return np.nan, np.nan, 0
    all_mean = float(np.mean(vals[idx]))
    # Exclude BPX*1 only if that scheduled reading is present, and if >1 usable.
    chosen = idx[idx != 0] if 0 in idx and len(idx) > 1 else idx
    return float(np.mean(vals[chosen])), all_mean, len(idx)


def add_bp_means(df: pd.DataFrame) -> None:
    for prefix, dest, is_diastolic in [
        ("BPXSY", "SBP_MEAN", False), ("BPXDI", "DBP_MEAN", True)
    ]:
        fields = [f"{prefix}{i}" for i in range(1, 5)]
        matrix = np.column_stack([
            pd.to_numeric(df[c], errors="coerce").to_numpy(dtype="float64")
            if c in df else np.full(len(df), np.nan) for c in fields
        ])
        values = [mean_bp(row, is_diastolic) for row in matrix]
        df[dest] = [v[0] for v in values]
        df[f"{dest}_ALL_VALID"] = [v[1] for v in values]
        df[f"{dest}_N_READINGS"] = [v[2] for v in values]


def add_clean_fields(df: pd.DataFrame) -> pd.DataFrame:
    numeric_fields = sorted(set(sum(COLUMNS.values(), [])) - {"SEQN"})
    for col in numeric_fields:
        if col not in df:
            continue
        original = df[col]
        converted = pd.to_numeric(original, errors="coerce")
        if (original.notna() & converted.isna()).any():
            raise ValueError(f"{col}: nonnumeric values found; check source coding")
        df[col] = converted
    df["IS_ADULT_20PLUS"] = df["RIDAGEYR"].ge(20).fillna(False)
    df["IS_CONFIRMED_PREGNANT"] = df["RIDEXPRG"].eq(1).fillna(False)
    # NHANES RIDEXPRG missing or 3 = unknown/not ascertained, NOT "no".
    df["EDUCATION_CLEAN"] = df["DMDEDUC2"].where(df["DMDEDUC2"].isin([1, 2, 3, 4, 5]))
    df["PIR_CLEAN"] = df["INDFMPIR"].where(df["INDFMPIR"].ge(0))
    df["SMOKING_STATUS"] = pd.Series(pd.NA, index=df.index, dtype="string")
    df.loc[df.SMQ020.eq(2), "SMOKING_STATUS"] = "Never"
    df.loc[df.SMQ020.eq(1) & df.SMQ040.eq(3), "SMOKING_STATUS"] = "Former"
    df.loc[df.SMQ020.eq(1) & df.SMQ040.isin([1, 2]), "SMOKING_STATUS"] = "Current"
    # One yes in the four listed work/recreation activities implies some activity;
    # all four explicit no responses imply none; otherwise leave unknown.
    activity = df[["PAQ605", "PAQ620", "PAQ650", "PAQ665"]]
    df["ACTIVITY_ANY_LISTED"] = pd.Series(pd.NA, index=df.index, dtype="Int64")
    df.loc[activity.eq(1).any(axis=1), "ACTIVITY_ANY_LISTED"] = 1
    df.loc[activity.eq(2).all(axis=1), "ACTIVITY_ANY_LISTED"] = 0
    df["WBC_1000_PER_UL"] = df["LBXWBCSI"]
    add_bp_means(df)
    return df


def write_outputs(df: pd.DataFrame, manifest: pd.DataFrame, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    complete = df.sort_values("SEQN").reset_index(drop=True)
    adult = complete.loc[complete.IS_ADULT_20PLUS].copy()
    if not complete.SEQN.is_unique or not adult.SEQN.is_unique:
        raise AssertionError("Non-unique SEQN in the output")
    complete.to_csv(out_dir / "nhanes_cleaned.csv", index=False)
    adult.to_csv(out_dir / "nhanes_adults_20plus.csv", index=False)
    manifest.to_csv(out_dir / "source_manifest_sha256.csv", index=False)
    base = adult.loc[~adult.IS_CONFIRMED_PREGNANT]
    audit = [
        ("demographic_participants", len(complete)),
        ("adults_20plus", len(adult)),
        ("confirmed_pregnant_adults", int(adult.IS_CONFIRMED_PREGNANT.sum())),
        ("adults_excluding_confirmed_pregnancy", len(base)),
        ("adult_missing_wbc", int(adult.LBXWBCSI.isna().sum())),
        ("adult_missing_PIR", int(adult.PIR_CLEAN.isna().sum())),
        ("adult_missing_activity", int(adult.ACTIVITY_ANY_LISTED.isna().sum())),
    ]
    pd.DataFrame(audit, columns=["metric", "count"]).to_csv(
        out_dir / "cleaning_audit.csv", index=False
    )
    check_cols = ["LBXSAL", "LBXTC", "LBDHDD", "LBXGH", "LBXWBCSI", "BPXPLS",
                  "SBP_MEAN", "DBP_MEAN", "EDUCATION_CLEAN", "PIR_CLEAN",
                  "SMOKING_STATUS", "ACTIVITY_ANY_LISTED"]
    stats = pd.DataFrame([
        {"variable": col, "adult_n": len(adult),
         "missing_n": int(adult[col].isna().sum()),
         "missing_pct": round(float(adult[col].isna().mean() * 100), 4)}
        for col in check_cols
    ])
    stats.to_csv(out_dir / "missingness_summary.csv", index=False)
    print("\nSTEP 01 COMPLETE (no pregnancy / WBC / biomarker filtering applied)")
    for metric, n in audit:
        print(f"{metric:41} {n:>6,}")
    print(f"Saved five output CSVs to: {out_dir.resolve()}")


def main() -> None:
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=here / "data" / "raw")
    parser.add_argument("--out-dir", type=Path, default=here / "data" / "processed")
    parser.add_argument("--allow-five-for-validation", action="store_true",
                        help="Only for validating against the five locally available original CSVs")
    parser.add_argument("--verify-known-five", action="store_true",
                        help="Fail when an exactly named known raw CSV differs in SHA-256")
    args = parser.parse_args()
    if not args.raw_dir.is_dir():
        parser.error(f"Raw CSV directory not found: {args.raw_dir}")
    df, manifest = load_and_merge(args.raw_dir, args.allow_five_for_validation,
                                  verify_known_five=args.verify_known_five)
    write_outputs(add_clean_fields(df), manifest, args.out_dir)


if __name__ == "__main__":
    main()