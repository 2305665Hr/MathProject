"""Run the NHANES statistics from the Step 02 scored participant CSV."""

# VISUAL GUIDE (view in GitHub): https://github.com/2305665Hr/MathProject/blob/main/visuals/05_run_statistics.svg
# Diagram illustrates this module's existing logic; it does not affect calculations.


from __future__ import annotations

import argparse
import json
import sys
from importlib.metadata import version
from pathlib import Path

import pandas as pd

from model_diagnostics import run_diagnostics
from prepare_scores import prepare_scores
from survey_models import (
    ADJUST,
    EDU,
    PIR,
    TESTS,
    SurveyLinearization,
    fit_binary,
    fit_linear,
    fit_ordinal,
    joint_test,
    make_dataset,
    model_sample,
    selected_rows,
    terms_table,
)

STATS_DIR = Path(__file__).resolve().parent
DEFAULT_INPUT = STATS_DIR.parent / "data" / "processed" / "nhanes_scored.csv"
TEST_COVARIATES = ["Education", "PIR_cat", "Sex", "Race", "Smoking", "Activity"]


def design_based_tests(data, design):
    rows = []
    for model, (formula, tested_terms, description) in TESTS.items():
        outcome = "score_partial_raw"
        covariates = [name for name in TEST_COVARIATES if name in formula]
        sample = selected_rows(data, [outcome, "Age_c", "Age_sq", *covariates])
        beta, cov, terms, _ = fit_linear(design, sample, outcome, formula)
        result = joint_test(
            beta, cov, terms, tested_terms, design.df, model, len(sample), "partial"
        )
        if result["error"]:
            raise ValueError(f"{model}: {result['error']}")
        rows.append(
            {**result, "description": description, "outcome": "continuous partial raw score"}
        )
    return pd.DataFrame(rows)


def regression_results(data, design):
    coefficients = []
    fits = []
    threshold_checks = []
    for strategy in ("partial", "complete"):
        sample = model_sample(data, strategy)
        n = len(sample)
        if n < 100:
            raise ValueError(f"Only {n} complete-covariate observations for {strategy} scores.")

        binary_outcome = f"any_{strategy}"
        ordinal_outcome = f"group_{strategy}"
        model_types = [
            ("binary", binary_outcome, fit_binary),
            ("ordinal", ordinal_outcome, fit_ordinal),
        ]
        for model, formula in ADJUST.items():
            for kind, outcome, fit in model_types:
                beta, cov, terms, details = fit(design, sample, outcome, formula)
                if not details["converged"]:
                    raise ValueError(f"{strategy} {kind} {model}: {details['fit_message']}")
                coefficients.extend(
                    terms_table(beta, cov, terms, design.df, model, kind, strategy, n, details)
                )
                fits.append(
                    {
                        "strategy": strategy,
                        "model": model,
                        "type": kind,
                        "n": n,
                        "design_df": design.df,
                        "converged": details["converged"],
                        "formula": formula,
                        "message": details["fit_message"],
                    }
                )
                if model == "M3" and kind == "ordinal":
                    for name, term in (("education", EDU), ("income", PIR)):
                        threshold_checks.append(
                            joint_test(
                                beta,
                                cov,
                                terms,
                                [term],
                                design.df,
                                f"ordinal_M3_{name}",
                                n,
                                strategy,
                            )
                        )

        for label, positive_groups in (("ge1", ["1", "2+"]), ("ge2", ["2+"])):
            threshold_sample = sample.assign(
                threshold_y=sample[ordinal_outcome].isin(positive_groups).astype(int)
            )
            beta, cov, terms, details = fit_binary(
                design, threshold_sample, "threshold_y", ADJUST["M3"]
            )
            if not details["converged"]:
                raise ValueError(f"{strategy} threshold {label}: {details['fit_message']}")
            threshold_checks.extend(
                terms_table(
                    beta,
                    cov,
                    terms,
                    design.df,
                    f"threshold_{label}",
                    "threshold_binary",
                    strategy,
                    n,
                    details,
                )
            )

    return {
        "09_10_model_coefficients.csv": pd.DataFrame(coefficients),
        "09_10_model_comparison.csv": pd.DataFrame(fits),
        "09_10_ordinal_threshold_checks.csv": pd.DataFrame(threshold_checks),
    }


def sample_flow(scored, data):
    counts = {
        "adults_in_step_02": len(scored),
        "confirmed_pregnant_adults_excluded": len(scored) - len(data),
        "adults_after_pregnancy_exclusion": len(data),
        "scorable_complete": data["group_complete"].notna().sum(),
        "scorable_partial": data["group_partial"].notna().sum(),
        "model_sample_complete": len(model_sample(data, "complete")),
        "model_sample_partial": len(model_sample(data, "partial")),
    }
    return pd.DataFrame(counts.items(), columns=["stage", "n"])


def score_distribution(data):
    rows = []
    for strategy in ("complete", "partial"):
        groups = data[f"group_{strategy}"]
        for group in ("0", "1", "2+"):
            rows.append(
                {"strategy": strategy, "risk_group": group, "n": int(groups.eq(group).sum())}
            )
    return pd.DataFrame(rows)


def sensitivity_counts(scored):
    rows = []
    for scenario in ("primary", "no_wbc", "include_pregnancy", "include_pregnancy_no_wbc"):
        rows.append(
            {
                "scenario": scenario,
                "adults": int(scored[f"{scenario}_in_scenario"].sum()),
                "complete_n": int(scored[f"{scenario}_eligible_complete"].sum()),
                "partial_n": int(scored[f"{scenario}_eligible_partial"].sum()),
                "albumin_masked_n": int(scored[f"{scenario}_albumin_masked"].sum()),
                "partial_risk_group_2plus_n": int(scored[f"{scenario}_risk3_partial"].eq(2).sum()),
            }
        )
    return pd.DataFrame(rows)


def run(input_path, output_dir):
    scored = pd.read_csv(input_path, low_memory=False)
    data = make_dataset(prepare_scores(scored))
    design = SurveyLinearization(data)

    tables = {
        "sample_flow.csv": sample_flow(scored, data),
        "risk_group_counts.csv": score_distribution(data),
        "scoring_sensitivity_counts.csv": sensitivity_counts(scored),
        "08_15_design_based_pvalues.csv": design_based_tests(data, design),
        **regression_results(data, design),
        **run_diagnostics(data, design),
    }
    audit = {
        "input": input_path.name,
        "survey_design_df": design.df,
        "number_strata": len(design.psus),
        "number_psu": sum(map(len, design.psus.values())),
        "wald_tests": len(tables["08_15_design_based_pvalues.csv"]),
        "model_fits": len(tables["09_10_model_comparison.csv"]),
        "model_n_common_sample": {
            strategy: len(model_sample(data, strategy)) for strategy in ("partial", "complete")
        },
        "python": sys.version.split()[0],
        "dependencies": {
            name: version(name) for name in ("numpy", "pandas", "patsy", "scipy", "statsmodels")
        },
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.to_csv(output_dir / name, index=False)
    (output_dir / "inference_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Saved {audit['wald_tests']} tests and {audit['model_fits']} models to {output_dir}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=STATS_DIR / "results")
    args = parser.parse_args()
    if not args.input.is_file():
        parser.error(f"Run 02_risk_score_construction.py first. Input missing: {args.input}")
    run(args.input, args.output)


if __name__ == "__main__":
    main()
