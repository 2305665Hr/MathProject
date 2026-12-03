"""Aggregate M3 diagnostics for the NHANES survey-weighted models."""

# VISUAL GUIDE (view in GitHub): https://github.com/2305665Hr/MathProject/blob/main/visuals/06_model_diagnostics.svg
# Diagram illustrates this module's existing logic; it does not affect calculations.


from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import f

from survey_models import ADJUST, EDU, PIR, fit_binary, fit_ordinal, make_X, model_sample


ORDINAL_CODES = {"0": 0, "1": 1, "2+": 2}


def weighted_auc(outcome: np.ndarray, score: np.ndarray, weights: np.ndarray) -> float:
    """Weighted pairwise AUC, giving half credit to tied scores."""
    by_score = (
        pd.DataFrame(
            {
                "score": score,
                "negative_weight": weights * (outcome == 0),
                "positive_weight": weights * (outcome == 1),
            }
        )
        .groupby("score", sort=True)
        .sum()
    )
    negatives = by_score["negative_weight"]
    positives = by_score["positive_weight"]
    total = negatives.sum() * positives.sum()
    if total == 0:
        return np.nan
    return float((positives * (negatives.cumsum() - 0.5 * negatives)).sum() / total)


def confusion_summary(outcome, predicted, weights, labels, strategy, kind):
    size = len(labels)
    counts = np.zeros((size, size), dtype=int)
    weighted_counts = np.zeros((size, size), dtype=float)
    np.add.at(counts, (outcome, predicted), 1)
    np.add.at(weighted_counts, (outcome, predicted), weights)
    rows = []
    for i, observed in enumerate(labels):
        observed_weight = weighted_counts[i].sum()
        for j, prediction in enumerate(labels):
            rows.append(
                {
                    "strategy": strategy,
                    "model": "M3",
                    "type": kind,
                    "evaluation": "in_sample",
                    "observed": observed,
                    "predicted": prediction,
                    "unweighted_n": counts[i, j],
                    "weighted_share_within_observed": (
                        weighted_counts[i, j] / observed_weight if observed_weight > 0 else np.nan
                    ),
                }
            )
    return rows


def ordinal_predictions(frame, coefficients, thresholds):
    # P(Y >= j) = logistic(linear predictor - threshold_j) for j = 1, 2.
    predictor = frame.drop(columns="Intercept").to_numpy(float) @ coefficients[:-2]
    at_least_one = expit(predictor - thresholds["threshold_1"])
    at_least_two = expit(predictor - thresholds["threshold_2"])
    probabilities = np.column_stack((1 - at_least_one, at_least_one - at_least_two, at_least_two))
    return probabilities.argmax(axis=1), at_least_one, at_least_two


def threshold_slope_tests(
    sample, design, frame, lower_beta, lower_outcome, upper_outcome, strategy
):
    """Test the education and PIR slope blocks across the two cumulative cutoffs.

    Both logits use the same participants. Stack their score contributions so
    the survey sandwich includes the cross-cutoff covariance, rather than
    treating the fits as independent. This tests two prespecified predictor
    blocks and is not an omnibus test of proportional odds.
    """
    formula = ADJUST["M3"]
    upper_sample = sample.assign(threshold_outcome=upper_outcome)
    upper_beta, _, _, upper_fit = fit_binary(design, upper_sample, "threshold_outcome", formula)
    matrix = frame.to_numpy(float)
    weights = sample["wt"].to_numpy(float)
    size = matrix.shape[1]
    information = np.zeros((2 * size, 2 * size))
    score_blocks = []
    for start, beta, outcome in [
        (0, lower_beta, lower_outcome),
        (size, upper_beta, upper_outcome),
    ]:
        probability = expit(matrix @ beta)
        information[start : start + size, start : start + size] = matrix.T @ (
            matrix * (weights * probability * (1 - probability))[:, None]
        )
        score_blocks.append(matrix * (outcome - probability)[:, None])
    covariance = design.covariance(sample, np.column_stack(score_blocks), information)
    # Var(beta_upper - beta_lower) includes both cross-cutoff covariance blocks.
    difference_covariance = (
        covariance[size:, size:]
        + covariance[:size, :size]
        - covariance[size:, :size]
        - covariance[:size, size:]
    )
    delta = upper_beta - lower_beta

    rows = []
    for label, term in [("education", EDU), ("income_PIR", PIR)]:
        indices = [i for i, name in enumerate(frame.columns) if name.startswith(term + "[")]
        block = difference_covariance[np.ix_(indices, indices)]
        rank = np.linalg.matrix_rank(block) if indices else 0
        status = "ok"
        statistic = np.nan
        p_value = np.nan
        if not upper_fit["converged"]:
            status = "upper_cutoff_fit_did_not_converge"
        elif not indices or rank < len(indices) or len(indices) > design.df:
            status = "insufficient_covariance_rank"
        else:
            difference = delta[indices]
            statistic = float(difference @ np.linalg.solve(block, difference) / len(indices))
            p_value = float(f.sf(statistic, len(indices), design.df))
        rows.append(
            {
                "strategy": strategy,
                "model": "M3",
                "term": label,
                "comparison": "slopes for Y >= 2 vs slopes for Y >= 1",
                "n": len(sample),
                "covariance_rank": rank,
                "df_num": len(indices),
                "df_den": design.df,
                "F": statistic,
                "p_value": p_value,
                "status": status,
            }
        )
    return rows


def run_diagnostics(data, design) -> dict[str, pd.DataFrame]:
    """Return in-sample performance summaries and targeted threshold tests."""
    metrics = []
    confusion = []
    threshold_tests = []
    for strategy in ("partial", "complete"):
        binary_field = f"any_{strategy}"
        ordinal_field = f"group_{strategy}"
        sample = model_sample(data, strategy)
        frame = make_X(sample, ADJUST["M3"])
        weights = sample["wt"].to_numpy(float)
        binary_outcome = sample[binary_field].to_numpy(int)
        ordinal_outcome = sample[ordinal_field].map(ORDINAL_CODES).to_numpy(int)
        if not np.array_equal(binary_outcome, ordinal_outcome >= 1):
            raise ValueError(f"Binary and ordinal outcomes disagree for {strategy} scoring")

        binary_beta, _, _, binary_fit = fit_binary(design, sample, binary_field, ADJUST["M3"])
        ordinal_beta, _, _, ordinal_fit = fit_ordinal(design, sample, ordinal_field, ADJUST["M3"])
        if not (binary_fit["converged"] and ordinal_fit["converged"]):
            raise ValueError(f"M3 diagnostic fits did not converge for {strategy} scoring")

        binary_prob = expit(frame.to_numpy(float) @ binary_beta)
        binary_pred = (binary_prob >= 0.5).astype(int)
        ordinal_pred, prob_ge1, prob_ge2 = ordinal_predictions(frame, ordinal_beta, ordinal_fit)
        positive = binary_outcome == 1
        negative = binary_outcome == 0
        binary_metrics = {
            "auc": weighted_auc(binary_outcome, binary_prob, weights),
            "accuracy": np.average(binary_pred == binary_outcome, weights=weights),
            "sensitivity": np.average(binary_pred[positive], weights=weights[positive]),
            "specificity": np.average(1 - binary_pred[negative], weights=weights[negative]),
        }
        ordinal_metrics = {
            "accuracy": np.average(ordinal_pred == ordinal_outcome, weights=weights),
            "auc_y_ge_1": weighted_auc(ordinal_outcome >= 1, prob_ge1, weights),
            "auc_y_ge_2": weighted_auc(ordinal_outcome >= 2, prob_ge2, weights),
        }
        for kind, values in [("binary", binary_metrics), ("ordinal", ordinal_metrics)]:
            metrics.extend(
                {
                    "strategy": strategy,
                    "model": "M3",
                    "type": kind,
                    "evaluation": "in_sample",
                    "n": len(sample),
                    "metric": name,
                    "weighted_value": value,
                }
                for name, value in values.items()
            )
        confusion.extend(
            confusion_summary(
                binary_outcome, binary_pred, weights, ["0", "1+"], strategy, "binary"
            )
        )
        confusion.extend(
            confusion_summary(
                ordinal_outcome, ordinal_pred, weights, list(ORDINAL_CODES), strategy, "ordinal"
            )
        )
        threshold_tests.extend(
            threshold_slope_tests(
                sample,
                design,
                frame,
                binary_beta,
                binary_outcome,
                (ordinal_outcome >= 2).astype(int),
                strategy,
            )
        )

    return {
        "m3_fit_metrics.csv": pd.DataFrame(metrics),
        "m3_confusion_matrices.csv": pd.DataFrame(confusion),
        "m3_threshold_slope_tests.csv": pd.DataFrame(threshold_tests),
    }
