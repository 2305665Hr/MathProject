"""Survey-weighted models used in the Week 9 NHANES analysis.

Covariances use Taylor linearization over PSU totals within masked strata.
The design degrees of freedom equal the number of PSUs minus the number
of strata in the adult survey domain.
"""

# VISUAL GUIDE (view in GitHub): https://github.com/2305665Hr/MathProject/blob/main/visuals/04_survey_models.svg
# Diagram illustrates this module's existing logic; it does not affect calculations.


from __future__ import annotations
import warnings
import numpy as np
import pandas as pd
import scipy.optimize as opt
from scipy.special import expit, logit
from scipy.stats import t, f
import patsy
import statsmodels.api as sm

# Treatment reference categories replicate the design's SES comparisons.
EDU = 'C(Education, Treatment(reference="College graduate+"))'
PIR = 'C(PIR_cat, Treatment(reference="5+"))'
SEX = 'C(Sex, Treatment(reference="Female"))'
RACE = 'C(Race, Treatment(reference="NH White"))'
SMOKE = 'C(Smoking, Treatment(reference="Never"))'
ACT = 'C(Activity, Treatment(reference="None listed"))'
CORE = f"{EDU} + {PIR}"
ADJUST = {
    "M0": CORE,
    "M1": CORE + " + Age_c + Age_sq + " + SEX,
    "M2": CORE + " + Age_c + Age_sq + " + SEX + " + " + RACE,
    "M3": CORE + " + Age_c + Age_sq + " + SEX + " + " + RACE + " + " + SMOKE + " + " + ACT,
}
TESTS = {
    "08_age": (
        "Age_c + Age_sq + " + SEX,
        ["Age_c", "Age_sq"],
        "Age and quadratic age, adjusted for sex",
    ),
    "09_education": (
        EDU + " + Age_c + Age_sq + " + SEX,
        [EDU],
        "Education, adjusted for age and sex",
    ),
    "10_income": (PIR + " + Age_c + Age_sq + " + SEX, [PIR], "PIR, adjusted for age and sex"),
    "11_smoking": (
        SMOKE + " + Age_c + Age_sq + " + SEX,
        [SMOKE],
        "Smoking, adjusted for age and sex",
    ),
    "13_sex": (SEX + " + Age_c + Age_sq", [SEX], "Sex, adjusted for age"),
    "14_race": (RACE + " + Age_c + Age_sq + " + SEX, [RACE], "Race, adjusted for age and sex"),
    "15_activity": (
        ACT + " + Age_c + Age_sq + " + SEX,
        [ACT],
        "Listed activity, adjusted for age and sex",
    ),
}


# Using a survey domain: compute PSU covariance contributions using all PSUs
# represented in the adult design, zero contribution for non-eligible cases.
class SurveyLinearization:
    def __init__(self, data):
        d = data.loc[
            data.wt.gt(0) & data.wt.notna() & data.strata.notna() & data.psu.notna()
        ].copy()
        if d.empty:
            raise ValueError("No usable survey design records.")
        self.d = d
        self.psus = {s: sorted(g.psu.unique()) for s, g in d.groupby("strata")}
        self.df = sum(max(0, len(v) - 1) for v in self.psus.values())
        if self.df < 2:
            raise ValueError("Insufficient survey design degrees of freedom.")
        lonely = [s for s, v in self.psus.items() if len(v) < 2]
        if lonely:
            raise ValueError(f"Lonely survey strata {lonely}; need a pre-specified handling rule.")

    def covariance(self, sub, score, info):
        # score is unweighted estimating-equation contributions per participant.
        # info is the negative derivative of the weighted estimating equation.
        weights = sub.wt.to_numpy(float)
        contrib = score * weights[:, None]
        tmp = pd.DataFrame(contrib, columns=range(contrib.shape[1]))
        tmp["strata"] = sub.strata.to_numpy()
        tmp["psu"] = sub.psu.to_numpy()
        totals = tmp.groupby(["strata", "psu"]).sum()
        meat = np.zeros((score.shape[1], score.shape[1]))
        for st, ps in self.psus.items():
            m = len(ps)
            v = np.stack(
                [
                    (
                        totals.loc[(st, p)].to_numpy(float)
                        if (st, p) in totals.index
                        else np.zeros(score.shape[1])
                    )
                    for p in ps
                ]
            )
            v = v - v.mean(axis=0, keepdims=True)
            meat += (m / (m - 1)) * (v.T @ v)
        inv = np.linalg.pinv(info, rcond=1e-11)
        cov = inv @ meat @ inv
        return (cov + cov.T) / 2


def make_X(sub, formula):
    x = patsy.dmatrix(formula, sub, return_type="dataframe")
    if len(x) != len(sub):
        raise ValueError("Unexpected missing design matrix rows")
    return x


def fit_linear(design, sub, ycol, formula):
    X = make_X(sub, formula)
    Y = sub[ycol].to_numpy(float)
    w = sub.wt.to_numpy(float)
    fit = sm.WLS(Y, X.to_numpy(float), weights=w).fit()
    b = np.asarray(fit.params)
    resid = Y - X.to_numpy(float) @ b
    info = (X.to_numpy(float) * w[:, None]).T @ X.to_numpy(float)
    V = design.covariance(sub, X.to_numpy(float) * resid[:, None], info)
    return b, V, list(X.columns), {"converged": True, "fit_message": "Weighted least squares"}


def fit_binary(design, sub, ycol, formula):
    X = make_X(sub, formula)
    Y = sub[ycol].to_numpy(float)
    raw_w = sub.wt.to_numpy(float)
    # Scaling weights affects neither the estimated beta nor linearized covariance.
    w = raw_w / raw_w.mean()
    fit = sm.GLM(Y, X.to_numpy(float), family=sm.families.Binomial(), freq_weights=w).fit(
        maxiter=150
    )
    b = np.asarray(fit.params)
    p = expit(X.to_numpy(float) @ b)
    info = (X.to_numpy(float) * (raw_w * p * (1 - p))[:, None]).T @ X.to_numpy(float)
    V = design.covariance(sub, X.to_numpy(float) * (Y - p)[:, None], info)
    return (
        b,
        V,
        list(X.columns),
        {"converged": bool(fit.converged), "fit_message": "Survey-weighted binary pseudo-MLE"},
    )


def ordinal_scores(theta, X, Y):
    k = X.shape[1]
    beta = theta[:k]
    t1 = theta[k]
    gap = np.exp(np.clip(theta[k + 1], -20, 20))
    t2 = t1 + gap
    e = X @ beta
    a = t1 - e
    b = t2 - e
    F1 = expit(a)
    F2 = expit(b)
    q1 = F1 * (1 - F1)
    q2 = F2 * (1 - F2)
    p = np.where(Y == 0, F1, np.where(Y == 1, F2 - F1, 1 - F2))
    p = np.maximum(p, 1e-12)
    deta = np.where(Y == 0, -q1, np.where(Y == 1, q1 - q2, q2)) / p
    dt1 = np.where(Y == 0, q1, np.where(Y == 1, q2 - q1, -q2)) / p
    dd = np.where(Y == 0, 0, np.where(Y == 1, q2 * gap, -q2 * gap)) / p
    S = np.column_stack((X * deta[:, None], dt1, dd))
    return S, np.log(p)


def fit_ordinal(design, sub, ycol, formula):
    frame = make_X(sub, formula)
    labels = list(frame.columns)
    if "Intercept" in labels:
        frame = frame.drop(columns="Intercept")
        labels.remove("Intercept")
    X = frame.to_numpy(float)
    Y = sub[ycol].map({"0": 0, "1": 1, "2+": 2}).astype(int).to_numpy()
    raw_w = sub.wt.to_numpy(float)
    w = raw_w / raw_w.mean()
    if len(np.unique(Y)) < 3:
        raise ValueError("Ordinal model needs all 3 score groups")
    p0 = np.average(Y == 0, weights=w)
    p01 = np.average(Y < 2, weights=w)
    a = logit(np.clip(p0, 0.005, 0.995))
    g = max(0.15, logit(np.clip(p01, 0.005, 0.995)) - a)
    initial = np.r_[np.zeros(X.shape[1]), a, np.log(g)]

    def objective(thet):
        S, lp = ordinal_scores(thet, X, Y)
        return -np.dot(w, lp), -np.dot(w, S)

    result = opt.minimize(
        objective,
        initial,
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": 800, "ftol": 1e-11, "gtol": 1e-6},
    )
    if not result.success:
        warnings.warn("Ordinal optimizer: " + result.message)
    theta = result.x
    # Hessian of the weighted score (central differences), 2*(p+2) evaluations.
    h = np.zeros((len(theta), len(theta)))
    for i in range(len(theta)):
        eps = 1e-4 * (1 + abs(theta[i]))
        e = np.zeros(len(theta))
        e[i] = eps
        sp = ordinal_scores(theta + e, X, Y)[0]
        smn = ordinal_scores(theta - e, X, Y)[0]
        h[:, i] = -((raw_w[:, None] * sp).sum(axis=0) - (raw_w[:, None] * smn).sum(axis=0)) / (
            2 * eps
        )
    score = ordinal_scores(theta, X, Y)[0]
    V = design.covariance(sub, score, (h + h.T) / 2)
    return (
        theta,
        V,
        labels + ["threshold_1", "log_threshold_gap"],
        {
            "converged": bool(result.success),
            "fit_message": str(result.message),
            "threshold_1": float(theta[-2]),
            "threshold_2": float(theta[-2] + np.exp(theta[-1])),
        },
    )


def terms_table(beta, cov, terms, design_df, model, kind, mode, n, details):
    rows = []
    for i, term in enumerate(terms):
        if term.startswith("threshold_") or term == "log_threshold_gap":
            continue
        v = cov[i, i]
        se = np.sqrt(v) if v >= 0 else np.nan
        pval = 2 * t.sf(abs(beta[i] / se), design_df) if se > 0 else np.nan
        crit = t.ppf(0.975, design_df)
        rows.append(
            {
                "strategy": mode,
                "model": model,
                "type": kind,
                "term": term,
                "n": n,
                "design_df": design_df,
                "coef": beta[i],
                "SE": se,
                "OR": np.exp(beta[i]) if kind != "linear" else np.nan,
                "OR_low95": np.exp(beta[i] - crit * se) if kind != "linear" else np.nan,
                "OR_high95": np.exp(beta[i] + crit * se) if kind != "linear" else np.nan,
                "coef_low95": beta[i] - crit * se,
                "coef_high95": beta[i] + crit * se,
                "p_value": pval,
                "converged": details.get("converged"),
            }
        )
    return rows


def joint_test(beta, V, labels, subset, df, model, n, mode):
    pick = [
        i
        for i, name in enumerate(labels)
        if (not name.startswith("threshold_") and name != "log_threshold_gap")
        and any(name == v or name.startswith(v + "[") for v in subset)
    ]
    if not pick:
        return {
            "model": model,
            "strategy": mode,
            "term": ",".join(subset),
            "n": n,
            "p_value": np.nan,
            "error": "no terms identified",
        }
    B = beta[pick]
    C = V[np.ix_(pick, pick)]
    rank = np.linalg.matrix_rank(C)
    if rank != len(pick):
        return {
            "model": model,
            "strategy": mode,
            "term": ",".join(subset),
            "n": n,
            "p_value": np.nan,
            "error": "singular covariance",
        }
    F = float(B @ np.linalg.solve(C, B) / len(pick))
    pval = float(f.sf(F, len(pick), df))
    return {
        "model": model,
        "strategy": mode,
        "term": ",".join(subset),
        "n": n,
        "df_num": len(pick),
        "df_den": df,
        "F": F,
        "p_value": pval,
        "error": "",
    }


def make_dataset(data):
    d = data.copy()
    d["PIR_cat"] = d["Income (PIR)"]
    d["Race"] = d["Race/ethnicity"]
    d["Activity"] = d["Listed activity"]
    d["Age"] = pd.to_numeric(d["Age"], errors="coerce")
    d["Age_c"] = d["Age"] - 50
    d["Age_sq"] = d["Age_c"] ** 2 / 100
    for k in ["wt", "strata", "psu", "score_partial_raw", "any_partial", "any_complete"]:
        d[k] = pd.to_numeric(d[k], errors="coerce")
    return d


def selected_rows(d, cols):
    # Rows eligible for a model; explicit no imputation.
    return d.loc[
        d[cols].notna().all(axis=1) & d.wt.gt(0) & d.strata.notna() & d.psu.notna()
    ].copy()


MODEL_COVARIATES = [
    "Education",
    "PIR_cat",
    "Age_c",
    "Age_sq",
    "Sex",
    "Race",
    "Smoking",
    "Activity",
    "wt",
    "strata",
    "psu",
]


def model_sample(data, strategy):
    """Reuse the same eligible participants for both outcomes and M0–M3."""
    outcomes = [f"any_{strategy}", f"group_{strategy}"]
    return selected_rows(data, MODEL_COVARIATES + outcomes)
