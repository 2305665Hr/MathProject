"""Render the figures in stats/figures from the aggregate statistics CSVs."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import FixedLocator, FuncFormatter, PercentFormatter


INK = "#14263D"
MUTED = "#516581"
BLUE = "#215C9C"
TEAL = "#087E82"
LIGHT = "#E8F1F8"
GRID = "#DDE7F1"
AMBER = "#A25A13"

STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.titlecolor": INK,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": GRID,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
}

# Sample and score figures

def plot_sample_flow(table):
    counts = table.set_index("stage")["n"]
    fig, ax = plt.subplots(figsize=(9.8, 6.0), constrained_layout=True)
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()
    ax.set_title("Analytic sample flow", loc="left", pad=13, fontsize=19, fontweight="bold")

    # Positions and dimensions are in axes coordinates.
    width = 0.27
    height = 0.125
    nodes = [
        (0.49, 0.875, "Adults in Step 02", "adults_in_step_02", BLUE, LIGHT),
        (0.80, 0.690, "Confirmed pregnancies excluded",
         "confirmed_pregnant_adults_excluded", AMBER, "#FBF4EB"),
        (0.49, 0.530, "Adults in primary scenario", "adults_after_pregnancy_exclusion", BLUE, LIGHT),
        (0.255, 0.315, "Complete-marker score", "scorable_complete", BLUE, LIGHT),
        (0.725, 0.315, "Partial-marker score", "scorable_partial", TEAL, "#E9F5F4"),
        (0.255, 0.105, "Complete model sample", "model_sample_complete", BLUE, LIGHT),
        (0.725, 0.105, "Partial model sample", "model_sample_partial", TEAL, "#E9F5F4"),
    ]

    def arrow(x1, y1, x2, y2, color=MUTED):
        ax.annotate(
            "", xy=(x2, y2), xytext=(x1, y1),
            arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.4,
                        "mutation_scale": 11, "shrinkA": 0, "shrinkB": 1},
            zorder=1,
        )

    # Draw the exclusion as a side branch from the primary sample path.
    arrow(0.49, 0.808, 0.49, 0.599)
    arrow(0.49, 0.690, 0.658, 0.690, AMBER)
    ax.plot([0.49, 0.49], [0.461, 0.428], color=MUTED, lw=1.4, zorder=1)
    ax.plot([0.255, 0.725], [0.428, 0.428], color=MUTED, lw=1.4, zorder=1)
    for center in (0.255, 0.725):
        arrow(center, 0.428, center, 0.386)
        arrow(center, 0.244, center, 0.176)

    for x, y, label, stage, edge, fill in nodes:
        ax.add_patch(
            FancyBboxPatch(
                (x - width / 2, y - height / 2), width, height,
                boxstyle="round,pad=0.006,rounding_size=0.014",
                edgecolor=edge, facecolor=fill, linewidth=1.15, zorder=2,
            )
        )
        ax.text(x, y + 0.025, label, color=INK, ha="center", va="center",
                fontsize=10, zorder=3)
        ax.text(x, y - 0.024, f"{int(counts[stage]):,}", color=edge,
                ha="center", va="center", fontsize=19, fontweight="bold", zorder=3)

    fig.supxlabel("Unweighted participant counts. Model samples require a valid score and complete model inputs.",
                  color=MUTED, fontsize=10)
    return fig


def plot_risk_group_counts(table):
    labels = ["0", "1", "2+"]
    counts = table.pivot(index="risk_group", columns="strategy", values="n").reindex(labels)
    fig, ax = plt.subplots(figsize=(9.5, 4.9), constrained_layout=True)
    x = np.arange(len(labels))
    for name, color, offset, strategy in (
        ("Complete-marker", BLUE, -0.19, "complete"),
        ("Partial-marker", TEAL, 0.19, "partial"),
    ):
        values = counts[strategy]
        bars = ax.bar(x + offset, values, width=0.32, color=color,
                      label=f"{name} (n = {int(values.sum()):,})")
        ax.bar_label(bars, labels=[f"{int(value):,}" for value in values],
                     padding=5, color=INK, fontsize=10, fontweight="bold")

    ax.set_title("Risk-score groups by scoring strategy", loc="left", pad=11, fontsize=19, fontweight="bold")
    ax.set_xticks(x, labels)
    ax.set(
        xlabel="Risk-score group",
        ylabel="Participants",
        ylim=(0, float(counts.max().max()) * 1.25),
    )
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.legend(loc="upper right", frameon=False)
    fig.supxlabel("Unweighted counts among participants eligible for each scoring strategy.",
                  color=MUTED, fontsize=10)
    return fig


def plot_scoring_sensitivity_counts(table):
    scenarios = {
        "primary": "Exclude pregnancy\nWBC screen",
        "no_wbc": "Exclude pregnancy\nNo WBC screen",
        "include_pregnancy": "Include pregnancy\nWBC screen",
        "include_pregnancy_no_wbc": "Include pregnancy\nNo WBC screen",
    }
    values = table.set_index("scenario").loc[list(scenarios)]
    positions = np.arange(len(scenarios), dtype=float)
    fig, panels = plt.subplots(2, 2, figsize=(10.9, 6.7), sharey=True,
                               constrained_layout=True)
    fig.suptitle("Scoring sensitivity across four sample scenarios", color=INK, x=0.03,
                 ha="left", fontsize=19, fontweight="bold")

    configurations = [
        ("Adults in scenario", [("adults", BLUE, "", 0)], False),
        ("Adults with a valid score",
         [("complete_n", BLUE, "Complete ", -0.17),
          ("partial_n", TEAL, "Partial ", 0.17)], False),
        ("High-risk albumin masked", [("albumin_masked_n", AMBER, "", 0)], True),
        ("Partial scores of 2+", [("partial_risk_group_2plus_n", TEAL, "", 0)], False),
    ]
    for ax, (title, fields, use_zero) in zip(panels.flat, configurations):
        data_columns = [column for column, _, _, _ in fields]
        low = float(values[data_columns].min().min())
        high = float(values[data_columns].max().max())
        span = max(high - low, high * 0.022, 1)
        right_room = 0.62 if len(fields) == 2 else 0.26
        left = -0.08 * span if use_zero else low - 0.21 * span
        ax.set_xlim(left, high + right_room * span)
        ax.set_title(title, loc="left", fontsize=12, color=INK)
        for key, color, name, offset in fields:
            xs = values[key].to_numpy()
            ys = positions + offset
            ax.scatter(xs, ys, color=color, s=41, zorder=3, clip_on=False)
            for x, y in zip(xs, ys):
                ax.annotate(f"{name}{int(x):,}", (x, y), xytext=(8, 0),
                            textcoords="offset points", va="center", color=INK,
                            fontsize=9, annotation_clip=False)

        ax.set_yticks(positions, list(scenarios.values()))
        ax.tick_params(axis="y", length=0, labelsize=9)
        ax.tick_params(axis="x", labelsize=9)
        ax.ticklabel_format(axis="x", style="plain", useOffset=False)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, linewidth=0.8)

    panels[0, 0].set_ylim(3.52, -0.52)
    fig.supxlabel("Unweighted participant counts. Each panel uses its own count scale.",
                  color=MUTED, fontsize=10)
    return fig


def plot_design_based_pvalues(table):
    labels = {
        "08_age": "Age",
        "09_education": "Education",
        "10_income": "Poverty-income ratio",
        "11_smoking": "Smoking",
        "13_sex": "Sex",
        "14_race": "Race and ethnicity",
        "15_activity": "Physical activity",
    }
    frame = table.set_index("model").loc[list(labels)]
    probabilities = frame["p_value"].to_numpy(dtype=float)
    y = np.arange(len(frame), dtype=float)
    fig, (ax, detail) = plt.subplots(
        1, 2, figsize=(10.3, 4.85), sharey=True, constrained_layout=True,
        gridspec_kw={"width_ratios": [2.65, 1]},
    )
    fig.suptitle("Design-based Wald tests of the risk score", color=INK, x=0.03,
                 ha="left", fontsize=19, fontweight="bold")
    ax.set_xscale("log")
    ax.set_xlim(min(probabilities.min() * 0.60, 0.01), min(max(probabilities.max() * 1.30, 0.085), 1.1))
    ax.scatter(probabilities, y, color=BLUE, s=58, zorder=3)
    ax.axvline(0.05, color=AMBER, lw=1.2, ls=(0, (4, 3)))
    ax.set_yticks(y, list(labels.values()))
    ax.set_ylim(len(frame) - 0.45, -0.85)
    ax.set_xlabel("p-value (log scale)")
    ax.grid(axis="x", which="major", color=GRID, linewidth=0.85)
    ax.annotate("0.05", (0.05, 0.03), xycoords=("data", "axes fraction"),
                xytext=(4, 0), textcoords="offset points", color=AMBER, fontsize=9)

    detail.set_xlim(0, 1)
    detail.set_axis_off()
    coordinates = detail.get_yaxis_transform()
    detail.text(0.07, -0.59, "p-value", transform=coordinates, va="center",
                color=MUTED, fontsize=10, fontweight="bold")
    detail.text(0.61, -0.59, "Sample n", transform=coordinates, va="center",
                color=MUTED, fontsize=10, fontweight="bold")
    for position, p_value, n in zip(y, probabilities, frame["n"]):
        detail.text(0.07, position, f"{p_value:.3g}", transform=coordinates,
                    va="center", color=INK, fontsize=10)
        detail.text(0.61, position, f"{int(n):,}", transform=coordinates,
                    va="center", color=INK, fontsize=10)

    fig.supxlabel("Survey-weighted joint tests of the unrounded partial risk score with covariate adjustment.",
                  color=MUTED, fontsize=10)
    return fig


# Regression models

_MODEL_EXPOSURE_LABELS = {
    '<9th grade': 'Below grade 9',
    '9–11th grade': 'Grades 9–11',
    'High school/GED': 'High school or GED',
    'Some college/AA': 'Some college or AA',
    '<1': 'PIR <1',
    '1–<2': 'PIR 1 to <2',
    '2–<3': 'PIR 2 to <3',
    '3–<4': 'PIR 3 to <4',
    '4–<5': 'PIR 4 to <5',
}
_MODEL_EXPOSURE_Y = dict(zip(_MODEL_EXPOSURE_LABELS, [0, 1, 2, 3, 5, 6, 7, 8, 9]))
_MODEL_STRATEGIES = (('partial', 'Partial score'), ('complete', 'Complete score'))


def _model_exposure_rows(data):
    """Keep the model's education and PIR contrasts and label their levels."""
    rows = data.loc[data['term'].str.startswith(('C(Education,', 'C(PIR_cat,'), na=False)].copy()
    rows['level'] = rows['term'].str.extract(r'\[T\.(.+)\]$', expand=False)
    rows['position'] = rows['level'].map(_MODEL_EXPOSURE_Y)
    return rows.loc[rows.position.notna()]


def _model_forest_plot(rows, field, series, title, subtitle, footer):
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 6.9), sharex=True, sharey=True)
    fig.patch.set_facecolor('white')
    fig.subplots_adjust(left=0.235, right=0.962, top=0.772, bottom=0.172, wspace=0.16)
    fig.suptitle(title, x=0.06, y=0.957, ha='left', fontsize=21, color=INK, weight='bold')
    fig.text(0.06, 0.903, subtitle, ha='left', fontsize=10.2, color=MUTED)
    fig.supxlabel(footer, x=0.06, y=0.037, ha='left', fontsize=8.5, color=MUTED)

    axis_min = min(0.75, rows.OR_low95.min() * 0.94)
    axis_max = max(2.6, rows.OR_high95.max() * 1.09)
    ticks = [
        tick for tick in (0.5, 0.6, 0.8, 1, 1.25, 1.5, 2, 2.5, 3)
        if axis_min < tick < axis_max
    ]
    for ax, (strategy, heading) in zip(axes, _MODEL_STRATEGIES):
        subset = rows.loc[rows.strategy.eq(strategy)]
        n = subset['n'].iloc[0]
        ax.set_title(f'{heading}  ·  n={n:,.0f}', fontsize=11.2, weight='bold',
                     color=INK, loc='left', pad=11)
        ax.set_xscale('log')
        ax.set_xlim(axis_min, axis_max)
        ax.set_ylim(9.66, -1.55)
        ax.axhspan(-0.47, 3.48, color=LIGHT, alpha=0.55, zorder=0)
        ax.axhspan(4.53, 9.48, color=LIGHT, alpha=0.55, zorder=0)
        ax.axvline(1, color=MUTED, linestyle=(0, (3, 3)), linewidth=1.05, zorder=2)
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value:g}'))
        ax.xaxis.set_minor_locator(FixedLocator([]))
        ax.grid(axis='x', color=GRID, linewidth=0.8, zorder=1)
        ax.tick_params(axis='both', length=0, labelcolor=MUTED, labelsize=9, pad=7)
        ax.set_yticks(list(_MODEL_EXPOSURE_Y.values()), list(_MODEL_EXPOSURE_LABELS.values()))
        ax.set_xlabel('Odds ratio (log scale)', fontsize=9.5, color=INK, labelpad=10)
        for spine in ax.spines.values():
            spine.set_visible(False)

        for (key, _, colour, marker), offset in zip(series, (-0.16, 0.16)):
            estimates = subset.loc[subset[field].eq(key)]
            x = estimates['OR'].to_numpy()
            lower = estimates['OR_low95'].to_numpy()
            upper = estimates['OR_high95'].to_numpy()
            ax.errorbar(
                x, estimates['position'] + offset, xerr=[x - lower, upper - x],
                fmt=marker, markersize=5.5, color=colour, linewidth=1.5,
                elinewidth=1.4, capsize=2.3, markeredgecolor='white',
                markeredgewidth=0.55, zorder=4,
            )

    for y, label in ((-0.98, 'EDUCATION'), (4.0, 'POVERTY INCOME RATIO')):
        axes[0].text(
            -0.026, y, label, transform=axes[0].get_yaxis_transform(),
            ha='right', va='center', fontsize=8.1, color=INK, weight='bold',
        )
    handles = [
        Line2D([], [], color=colour, marker=marker, linewidth=1.5, markersize=6, label=label)
        for _, label, colour, marker in series
    ]
    fig.legend(
        handles=handles, loc='upper left', bbox_to_anchor=(0.06, 0.869),
        ncol=2, frameon=False, fontsize=9.3, labelcolor=INK, borderaxespad=0,
        handlelength=2.1, columnspacing=1.8,
    )
    return fig


def plot_model_coefficients(data):
    """Show adjusted education and PIR estimates for the two M3 outcomes."""
    rows = _model_exposure_rows(data.loc[data.model.eq('M3')])
    return _model_forest_plot(
        rows,
        'type',
        (
            ('binary', 'Binary: 1+ vs 0', BLUE, 'o'),
            ('ordinal', 'Ordinal: common cumulative OR', TEAL, 's'),
        ),
        'Education and income odds ratios',
        'Fully adjusted M3 models · Binary and ordinal outcomes · NHANES 2013–2014',
        'Design-based 95% intervals. Reference groups: college graduate or above and PIR 5+.',
    )


def plot_model_comparison(data):
    """Show which covariates enter each model and which fits converged."""
    fig, ax = plt.subplots(figsize=(10.6, 5.7))
    fig.patch.set_facecolor('white')
    fig.subplots_adjust(left=0.27, right=0.957, top=0.73, bottom=0.25)
    fig.suptitle(
        'How the models are adjusted', x=0.06, y=0.947, ha='left', fontsize=21, color=INK,
        weight='bold',
    )
    fig.text(
        0.06, 0.884, 'M0 to M3 · The same predictor blocks are used for the binary and ordinal outcomes.',
        ha='left', color=MUTED, fontsize=10.2,
    )

    models = list(dict.fromkeys(sorted(data['model'])))
    covariates = (
        ('Education', ('C(Education,',)),
        ('Poverty income ratio', ('C(PIR_cat,',)),
        ('Age and age²', ('Age_c', 'Age_sq')),
        ('Sex', ('C(Sex,',)),
        ('Race and ethnicity', ('C(Race,',)),
        ('Smoking', ('C(Smoking,',)),
        ('Listed physical activity', ('C(Activity,',)),
    )
    formulae = data.groupby('model')['formula'].first()
    for y, (_, terms) in enumerate(covariates):
        previous = False
        for x, model in enumerate(models):
            included = all(term in formulae[model] for term in terms)
            new = included and not previous
            colour = BLUE if new else LIGHT if included else 'white'
            ax.add_patch(
                plt.Rectangle(
                    (x - 0.46, y - 0.36), 0.92, 0.72, fc=colour,
                    ec=BLUE if new else GRID, lw=0.85,
                )
            )
            if included:
                ax.text(
                    x, y, 'Added' if new else 'Included', ha='center', va='center',
                    color='white' if new else INK, fontsize=9.5,
                    weight='bold' if new else 'normal',
                )
            previous = included

    ax.set(xlim=(-0.51, len(models) - 0.49), ylim=(6.55, -0.55))
    ax.set_yticks(range(len(covariates)), [label for label, _ in covariates])
    ax.set_xticks(range(len(models)), models)
    ax.xaxis.tick_top()
    ax.tick_params(axis='both', length=0, labelsize=10, labelcolor=INK, pad=8)
    for tick in ax.get_xticklabels():
        tick.set_weight('bold')
    for spine in ax.spines.values():
        spine.set_visible(False)

    common_n = data.groupby('strategy')['n'].first()
    converged = data.converged.astype(str).str.lower().eq('true').sum()
    fig.text(
        0.06, 0.153,
        f'Partial score    n={common_n["partial"]:,.0f}      '
        f'Complete score    n={common_n["complete"]:,.0f}      '
        f'Fits converged    {converged}/{len(data)}',
        color=INK, fontsize=10.2, weight='bold',
    )
    fig.supxlabel(
        'Sample size is fixed across all four adjustment stages within each scoring strategy.',
        x=0.06, y=0.067, ha='left', fontsize=8.8, color=MUTED,
    )
    return fig


def plot_ordinal_threshold_checks(data):
    """Compare M3 binary logistic estimates at each cumulative score threshold."""
    rows = _model_exposure_rows(data.loc[data.type.eq('threshold_binary')])
    return _model_forest_plot(
        rows,
        'model',
        (
            ('threshold_ge1', 'At least 1 vs 0', BLUE, 'o'),
            ('threshold_ge2', 'At least 2 vs 0 or 1', TEAL, 's'),
        ),
        'Odds ratios at the two score thresholds',
        'Separate fully adjusted M3 binary logistic fits · NHANES 2013–2014',
        'Design-based 95% intervals. Reference groups are college graduate or above and PIR 5+.',
    )


# Model diagnostics

def plot_m3_fit_metrics(data: pd.DataFrame) -> plt.Figure:
    figure, axes = plt.subplots(1, 2, figsize=(10.6, 4.5))
    figure.subplots_adjust(left=0.20, right=0.965, bottom=0.22, top=0.72, wspace=0.59)
    figure.text(0.06, 0.925, "M3 classification metrics", fontsize=19, weight="bold", color=INK)
    figure.text(0.06, 0.855, "Survey-weighted performance within each model’s fitted sample", fontsize=10.5, color=MUTED)
    panels = (
        ("binary", "Binary · 0 versus 1+", (("auc", "AUC"), ("accuracy", "Accuracy"),
         ("sensitivity", "Sensitivity"), ("specificity", "Specificity"))),
        ("ordinal", "Ordinal · 0, 1, and 2+", (("accuracy", "Accuracy"),
         ("auc_y_ge_1", "AUC · 1+ versus 0"), ("auc_y_ge_2", "AUC · 2+ versus 0 or 1"))),
    )
    strategies = (("partial", "Partial-marker", TEAL, "o", -0.13),
                  ("complete", "Complete-marker", BLUE, "s", 0.13))
    for axis, (model_type, title, metrics) in zip(axes, panels):
        rows = data.loc[data["model"].eq("M3") & data["type"].eq(model_type) & data["evaluation"].eq("in_sample")]
        estimates = rows.pivot(index="metric", columns="strategy", values="weighted_value")
        axis.set_title(title, loc="left", color=INK, fontsize=11, weight="bold", pad=10)
        axis.set_yticks(np.arange(len(metrics)), [label for _, label in metrics], color=INK, fontsize=9)
        axis.set_ylim(len(metrics) - 0.55, -0.45)
        axis.set_xlim(0, 1)
        axis.set_xticks(np.linspace(0, 1, 6))
        axis.tick_params(axis="both", length=0, pad=6, labelcolor=MUTED)
        axis.grid(axis="x", color=GRID, linewidth=0.8)
        axis.set_axisbelow(True)
        for spine in axis.spines.values():
            spine.set_visible(False)
        for strategy, _, color, marker, offset in strategies:
            for index, (metric, _) in enumerate(metrics):
                value = estimates.loc[metric, strategy]
                y = index + offset
                axis.scatter(value, y, color=color, marker=marker, s=35, zorder=3)
                axis.annotate(f"{value:.3f}", (value, y), xytext=(7, 0), textcoords="offset points",
                              va="center", ha="left", color=color, fontsize=8.6)
    handles = [Line2D([], [], color=color, marker=marker, linestyle="none", label=label, markersize=6)
               for _, label, color, marker, _ in strategies]
    figure.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.052, 0.101), ncol=2,
                  frameon=False, fontsize=9.2, labelcolor=INK, handletextpad=0.4, columnspacing=1.7)
    figure.text(0.06, 0.058, "Binary decision cutoff: 0.5.  Ordinal accuracy uses the most probable score group.",
                fontsize=8.6, color=MUTED)
    return figure


def plot_m3_confusion_matrices(data: pd.DataFrame) -> plt.Figure:
    figure, axes = plt.subplots(2, 2, figsize=(9.8, 7.8))
    figure.subplots_adjust(left=0.12, right=0.83, top=0.79, bottom=0.12, wspace=0.37, hspace=0.52)
    figure.text(0.06, 0.94, "M3 confusion matrices", fontsize=19, weight="bold", color=INK)
    figure.text(0.06, 0.893, "Survey-weighted percentages within observed groups · unweighted counts in parentheses",
                fontsize=10.2, color=MUTED)
    cmap = LinearSegmentedColormap.from_list("nhanes_confusion", ["#F2F8FC", "#AECCE3", BLUE, "#143B62"])
    for row, (model_type, labels) in enumerate((("binary", ["0", "1+"]), ("ordinal", ["0", "1", "2+"]))):
        for column, (strategy, label) in enumerate((("partial", "Partial-marker"), ("complete", "Complete-marker"))):
            axis = axes[row, column]
            subset = data.loc[data["model"].eq("M3") & data["type"].eq(model_type)
                              & data["strategy"].eq(strategy) & data["evaluation"].eq("in_sample")].copy()
            subset[["observed", "predicted"]] = subset[["observed", "predicted"]].astype(str)
            fractions = subset.pivot(index="observed", columns="predicted", values="weighted_share_within_observed").loc[labels, labels]
            counts = subset.pivot(index="observed", columns="predicted", values="unweighted_n").loc[labels, labels]
            heatmap = axis.imshow(fractions, cmap=cmap, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
            axis.set_title(f"{label} · {model_type.capitalize()}", loc="left", fontsize=10.5,
                           weight="bold", color=INK, pad=9)
            axis.set_xticks(range(len(labels)), labels, color=INK, fontsize=9.5)
            axis.set_yticks(range(len(labels)), labels, color=INK, fontsize=9.5)
            if row == 1:
                axis.set_xlabel("Predicted group", color=MUTED, fontsize=9, labelpad=7)
            if column == 0:
                axis.set_ylabel("Observed group", color=MUTED, fontsize=9, labelpad=8)
            axis.set_xticks(np.arange(-0.5, len(labels) - 0.5), minor=True)
            axis.set_yticks(np.arange(-0.5, len(labels) - 0.5), minor=True)
            axis.tick_params(which="both", length=0, pad=5)
            axis.grid(which="minor", color="white", linewidth=2)
            for spine in axis.spines.values():
                spine.set_visible(False)
            for i in range(len(labels)):
                for j in range(len(labels)):
                    proportion = fractions.iloc[i, j]
                    color = "white" if proportion >= 0.52 else INK
                    axis.text(j, i - 0.095, f"{proportion:.1%}", ha="center", va="center",
                              weight="bold", fontsize=12, color=color)
                    axis.text(j, i + 0.17, f"({counts.iloc[i, j]:,})", ha="center", va="center",
                              fontsize=8.5, color=color)
    color_axis = figure.add_axes((0.875, 0.27, 0.022, 0.39))
    colorbar = figure.colorbar(heatmap, cax=color_axis, ticks=np.linspace(0, 1, 5), format=PercentFormatter(1))
    colorbar.outline.set_visible(False)
    colorbar.ax.tick_params(length=0, pad=5, labelsize=8.6, labelcolor=MUTED)
    figure.text(0.06, 0.043, "Fitted samples.  Binary prediction cutoff: 0.5.  Ordinal prediction: most probable group.",
                fontsize=8.6, color=MUTED)
    return figure


def plot_m3_threshold_slope_tests(data: pd.DataFrame) -> plt.Figure:
    figure, axis = plt.subplots(figsize=(9.6, 4.3))
    figure.subplots_adjust(left=0.22, right=0.95, bottom=0.32, top=0.70)
    figure.text(0.06, 0.915, "M3 proportional-odds checks", fontsize=19, weight="bold", color=INK)
    figure.text(0.06, 0.842, "Survey-adjusted tests of slope differences between the two score thresholds",
                fontsize=10.5, color=MUTED)
    blocks = (("education", "Education"), ("income_PIR", "Poverty-income ratio"))
    strategies = (("partial", "Partial-marker", TEAL, "o", -0.14),
                  ("complete", "Complete-marker", BLUE, "s", 0.14))
    results = data.loc[data["model"].eq("M3")].set_index(["term", "strategy"])
    tested = results.loc[results["status"].eq("ok"), "p_value"]
    axis_max = min(1.0, max(0.6, (float(tested.max()) + 0.055) if not tested.empty else 0.6))
    axis.set_xlim(0, axis_max)
    axis.set_ylim(len(blocks) - 0.55, -0.43)
    axis.set_yticks(np.arange(len(blocks)), [label for _, label in blocks], color=INK, fontsize=10)
    axis.set_xlabel("Design-based Wald p-value", color=MUTED, fontsize=9.5, labelpad=6)
    axis.set_xticks(np.linspace(0, 0.6 if axis_max == 0.6 else axis_max, 7 if axis_max == 0.6 else 6))
    axis.tick_params(axis="both", length=0, pad=7, labelcolor=MUTED, labelsize=9)
    axis.grid(axis="x", color=GRID, linewidth=0.8)
    axis.set_axisbelow(True)
    axis.axvline(0.05, color=AMBER, linestyle=(0, (3, 3)), linewidth=1.1)
    axis.annotate("0.05", (0.05, 1), xycoords=("data", "axes fraction"), xytext=(0, 4),
                  textcoords="offset points", ha="center", va="bottom", fontsize=9, color=AMBER)
    for spine in axis.spines.values():
        spine.set_visible(False)
    for strategy, _, color, marker, offset in strategies:
        for index, (term, _) in enumerate(blocks):
            result = results.loc[(term, strategy)]
            y = index + offset
            if result["status"] != "ok" or pd.isna(result["p_value"]):
                axis.text(0.09, y, "Unavailable", va="center", color=MUTED, fontsize=9)
                continue
            p_value = result["p_value"]
            axis.scatter(p_value, y, s=46, color=color, marker=marker, zorder=3)
            anchor, align = (-7, "right") if p_value > axis_max * 0.93 else (8, "left")
            axis.annotate(f"{p_value:.3f}", (p_value, y), xytext=(anchor, 0), textcoords="offset points",
                          ha=align, va="center", fontsize=9, color=color)
    handles = [Line2D([], [], color=color, marker=marker, linestyle="none", label=label, markersize=6)
               for _, label, color, marker, _ in strategies]
    figure.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.052, 0.135), ncol=2,
                  frameon=False, fontsize=9.2, labelcolor=INK, handletextpad=0.4, columnspacing=1.7)
    figure.text(0.06, 0.091, "Score thresholds: 1+ versus 0 and 2+ versus 0 or 1.  The tests cover the two predictor blocks shown.",
                fontsize=8.6, color=MUTED)
    figure.text(0.06, 0.053, "Here, p ≥ 0.05 means the evidence is inconclusive about whether the slopes differ.",
                fontsize=8.6, color=MUTED)
    return figure

# The source CSV and output PNG share a name.
PLOTS = {
    "sample_flow": plot_sample_flow,
    "risk_group_counts": plot_risk_group_counts,
    "scoring_sensitivity_counts": plot_scoring_sensitivity_counts,
    "08_15_design_based_pvalues": plot_design_based_pvalues,
    "09_10_model_comparison": plot_model_comparison,
    "09_10_model_coefficients": plot_model_coefficients,
    "09_10_ordinal_threshold_checks": plot_ordinal_threshold_checks,
    "m3_fit_metrics": plot_m3_fit_metrics,
    "m3_confusion_matrices": plot_m3_confusion_matrices,
    "m3_threshold_slope_tests": plot_m3_threshold_slope_tests,
}


def main():
    plt.switch_backend("Agg")
    figure_dir = Path(__file__).resolve().parent
    stats_dir = figure_dir.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=stats_dir / "results")
    parser.add_argument("--output", type=Path, default=figure_dir)
    args = parser.parse_args()

    args.output.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(STYLE), TemporaryDirectory(prefix=".render-", dir=args.output) as tmp:
        staging = Path(tmp)
        for name, draw in PLOTS.items():
            source = args.results / f"{name}.csv"
            fig = draw(pd.read_csv(source))
            try:
                fig.savefig(
                    staging / f"{name}.png",
                    dpi=160,
                    bbox_inches="tight",
                    pad_inches=0.18,
                    metadata={"Description": f"Source: {source.name}"},
                )
            finally:
                plt.close(fig)
        for name in PLOTS:
            image = f"{name}.png"
            (staging / image).replace(args.output / image)
    print(f"Saved {len(PLOTS)} figures to {args.output}")


if __name__ == "__main__":
    main()
