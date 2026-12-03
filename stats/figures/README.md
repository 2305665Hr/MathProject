# NHANES 图表 / NHANES figures

每张结果图由 `stats/results/` 中同名的 CSV 生成。表格中可以直接打开分析代码、原始表和 PNG。图片用英文标注，方便在组会或报告中展示。

Each results figure is generated from the CSV with the same name in `stats/results/`. The table links the analysis code, source table, and saved PNG.

## 代码流程图 / Code flow diagrams

| Python 文件 / Script | 对应流程图 / Diagram | 展示内容 / What it shows |
| --- | --- | --- |
| [`01_data_cleaning.py`](../../01_data_cleaning.py) | [数据清洗 / Data cleaning](../../visuals/01_data_cleaning.svg) | 合并源文件和筛选成年人 / Source-file merge and adult cohort |
| [`02_risk_score_construction.py`](../../02_risk_score_construction.py) | [风险评分 / Risk scoring](../../visuals/02_risk_score.svg) | 七指标、白细胞筛查及两种评分规则 / Markers, WBC screening and scoring rules |
| [`prepare_scores.py`](../prepare_scores.py) | [模型数据准备 / Model data preparation](../prepare_scores.svg) | 校验 Step 02 输出并整理模型字段 / Validate and adapt Step 02 output |
| [`survey_models.py`](../survey_models.py) | [加权模型 / Survey-weighted models](../survey_models.svg) | 抽样设计及二元和有序模型的 M0–M3 调整 / Survey design and regression adjustment stages |
| [`run_statistics.py`](../run_statistics.py) | [统计执行流程 / Statistical analysis](../run_statistics.svg) | 执行 Wald 检验、回归、诊断并导出结果 / Run tests, regressions and diagnostics and export the results |
| [`model_diagnostics.py`](../model_diagnostics.py) | [模型诊断 / Model diagnostics](../model_diagnostics.svg) | M3 拟合样本内表现和跨阈值斜率检验 / M3 in-sample metrics and cross-cutoff tests |

## 代码、CSV 与图片 / Code, source table and image

| 主题 / Topic | 分析代码 / Analysis | 结果表 / Source CSV | 图片 / Saved PNG |
| --- | --- | --- | --- |
| 样本流程 / Sample flow | [`sample_flow()`](../run_statistics.py#L139) · [`prepare_scores()`](../prepare_scores.py#L57) | [CSV](../results/sample_flow.csv) | [PNG](sample_flow.png) |
| 评分分组 / Risk groups | [`score_distribution()`](../run_statistics.py#L152) | [CSV](../results/risk_group_counts.csv) | [PNG](risk_group_counts.png) |
| 筛查敏感性 / Scoring scenarios | [`sensitivity_counts()`](../run_statistics.py#L163) | [CSV](../results/scoring_sensitivity_counts.csv) | [PNG](scoring_sensitivity_counts.png) |
| 加权 Wald 检验 / Survey-weighted Wald tests | [`design_based_tests()`](../run_statistics.py#L40) | [CSV](../results/08_15_design_based_pvalues.csv) | [PNG](08_15_design_based_pvalues.png) |
| M0–M3 模型设定 / Model specifications | [`regression_results()`](../run_statistics.py#L58) · [模型公式 / Formulas](../survey_models.py#L30) | [CSV](../results/09_10_model_comparison.csv) | [PNG](09_10_model_comparison.png) |
| 回归 OR / Regression odds ratios | [二元 / Binary](../survey_models.py#L129) · [有序 / Ordinal](../survey_models.py#L172) | [CSV](../results/09_10_model_coefficients.csv) | [PNG](09_10_model_coefficients.png) |
| 分阈值回归 / Cutoff-specific fits | [`regression_results()`](../run_statistics.py#L58) | [CSV](../results/09_10_ordinal_threshold_checks.csv) | [PNG](09_10_ordinal_threshold_checks.png) |
| M3 加权拟合指标 / M3 weighted metrics | [`run_diagnostics()`](../model_diagnostics.py#L148) | [CSV](../results/m3_fit_metrics.csv) | [PNG](m3_fit_metrics.png) |
| M3 混淆矩阵 / M3 classification | [`confusion_summary()`](../model_diagnostics.py#L41) | [CSV](../results/m3_confusion_matrices.csv) | [PNG](m3_confusion_matrices.png) |
| 比例优势检验 / Proportional odds checks | [`threshold_slope_tests()`](../model_diagnostics.py#L77) | [CSV](../results/m3_threshold_slope_tests.csv) | [PNG](m3_threshold_slope_tests.png) |

[统计结果使用说明 / Guide to the statistical results](../README.md) · [运行记录 / Run metadata](../results/inference_audit.json)

## 图片预览 / Results gallery

### 样本与风险评分 / Sample and risk scores

![Participant flow branching into complete-marker and partial-marker scoring](sample_flow.png)

![Unweighted counts for risk groups 0, 1 and 2+ by scoring strategy](risk_group_counts.png)

![Scoring counts across the four pregnancy and WBC screening scenarios](scoring_sensitivity_counts.png)

### 检验与模型 / Tests and models

![P-values for the seven design-based Wald tests of the unrounded partial score](08_15_design_based_pvalues.png)

![Covariates in the four nested regression models and fit convergence](09_10_model_comparison.png)

![M3 education and income odds ratios and 95% confidence intervals](09_10_model_coefficients.png)

![Odds ratios from M3 binary fits at the two ordinal score cutoffs](09_10_ordinal_threshold_checks.png)

### 模型诊断 / Model diagnostics

![Survey-weighted in-sample M3 classification and AUC metrics](m3_fit_metrics.png)

![Binary and ordinal confusion matrices with survey-weighted row shares](m3_confusion_matrices.png)

![Design-based p-values for the education and income cross-cutoff slope tests](m3_threshold_slope_tests.png)

## 重新生成图片 / Regenerate the PNGs

从仓库根目录执行以下命令。修改模型或评分后，先[重新生成结果 CSV](../results/README.md)，再运行绘图脚本。

Run these commands from the repository root. After updating the models or scores, [rebuild the result CSVs](../results/README.md) before rendering the figures.

```sh
python -m pip install -r stats/requirements.txt
python stats/figures/plot_results.py
```
