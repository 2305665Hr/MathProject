# NHANES 统计结果使用说明 / Guide to the NHANES statistical results

统计结果在 [`results/`](results/) 中，使用 Step 02 导出的主分析评分。见导师前，先打开 **样本流程表、模型设定表和回归系数表**。其余表格按下面的问题查找。

The tables in [`results/`](results/) use the primary-analysis scores exported by Step 02. Before meeting your supervisor, open the **sample flow, model specification and coefficient tables**. Use the questions below to find the other tables.

每张统计图都附对应的代码和 CSV，可在[图表目录](figures/)直接预览。

Preview the figures and open the corresponding analysis code and CSV in the [figure gallery](figures/).

## 导师问到什么，打开哪张 CSV / Which CSV should I show my supervisor?

| 导师可能问 / Supervisor's question | 打开文件 / File | 现场看哪里 / What to look at |
| --- | --- | --- |
| 一开始有多少人？排除了多少？最终多少人进模型？<br>How many adults did we start with, exclude and include in the regression? | [`sample_flow.csv`](results/sample_flow.csv) | `stage` 和 `n`。先说明 5,769 名成年人中排除了 65 名确认妊娠者，再区分可评分人数和最终回归人数。<br>Read `stage` and `n`. Of the 5,769 adults, 65 were excluded for confirmed pregnancy. Then distinguish adults with a valid score from those who entered the regression. |
| 风险评分的 0、1、2+ 各有多少人？完整评分和部分评分有什么差别？<br>How many adults scored 0, 1 or 2+ under complete-marker and partial-marker scoring? | [`risk_group_counts.csv`](results/risk_group_counts.csv) | 按 `strategy` 分开看 `risk_group` 和 `n`。这里列的是未经抽样权重加权的实际人数。<br>Read `risk_group` and `n` for each `strategy`. These are unweighted participant counts. |
| 如果纳入孕妇或改变白细胞筛查规则，评分样本会变多少？<br>How do the scoring samples change if we include pregnant participants or change the white blood cell screening rule? | [`scoring_sensitivity_counts.csv`](results/scoring_sensitivity_counts.csv) | 对比四种 `scenario` 的 `adults`、`complete_n`、`partial_n` 和 `albumin_masked_n`。这张表检查样本量和分组人数的变化。<br>Compare `adults`, `complete_n`, `partial_n` and `albumin_masked_n` across the four `scenario` values. This table tracks changes in sample sizes and score-group counts. |
| 年龄、教育、收入等变量与风险评分的总体关联显著吗？<br>Are age, education, income and the other variables associated with the risk score in the overall tests? | [`08_15_design_based_pvalues.csv`](results/08_15_design_based_pvalues.csv) | 用 `description` 确认检验和调整变量，再看 `n`、`F` 和 `p_value`。7 项 Wald 检验使用未取整的部分评分，检验的是变量的总体关联。<br>Check `description` for the test and adjustment variables, then read `n`, `F` and `p_value`. The seven design-based Wald F tests assess overall associations with the unrounded partial-marker risk score. |
| M0 到 M3 分别加了哪些变量？是同一批人吗？模型收敛了吗？<br>Which variables were added from M0 to M3? Did the models use the same participants and did they converge? | [`09_10_model_comparison.csv`](results/09_10_model_comparison.csv) | 固定 `strategy` 和 `type`，比较四档模型的 `formula`、`n` 和 `converged`。<br>Keep `strategy` and `type` fixed and compare `formula`, `n` and `converged` across the four models. |
| 教育或收入的 OR 是多少？逐步调整后变化多大？<br>What are the odds ratios for education and income? How do they change with adjustment? | [`09_10_model_coefficients.csv`](results/09_10_model_coefficients.csv) | 固定 `strategy`、`type` 和 `term`，从 M0 到 M3 比较 `OR` 及其 95% 置信区间 `OR_low95`、`OR_high95`。需要原始系数时看 `coef` 和 `SE`。<br>Keep `strategy`, `type` and `term` fixed. Compare `OR` and its 95% confidence limits `OR_low95` and `OR_high95` from M0 to M3. Read `coef` and `SE` for the estimated log-odds coefficient and its standard error. |
| 二元模型的 AUC、敏感度和特异度怎么样？有序模型的分类准确率是多少？<br>What are the binary AUC, sensitivity and specificity, and how accurate is the ordinal classifier? | [`m3_fit_metrics.csv`](results/m3_fit_metrics.csv) | 按 `strategy` 和 `type` 筛选，在 `metric` 找对应指标，读 `weighted_value`。这些是拟合样本内的加权指标。这里记录的是 ROC 曲线下面积，展示曲线需要另外绘图。<br>Filter by `strategy` and `type`, find the `metric` and read `weighted_value`. These are survey-weighted in-sample measures. AUC is the area under the ROC curve. Plot the curve separately if needed. |
| 模型经常把哪一组分错了？<br>Which score groups does the model tend to misclassify? | [`m3_confusion_matrices.csv`](results/m3_confusion_matrices.csv) | 一行是一个真实组 `observed` 与预测组 `predicted` 的组合。看 `unweighted_n` 的人数，或看 `weighted_share_within_observed` 的组内加权比例。<br>Each row pairs an `observed` group with a `predicted` group. Read the number of people in `unweighted_n` or the survey-weighted proportion within the observed group in `weighted_share_within_observed`. |
| 将风险按“至少 1 分”和“至少 2 分”分开拟合时，教育或收入的 OR 各是多少？<br>What are the education or income odds ratios at the two score cutoffs? | [`09_10_ordinal_threshold_checks.csv`](results/09_10_ordinal_threshold_checks.csv) | 比较 `model=threshold_ge1` 和 `threshold_ge2` 的同一 `term`。`ordinal_M3_education` 和 `ordinal_M3_income` 行记录的是有序 M3 模型内的总体关联检验。<br>Compare the same `term` in `threshold_ge1` (1+ versus 0) and `threshold_ge2` (2+ versus 0–1). These are separate binary fits with M3 adjustment. The `ordinal_M3_education` and `ordinal_M3_income` rows report overall association tests within the ordinal M3 model. |
| 教育或收入的系数跨两个阈值是否相同？比例优势假设检查到哪一步？<br>Do the education or income coefficients differ across the cutoffs under the proportional odds assumption? | [`m3_threshold_slope_tests.csv`](results/m3_threshold_slope_tests.csv) | 用 `term` 区分教育与家庭收入贫困比（PIR），看 `F`、`p_value` 和 `status`。检验范围是这两组系数。解释结果时，把结论限定在这两个变量。<br>Use `term` to select education or the family poverty-income ratio (PIR), then read `F`, `p_value` and `status`. These design-based tests check each of the two coefficient blocks across the cutoffs. Interpret the findings for those blocks. |

### 现场演示的筛选例子 / Worked example

导师问「低收入和风险评分的关联，在调整后还有多大？」时，打开[回归系数表](results/09_10_model_coefficients.csv)，选 `strategy=partial`、`type=binary`、`model=M3`，在 `term` 找 PIR < 1 的行。这里的参照组是 PIR ≥ 5。当前结果的 **OR 约为 1.72，95% CI 为 1.32–2.23**。把 `model` 切到 M0–M2，就可以解释估计值随调整怎么变。

If your supervisor asks how strongly low income is associated with the risk score after adjustment, open the [coefficient table](results/09_10_model_coefficients.csv). Select `strategy=partial`, `type=binary` and `model=M3`, then find the PIR < 1 contrast in `term`. The reference group is PIR ≥ 5. The estimated **odds ratio is 1.72 (95% CI 1.32–2.23)**. Switch to M0–M2 to see how the estimate changes with adjustment.

如果导师问到样本数，先说清这是**可评分人数**还是**回归人数**。完整评分是 5,031 人可评分、4,641 人进回归。部分评分是 5,035 人可评分、4,645 人进回归。

When reporting sample sizes, distinguish adults with a **valid risk score** from those **included in regression**. Complete-marker scoring yielded 5,031 valid scores and 4,641 regression participants. Partial-marker scoring yielded 5,035 valid scores and 4,645 regression participants.

## 代码和运行记录 / Code and run records

四张统计流程图与同名 Python 文件放在此目录。十张结果图片和绘图代码放在 [figures/](figures/)。

Each workflow SVG sits beside its same-named Python file. The ten results figures and their renderer are in [figures/](figures/).

| 文件 / File | 用途 / Purpose |
| --- | --- |
| [`run_statistics.py`](run_statistics.py) | 统计分析入口。读取 Step 02 的 `nhanes_scored.csv`，运行检验和回归，再导出结果。<br>The entry point for the statistical analysis. It reads the Step 02 `nhanes_scored.csv`, runs the tests and regressions, and exports the results. |
| [`prepare_scores.py`](prepare_scores.py) | 检查 Step 02 的评分、分组与样本资格，把它们转换成分析代码所需的列。导师问「回归读的是什么数据」时打开这里。<br>Validates the Step 02 scores, groups and eligibility flags and maps them to the columns the models need. Show this when asked what data went into the regressions. |
| [`survey_models.py`](survey_models.py) | 保存模型公式、加权拟合和抽样设计下的标准误计算。导师问「具体怎么拟合」时打开这里。<br>Contains the model formulas, survey-weighted fitting and design-based standard errors. Show this when asked how the models were fitted. |
| [`model_diagnostics.py`](model_diagnostics.py) | 计算 M3 的 AUC、混淆矩阵和阈值系数检验。导师问「模型表现或比例优势怎么检查」时打开这里。<br>Computes the M3 AUC, confusion matrices and cross-cutoff slope tests. Show this when asked how classification or the proportional odds assumption was checked. |
| [`requirements.txt`](requirements.txt) | 记录复跑所需的 Python 包版本。<br>Lists the Python package versions needed to reproduce the analysis. |
| [`results/README.md`](results/README.md) | 给出从 Step 01 到统计结果的复跑命令，并解释与 11 月 24 日报告的评分人数差异。<br>Gives the commands for reproducing the statistics from Step 01 and explains the score-count difference from the 24 November report. |
| [`results/inference_audit.json`](results/inference_audit.json) | 记录本次运行的输入、抽样设计、检验和模型数量、样本数及软件版本。脚本重跑时自动更新。<br>Records the input file, survey design, numbers of tests and fits, sample sizes and software versions. It updates whenever the script is rerun. |

已经生成 Step 02 的评分 CSV 时，在仓库根目录运行 `python stats/run_statistics.py` 即可重做统计。 [查看完整复跑步骤](results/README.md)

Once Step 02 has produced the scored CSV, rerun the statistics from the repository root with `python stats/run_statistics.py`. [Full reproduction steps](results/README.md)
