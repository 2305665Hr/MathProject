# NHANES 统计结果使用说明

统计结果在 [`results/`](results/) 中，使用 Step 02 导出的主分析评分。见导师前，先打开 **样本流程表、模型设定表和回归系数表**。其余表格按下面的问题查找。

## 导师问到什么，打开哪张 CSV

| 导师可能问 | 打开文件 | 现场看哪里 |
| --- | --- | --- |
| 一开始有多少人？排除了多少？最终多少人进模型？ | [`sample_flow.csv`](results/sample_flow.csv) | `stage` 和 `n`。先说明 5,769 名成年人中排除了 65 名确认妊娠者，再区分可评分人数和最终回归人数。 |
| 风险评分的 0、1、2+ 各有多少人？完整评分和部分评分有什么差别？ | [`risk_group_counts.csv`](results/risk_group_counts.csv) | 按 `strategy` 分开看 `risk_group` 和 `n`。这里列的是未经抽样权重加权的实际人数。 |
| 如果纳入孕妇或改变白细胞筛查规则，评分样本会变多少？ | [`scoring_sensitivity_counts.csv`](results/scoring_sensitivity_counts.csv) | 对比四种 `scenario` 的 `adults`、`complete_n`、`partial_n` 和 `albumin_masked_n`。这张表检查样本量和分组人数的变化。 |
| 年龄、教育、收入等变量与风险评分的总体关联显著吗？ | [`08_15_design_based_pvalues.csv`](results/08_15_design_based_pvalues.csv) | 用 `description` 确认检验和调整变量，再看 `n`、`F` 和 `p_value`。7 项 Wald 检验使用未取整的部分评分，检验的是变量的总体关联。 |
| M0 到 M3 分别加了哪些变量？是同一批人吗？模型收敛了吗？ | [`09_10_model_comparison.csv`](results/09_10_model_comparison.csv) | 固定 `strategy` 和 `type`，比较四档模型的 `formula`、`n` 和 `converged`。 |
| 教育或收入的 OR 是多少？逐步调整后变化多大？ | [`09_10_model_coefficients.csv`](results/09_10_model_coefficients.csv) | 固定 `strategy`、`type` 和 `term`，从 M0 到 M3 比较 `OR` 及其 95% 置信区间 `OR_low95`、`OR_high95`。需要原始系数时看 `coef` 和 `SE`。 |
| 二元模型的 AUC、敏感度和特异度怎么样？有序模型的分类准确率是多少？ | [`m3_fit_metrics.csv`](results/m3_fit_metrics.csv) | 按 `strategy` 和 `type` 筛选，在 `metric` 找对应指标，读 `weighted_value`。这些是拟合样本内的加权指标。这里记录的是 ROC 曲线下面积，展示曲线需要另外绘图。 |
| 模型经常把哪一组分错了？ | [`m3_confusion_matrices.csv`](results/m3_confusion_matrices.csv) | 一行是一个真实组 `observed` 与预测组 `predicted` 的组合。看 `unweighted_n` 的人数，或看 `weighted_share_within_observed` 的组内加权比例。 |
| 将风险按“至少 1 分”和“至少 2 分”分开拟合时，教育或收入的 OR 各是多少？ | [`09_10_ordinal_threshold_checks.csv`](results/09_10_ordinal_threshold_checks.csv) | 比较 `model=threshold_ge1` 和 `threshold_ge2` 的同一 `term`。`ordinal_M3_education` 和 `ordinal_M3_income` 行记录的是有序 M3 模型内的总体关联检验。 |
| 教育或收入的系数跨两个阈值是否相同？比例优势假设检查到哪一步？ | [`m3_threshold_slope_tests.csv`](results/m3_threshold_slope_tests.csv) | 用 `term` 区分教育与家庭收入贫困比（PIR），看 `F`、`p_value` 和 `status`。检验范围是这两组系数。解释结果时，把结论限定在这两个变量。 |

### 现场演示的筛选例子

导师问「低收入和风险评分的关联，在调整后还有多大？」时，打开[回归系数表](results/09_10_model_coefficients.csv)，选 `strategy=partial`、`type=binary`、`model=M3`，在 `term` 找 PIR < 1 的行。这里的参照组是 PIR ≥ 5。当前结果的 **OR 约为 1.72，95% CI 为 1.32–2.23**。把 `model` 切到 M0–M2，就可以解释估计值随调整怎么变。

如果导师问到样本数，先说清这是**可评分人数**还是**回归人数**。完整评分是 5,031 人可评分、4,641 人进回归。部分评分是 5,035 人可评分、4,645 人进回归。

## 代码和运行记录

| 文件 | 用途 |
| --- | --- |
| [`run_statistics.py`](run_statistics.py) | 统计分析入口。读取 Step 02 的 `nhanes_scored.csv`，运行检验和回归，再导出结果。 |
| [`prepare_scores.py`](prepare_scores.py) | 检查 Step 02 的评分、分组与样本资格，把它们转换成分析代码所需的列。导师问「回归读的是什么数据」时打开这里。 |
| [`survey_models.py`](survey_models.py) | 保存模型公式、加权拟合和抽样设计下的标准误计算。导师问「具体怎么拟合」时打开这里。 |
| [`model_diagnostics.py`](model_diagnostics.py) | 计算 M3 的 AUC、混淆矩阵和阈值系数检验。导师问「模型表现或比例优势怎么检查」时打开这里。 |
| [`requirements.txt`](requirements.txt) | 记录复跑所需的 Python 包版本。 |
| [`results/README.md`](results/README.md) | 给出从 Step 01 到统计结果的复跑命令，并解释与 11 月 24 日报告的评分人数差异。 |
| [`results/inference_audit.json`](results/inference_audit.json) | 记录本次运行的输入、抽样设计、检验和模型数量、样本数及软件版本。脚本重跑时自动更新。 |

已经生成 Step 02 的评分 CSV 时，在仓库根目录运行 `python stats/run_statistics.py` 即可重做统计。 [查看完整复跑步骤](results/README.md)
