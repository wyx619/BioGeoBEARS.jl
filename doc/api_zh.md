# API 约定

[English](api.md) · [目录](README_zh.md) · [项目首页](../README.md)

| 任务 | 入口 | 返回结果 |
| --- | --- | --- |
| 读取树 | `read_tree` | `BGTree` |
| 读写分布观测 | `read_lagrange_phylip`、`write_lagrange_phylip` | `TipRanges` 或输出路径 |
| 枚举分布区并对齐观测 | `StateSpace`、`tip_condlikes` | 有序状态和末端乘状态的似然矩阵 |
| 拟合或计算似然 | `fit_model`、`loglikelihood`、`stratified_loglikelihood` | `BGBFit` 或对数似然 |
| 汇总拟合与祖先重建 | `fit_summary`、`summary_table`、`ancprobs` | 拟合摘要、模型比较表或 `AncestralProbs` |
| 跨树拟合与汇总 | `fit_multiple_trees`、`summarize_tree_ancestry` | 按输入顺序排列的结果或匹配后的概率矩阵 |
| 抽样历史与汇总事件 | `run_bsm`、`bsm_tables`、`simulate_source_areas!`、`count_ana_clado_events` | 映射、事件表和计数 |
| 从已知根状态正向模拟 | `simulate_biogeog_history` | 节点与子代状态编号 |

末端编号为 `1` 到 `ntips(tree)`，根节点编号用 `root_node(tree)` 获取。状态编号遵循 `StateSpace` 的顺序。若包含空分布区，它排在第一位。非空状态按分布区大小分组，组内按区域编号排序。

用 `methods(fit_model)` 查看参数签名，用 `@doc Stratification` 查看构造函数帮助。为便于复现，保存输入树、地理观测、时间边界、区域顺序、模型选项、软件包版本和随机种子。
