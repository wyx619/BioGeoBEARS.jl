# API 参考

[English](api.md) · [目录](README_zh.md) · [项目首页](../README_zh.md)

本页按工作流程列出 `BioGeoBEARS` 的公共 API。完整签名和关键字参数见源码中的 docstring。

## 树与遍历

| API | 用途 |
| --- | --- |
| `BGTree`、`read_tree` | 有根二叉树类型和 Newick 读取 |
| `ntips`、`nnodes`、`root_node` | 末端数、节点数和根节点编号 |
| `is_tip`、`is_internal`、`is_root` | 节点类型判断 |
| `parent_node`、`left_child`、`right_child` | 拓扑访问 |
| `branch_length`、`root_edge` | 枝长和根茎长度 |
| `pruning_order` | 剪枝序 |
| `node_depths`、`tree_height`、`node_times_bp` | 节点深度、树高和年龄 |
| `prt_table` | R 风格节点表 |
| `check_tree` | 检查树结构 |

## 状态空间与末端分布

| API | 用途 |
| --- | --- |
| `StateSpace` | 地理分布区状态空间 |
| `TipRanges` | 末端—区域观测矩阵 |
| `nareas`、`nstates` | 区域数和状态数 |
| `numstates_from_numareas` | 不物化状态空间时计算状态数 |
| `state_text`、`states_list_text`、`state_index` | 状态标签和索引 |
| `tip_range`、`has_ambiguity`、`tip_condlikes` | 末端分布和似然辅助 |
| `prune_states` | 用允许区域矩阵限制状态空间 |

## 输入与配置

| API | 用途 |
| --- | --- |
| `read_lagrange_phylip`、`write_lagrange_phylip` | 读取和写入 PHYLIP 分布数据 |
| `read_area_matrix` | 读取带名称的区域矩阵 |
| `read_times` | 读取时间分层边界 |
| `read_matrix_with_names` | 读取带行列名称的数值矩阵 |
| `read_areas_allowed`、`read_areas_adjacency` | 读取逐层约束矩阵 |

## 模型与参数

| API | 用途 |
| --- | --- |
| `Model`、`Param` | 模型和参数元数据 |
| `param`、`params_table`、`set_param!` | 查看和修改参数 |
| `is_free`、`free_names`、`free_values` | 查看自由参数 |
| `init_params`、`lower_bounds`、`upper_bounds` | 优化器初始值和边界 |
| `set_free_values!`、`update_linked!`、`linked` | 设置和更新关联参数 |
| `model_name` | 模型显示名称 |

## 速率、分化与转移

| API | 用途 |
| --- | --- |
| `qmatrix`、`row_sums` | 扩散速率矩阵和行和 |
| `CladogenesisWeights`、`cladogenesis_weights` | 分化事件表 |
| `relative_probabilities_of_subsets` | 子集 maxent 权重 |
| `relative_probabilities_of_vicariants` | 替代事件 maxent 权重 |
| `maxent_probs` | maxent 概率辅助函数 |
| `transition_matrix` | 稠密 `exp(tQ)` |
| `apply_transition`、`apply_transition_transpose` | 矩阵—向量转移作用 |

对大型稀疏速率矩阵和非负 `t`，`apply_transition` 与
`apply_transition_transpose` 使用 uniformization，不会构造稠密 `exp(tQ)`。较大的
`rate × time` 会被拆成多个稀疏步骤，因此长枝和优化中的较大试探速率仍走稀疏路径。
`transition_matrix` 始终返回稠密矩阵，适用于小矩阵或显式检查。

## 似然与祖先重建

| API | 用途 |
| --- | --- |
| `DownpassResult`、`downpass` | 剪枝序似然计算 |
| `loglikelihood` | 树的对数似然 |
| `AncestralProbs`、`ancestral_probs` | 祖先状态边际概率 |

## 时间分层

| API | 用途 |
| --- | --- |
| `Stratification` | 时间边界和逐层约束 |
| `tree_pieces` | 分层树片段分解 |
| `stratified_loglikelihood`、`stratified_condlikes` | 分层似然计算 |
| `stratified_ancestral_probs` | 分层祖先重建 |
| `StratifiedBSMInputs`、`stratified_bsm_inputs` | 分层映射准备数据 |
| `stratified_branch_top_probs` | 子枝枝顶状态概率 |

## 拟合与模型选择

| API | 用途 |
| --- | --- |
| `fit_model` | 最大似然拟合，满足条件的非分层拟合自动并行计算子树 |
| `fit_model_parallel` | 当 `nstarts > 1` 且 `early_stop_tolerance = Inf` 时可并行优化独立起点 |
| `BGBFit` | 保存拟合模型、对数似然、评估次数和收敛诊断 |
| `nparams`、`paramvalue`、`ancprobs`、`fit_summary` | 拟合结果访问 |
| `fit_multiple_trees`、`summarize_tree_ancestry` | 多树拟合和汇总 |
| `aic`、`aicc`、`akaike_weights`、`summary_table` | 模型比较 |

线程选择规则及筛选对 `fit.nfevals` 的影响见[模型拟合与比较](fitting_zh.md)。

## 化石与不完全检出

| API | 用途 |
| --- | --- |
| `FossilRecord`、`read_fossils`、`fossil_records` | 化石记录和 TSV 输入 |
| `add_hook` | 添加直接化石钩子 |
| `possible_fossil_branches` | 候选放置枝 |
| `add_fossil_randomly`、`add_fossils_randomly` | 随机放置化石 |
| `add_fossil_ranges` | 追加化石分布观测 |
| `DetectionCounts`、`read_detections`、`read_controls` | 检出和对照计数表 |
| `calc_obs_like`、`Pdata_given_rangerow` | 观测似然辅助 |
| `tiplikes_wDetectionModel` | 检出模型末端似然 |

## 随机映射与模拟

| API | 用途 |
| --- | --- |
| `AnaEvent`、`BSMResult` | 沿枝事件和映射结果类型 |
| `stochastic_map`、`stochastic_map_branch` | 条件历史抽样 |
| `stochastic_map_stratified` | 单张分层历史 |
| `run_bsm`、`run_bsm_parallel` | 串行或并行批量映射 |
| `simulate_biogeog_history` | 正向节点状态模拟 |

## 事件表与汇总

| API | 用途 |
| --- | --- |
| `CladoEventRow`、`AnaEventRow`、`BSMTables` | 事件表类型 |
| `bsm_tables` | 将映射转换为事件表 |
| `simulate_source_areas!` | 抽样扩散源区 |
| `uniquify_clado_events` | 标准化分化事件标签 |
| `count_clado_dispersal_events` | 统计分化扩散事件 |
| `count_ana_dispersal_events` | 统计沿枝扩散事件 |
| `count_ana_clado_events` | 按类型和时间段汇总事件 |
| `calc_bsm_mean_node_states` | 多张映射的平均节点状态 |
| `print_counts_lists_to_file` | 写出事件计数表 |
