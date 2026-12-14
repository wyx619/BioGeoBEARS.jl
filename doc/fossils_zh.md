# 化石与不完全检出

[English](fossils.md) · [目录](README_zh.md) · [项目首页](../README_zh.md)

如果化石已在树上，为每个化石末端提供分布数据并保留其枝长。若化石只能证明某些区域存在，把其他区域编码为 `?`，并启用 `use_ambiguities = true`。

如果位置不确定，可直接构造 `FossilRecord`，或用 `read_fossils` 读取制表符分隔文件。TSV 必填列只有 `fossil_taxon`、`min_age` 和 `max_age`；`min_age` 是较年轻边界，`max_age` 是较古老边界。要成功放置并追加分布，记录还需要有效的类群或物种约束以及分布编码。

~~~julia
using Random

records = [FossilRecord(
    fossil_taxon = "f1",
    min_age = 1.0,
    max_age = 2.0,
    range_coded = "100",
    is_mrca_of = tree.tip_labels[1],
    and_mrca_of = tree.tip_labels[2],
    geog_constraint = "presence-only",
)]
tree_with_fossils, added = add_fossils_randomly(tree, records; rng = Xoshiro(42))
tips_with_fossils = add_fossil_ranges(tips, added, records)
fit = fit_model(tree_with_fossils, states, tips_with_fossils, Model(:DEC);
    use_ambiguities = true, calc_ancprobs = true)
~~~

设置 `geog_constraint = "presence-only"` 后，添加分布记录时会把零编码改为未知。默认化石侧枝长度为 `1e-7`，而似然把短于 `1e-6` 的枝按 hook 处理，因此示例创建的是短 hook 侧枝。需要普通长度化石枝时，应显式设置 `brlen_of_side_branch`。

查看 `added` 可确认哪些化石成功放置。缺少或无法匹配 specifier 的记录可能被静默跳过，`constraint_type == "fixnode"` 的行也不会作为末端加入。使用时间分层时，拟合前检查新增节点年龄与地层边界的距离。

对于计数数据，用 `read_detections` 和 `read_controls` 读取检出和对照计数。两表的 OTU 行顺序、区域列顺序以及状态空间顺序必须完全一致。调用 `tiplikes_wDetectionModel(tree, states, detections, controls; mean_frequency = 0.1, dp = 1.0, fdp = 0.0)` 计算末端似然，再把矩阵传给 `fit_model`。
