# 化石与不完全检出

[English](fossils.md) · [目录](README_zh.md) · [项目首页](../README.md)

如果化石已在树上，为每个化石末端提供分布数据并保留其枝长。若化石只能证明某些区域存在，把其他区域编码为 `?`，并启用 `use_ambiguities = true`。

如果位置不确定，用 `read_fossils` 读取制表符分隔的文件，或直接构造 `FossilRecord`。记录包含化石年龄区间、类群或物种约束及分布编码。设置 `geog_constraint = "presence-only"` 后，添加分布记录时会把零编码改为未知。

~~~julia
using Random

records = read_fossils("fossils.tsv")
tree_with_fossils, added = add_fossils_randomly(tree, records; rng = MersenneTwister(42))
tips_with_fossils = add_fossil_ranges(tips, added, records)
fit = fit_model(tree_with_fossils, states, tips_with_fossils, Model(:DEC);
    use_ambiguities = true, calc_ancprobs = true)
~~~

查看 `added` 可确认哪些化石成功放置。使用时间分层时，拟合前检查新增节点年龄与地层边界的距离。

对于计数数据，用 `read_detections` 和 `read_controls` 读取检出和对照计数。两表的分类单元和区域标签须一致，区域列须按状态空间排列。调用 `tiplikes_wDetectionModel(tree, states, detections, controls; mean_frequency, dp, fdp)` 计算末端似然，再把矩阵传给 `fit_model`。在这套流程中，检出模型参数在构建矩阵时指定。
