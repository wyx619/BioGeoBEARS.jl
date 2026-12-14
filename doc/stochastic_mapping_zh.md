# 生物地理随机映射

[English](stochastic_mapping.md) · [目录](README_zh.md) · [项目首页](../README_zh.md)

随机映射在给定树、末端观测和拟合模型的条件下抽样演化历史。每张图包含节点状态、分化事件和沿枝事件。以下代码接续[时间分层](stratification_zh.md)的示例。

~~~julia
tiplikes = tip_condlikes(tree, tips;
    max_range_size = states.max_range_size,
    include_null_range = states.include_null_range)
maps, rng = run_bsm(tree, states, fit.model, strata, tiplikes;
    seedval = 40, n_maps = 2, return_rng = true)
tables = [bsm_tables(map, tree) for map in maps]
simulate_source_areas!(tables, states, rng)
counts = count_ana_clado_events(tables, states; timeperiod = (1.0, 2.0))
display(counts.summary_counts_BSMs)
~~~

批量生成大量映射时，可用 `run_bsm_parallel` 在 Julia 多线程间共享准备数据，同时为每张映射保留独立随机流。`n_maps > 1` 时，相同种子下其结果与 `run_bsm` 一致；`n_maps = 1` 时直接走串行快速路径。非分层并行接口总返回 `(maps, rng)`，分层接口默认只返回 `maps`，设置 `return_rng = true` 才同时返回随机数状态。使用多线程启动 Julia 即可启用并行。

两张图分别使用种子 41 和 42。抽样扩散源区时，接着使用返回的随机流。若源区权重随时间变化，通过 `dmat` 和 `times` 向 `simulate_source_areas!` 显式传入矩阵和时间边界。恰好位于边界的事件使用较老地层的矩阵。

计数区间包含较年轻的边界，不包含较老的边界。省略 `timeperiod` 可统计整棵树。对非分层拟合，先取 `ap = ancprobs(fit)`，再调用 `run_bsm(tree, states, fit.model, ap.downpass, ap; seedval = 40, n_maps = 2)`，即可同时得到映射和随机流。
