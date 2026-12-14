# 生物地理随机映射

[English](stochastic_mapping.md) · [目录](README_zh.md) · [项目首页](../README.md)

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

两张图分别使用种子 41 和 42。抽样扩散源区时，接着使用返回的随机流。若源区权重随时间变化，通过 `dmat` 和 `times` 向 `simulate_source_areas!` 显式传入矩阵和时间边界。恰好位于边界的事件使用较老地层的矩阵。

分层随机映射默认使用 Float64。需要用固定种子与 R 或旧默认设置生成的映射比较时，向 `run_bsm` 或 `stochastic_map_stratified` 传入 `r_float32 = true`。

计数区间包含较年轻的边界，不包含较老的边界。省略 `timeperiod` 可统计整棵树。对非分层拟合，先取 `ap = ancprobs(fit)`，再调用 `run_bsm(tree, states, fit.model, ap.downpass, ap; seedval = 40, n_maps = 2)`，即可同时得到映射和随机流。
