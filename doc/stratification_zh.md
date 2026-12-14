# 时间分层

[English](stratification.md) · [目录](README_zh.md) · [项目首页](../README.md)

当扩散机会、可用区域或地理邻接关系随时间变化时，可以使用时间分层。边界用距今年龄表示，单位与枝长一致。边界按从近到远排列，省略 0，并且恰好有一个边界比根节点更古老。包括化石末端在内，节点与边界相距不足 `1e-5` 会触发错误。

~~~julia
strata = Stratification(
    timesfn = joinpath(data, "bsm_small_times.txt"),
    areas_allowed_fn = joinpath(data, "bsm_small_areas.txt"),
)
fit = fit_model(tree, states, tips, Model(:DEC), strata; calc_ancprobs = true)
~~~

这里的 `data` 是示例数据目录，树和分布数据沿用[入门指南](quickstart_zh.md)。还可以通过 `dispersal_multipliers_fn` 和 `areas_adjacency_fn` 指定相应的文件。

内存数据可通过 `Stratification(times; dispersal_multipliers, areas_allowed, areas_adjacency)` 传入。每个参数可用一张供所有地层共用的矩阵，或按从近到远排列的逐层矩阵向量。矩阵行列遵循状态空间中的区域顺序。扩散乘子调整迁移速率，可用区域和邻接矩阵限制候选分布区。两种限制同时提供时，分布区须满足两者。

拟合、祖先重建和[随机映射](stochastic_mapping_zh.md)应使用同一套分层设置。
