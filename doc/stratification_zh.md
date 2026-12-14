# 时间分层

[English](stratification.md) · [目录](README_zh.md) · [项目首页](../README_zh.md)

当扩散机会、可用区域或地理邻接关系随时间变化时，可以使用时间分层。应使用超度量树，使各末端年龄可直接比较。边界用距今年龄表示，单位与枝长一致。边界按从近到远排列，省略 0，并且恰好有一个边界比根节点更古老。包括化石末端在内，节点与边界相距不足 `1e-5` 会触发错误。

~~~julia
strata = Stratification(
    [0.5, 1.5, 3.0];
    areas_allowed = [trues(3, 3), trues(3, 3), trues(3, 3)],
)
fit = fit_model(tree, states, tips, Model(:DEC), strata; calc_ancprobs = true)
~~~

这个内存示例与[入门指南](quickstart_zh.md)的三区域树对应。实际使用时请按自己的树替换边界和矩阵。也可使用 `timesfn`、`areas_allowed_fn`、`dispersal_multipliers_fn` 和 `areas_adjacency_fn` 从文件读取。

内存数据可通过 `Stratification(times; dispersal_multipliers, areas_allowed, areas_adjacency)` 传入。每个参数可用一张供所有地层共用的矩阵，或按从近到远排列的逐层矩阵向量。矩阵行列遵循状态空间中的区域顺序。扩散乘子调整迁移速率。

`areas_allowed[a, b]` 控制候选分布区的第一个区域为 `a` 时是否允许加入区域 `b`，它不是一般的两两约束。`areas_adjacency[a, b]` 必须允许候选分布区中的每个有序区域对，包括 `a == b`，因此可用区域的对角线必须非零。两种限制同时提供时，分布区须满足两者。

拟合、祖先重建和[随机映射](stochastic_mapping_zh.md)应使用同一套分层设置。
