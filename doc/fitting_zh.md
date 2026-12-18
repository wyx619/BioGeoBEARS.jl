# 模型拟合与比较

[English](fitting.md) · [目录](README_zh.md) · [项目首页](../README_zh.md)

三类模型的区别在于物种分化时允许哪些子代分布区。每类模型都有一个 +J 版本，用权重 `j` 加入奠基者事件。

| 模型家族 | Julia 符号 | 分化时的继承方式 |
| --- | --- | --- |
| DEC | `:DEC`、`:DECJ` | 单区域分布的复制、子集继承和隔离分化 |
| DIVALIKE | `:DIVALIKE`、`:DIVALIKEJ` | 单区域分布的复制和隔离分化，可分成两个多区域分布 |
| BAYAREALIKE | `:BAYAREALIKE`、`:BAYAREALIKEJ` | 两个子代复制祖先分布区 |

`d` 控制沿枝的范围扩张，`e` 控制局部灭绝，`j` 是分化时的相对权重。

~~~julia
models = (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
fits = [fit_model(tree, states, tips, Model(spec)) for spec in models]
display(summary_table(fits; sort_by = :AIC))
~~~

在相同的树、观测、状态空间和地理约束下比较模型。AICc 要求 `ntips(tree) > nparams(fit) + 1`。若小样本校正无定义，使用 AIC 并注明比较准则。

需要并行多起点拟合时，可调用 `fit_model_parallel`。它使用与 `fit_model(...; nstarts = n)` 相同的 RNG 序列和结果归约顺序，使用多线程启动 Julia 即可启用。单起点拟合可能先评估少量筛选候选，这些次数计入 `fit.nfevals`。

大规模非分层拟合会在状态空间或评估预算足够大时，自动使用 Julia 线程池并行计算单次似然。小规模和并行多起点拟合保留串行似然，以避免初始化开销和 CPU 超额订阅。各节点的归一化对数似然按固定节点顺序合并，因此结果与串行路径一致。

所有模型均保留物理参数坐标。起点探测取决于模型和是否提供热启动：

* 未提供 `warm_start` 时，单起点非 `+J` 拟合会比较默认起点与邻近的低 `d`、高 `d/e` 候选；DEC+J 扫描对数 `j` 网格；DIVALIKE+J 与 BAYAREALIKE+J 扫描边界 `j` 网格。
* `warm_start = previous_fit`（或自由参数向量）提供第一个起点，并跳过上述默认探测。超出当前 bounds 的值会被截断；额外起点仍按原方式生成。
* `early_stop_tolerance = t` 会同时启用所有起点的筛选，并按筛选似然从高到低依次优化。若后续起点的筛选似然比当前最佳完成拟合低超过 `t`，则跳过该起点。筛选即使在 `fit_model_parallel` 中也顺序执行，因此评估次数和结果不依赖线程调度。需要起点级并发时保留默认 `Inf`；若初始似然很差仍可能到达好局部最优，可使用较宽容的有限阈值。

DIRECT-L 全局搜索在局部优化前使用物理坐标。以下可选关键字可进一步减少似然评估次数或改善困难拟合：

~~~julia
refined = fit_model(tree, states, tips, model;
                    warm_start = previous_fit, nstarts = 4,
                    early_stop_tolerance = 2.0)
~~~

检查 `fit.loglik`、`fit.message`、`fit.algorithm` 和 `params_table(fit)`。即使 `fit.converged` 为真，`MAXEVAL_REACHED` 也表示评估次数已用尽。关注接近边界的估计值，必要时比较不同起点。每次局部搜索的评估上限由 `maxeval` 控制，`nstarts` 控制起点数，正的 `global_maxeval` 会先运行 DIRECT-L 全局搜索。

用 `loglikelihood(tree, states, tips, model)` 计算给定参数下的似然。拟合后的参数保存在 `fit.model` 中。需要[祖先分布重建](reconstruction_zh.md)时，设置 `calc_ancprobs = true`。
