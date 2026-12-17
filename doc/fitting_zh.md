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

需要并行多起点拟合时，可调用 `fit_model_parallel`。它使用与 `fit_model(...; nstarts = n)` 相同的 RNG 序列和结果归约顺序，使用多线程启动 Julia 即可启用。单起点非 `+J` 拟合可能先评估少量筛选起点，这些次数计入 `fit.nfevals`。

对于单次大规模非分层似然，可设置 `parallel_likelihood = true`，将树划分为互不重叠的子树并分配到 Julia 线程池；传入整数可指定子树 worker 数。默认值为 `false`，小树和单 worker 自动使用串行路径。各节点的归一化对数似然按固定节点顺序合并，因此结果与串行路径一致。除非核心数足够，否则应避免“多起点并行 + 多 likelihood worker”嵌套，以免造成 CPU 超额订阅。

DEC+J 对有限且严格为正的自由参数边界使用归一化对数坐标；其他模型保留线性坐标。单起点非 `+J` 和 DEC+J 拟合会自动筛选起点；DIVALIKE+J 与 BAYAREALIKE+J 使用边界 `j` 网格。DIRECT-L 全局搜索在局部优化前使用物理坐标。以下可选关键字可进一步减少似然评估次数或改善困难拟合：

* `warm_start = previous_fit`（或自由参数向量）将上一次拟合值作为第一个起点。超出当前 bounds 的值会被截断；额外起点仍按原方式随机生成。
* `early_stop_tolerance = t` 当某个后续起点的筛选对数似然比当前最佳完成拟合低超过 `t` 时，停止继续拟合。它同时启用起点筛选。此选项即使通过 `fit_model_parallel` 调用也顺序执行，以保证串行与并行结果完全一致；如果初始似然很差仍可能到达好局部最优，应使用较宽容的阈值。

~~~julia
refined = fit_model(tree, states, tips, model;
                    warm_start = previous_fit, nstarts = 4,
                    early_stop_tolerance = 2.0)
~~~

检查 `fit.loglik`、`fit.message`、`fit.algorithm` 和 `params_table(fit)`。即使 `fit.converged` 为真，`MAXEVAL_REACHED` 也表示评估次数已用尽。关注接近边界的估计值，必要时比较不同起点。每次局部搜索的评估上限由 `maxeval` 控制，`nstarts` 控制起点数，正的 `global_maxeval` 会先运行 DIRECT-L 全局搜索。

用 `loglikelihood(tree, states, tips, model)` 计算给定参数下的似然。拟合后的参数保存在 `fit.model` 中。需要[祖先分布重建](reconstruction_zh.md)时，设置 `calc_ancprobs = true`。
