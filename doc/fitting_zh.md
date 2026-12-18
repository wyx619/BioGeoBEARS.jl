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

## 线程与似然计算

用 `julia --threads=4` 启动 Julia，通过 `Threads.nthreads()` 查看线程数。拟合方式决定线程如何分配。

| 拟合方式 | 线程分配 |
| --- | --- |
| 单起点的 `fit_model` 或 `fit_model_parallel` | 满足条件的非分层拟合可用多个线程计算一次似然。 |
| 多起点的 `fit_model` | 依次优化各起点，每次似然计算仍可使用多个线程。 |
| 多起点的 `fit_model_parallel` | 每个起点内部串行计算似然。默认 `early_stop_tolerance = Inf` 时并行优化各起点，使用有限阈值时依次优化。 |

在多线程环境下，非分层拟合的状态数达到 256 时会尝试子树并行。状态数为 64 至 255 时，还要求至少有 1000 个末端且 `maxeval >= 30`。树至少需要 32 个内部节点和足够多的独立子树。可用 `nstates(states)` 查看限制分布区大小后的实际状态数。

程序按内部节点数分配工作，每个线程可处理多个子树。线程共享按祖先状态分组的分化事件表，各自使用独立的转移缓冲区。最终按固定节点顺序累加对数似然。使用相同的随机数生成器初始状态时，串行与并行多起点拟合会生成相同的起点，并按相同顺序处理并列结果。

当范围切换参数固定为零且大型稀疏矩阵的行结构适合定宽存储时，拟合程序可在一次遍历中同时更新两条子枝的似然。左右枝分别判断收敛。长枝仍分段计算，行结构不规则的矩阵沿用通用稀疏算法。

比较耗时时，先预热各模型，固定数据、参数和线程数，重复测量后取中位数。比较完整拟合时，同时记录耗时、`fit.nfevals` 和 `fit.loglik`。

## 起点与收敛

优化使用物理参数坐标。局部拟合的 `fit.nfevals` 包含起点筛选的评估次数。

* 对于仅有 `d`、`e` 两个自由参数且上下界为有限正数的非 +J 模型，单起点拟合会比较原起点和另外两个候选。一个将 `d` 降至原来的十分之一，另一个将两个速率都提高到原来的十倍，取值受参数边界限制。筛选有时能减少局部优化次数，原起点已较好时也可能增加耗时。
* `warm_start = previous_fit` 或自由参数向量提供第一个起点，超出边界的值会截到边界。双参数模型仍可能围绕该起点筛选。没有热启动时，单起点 DEC+J 扫描对数 `j` 网格，DIVALIKE+J 和 BAYAREALIKE+J 扫描边界网格。
* 有限的 `early_stop_tolerance = t` 会启用所有起点的筛选，随后按筛选似然从高到低依次优化。若某个起点的筛选对数似然比当前最佳拟合低超过 `t`，则跳过该起点。阈值过小可能错过优化后表现更好的起点。

以下示例使用之前的拟合结果作为四个起点中的第一个，并启用早停。

~~~julia
refined = fit_model(tree, states, tips, model;
                    warm_start = previous_fit, nstarts = 4,
                    early_stop_tolerance = 2.0)
~~~

检查 `fit.loglik`、`fit.message`、`fit.algorithm` 和 `params_table(fit)`。即使 `fit.converged` 为真，`MAXEVAL_REACHED` 也表示评估次数已用尽。关注接近边界的估计值，必要时比较不同起点。每次局部搜索的评估上限由 `maxeval` 控制，`nstarts` 控制起点数，正的 `global_maxeval` 会先运行 DIRECT-L 全局搜索。

用 `loglikelihood(tree, states, tips, model)` 计算给定参数下的似然。拟合后的参数保存在 `fit.model` 中。需要[祖先分布重建](reconstruction_zh.md)时，设置 `calc_ancprobs = true`。
