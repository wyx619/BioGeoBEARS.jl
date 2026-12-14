# BioGeoBEARS.jl

BioGeoBEARS.jl 是一个用于历史生物地理学分析的 Julia 软件包，基于 R 版 BioGeoBEARS 1.1.4。给定系统发育树和各末端的地理分布数据，可以估计模型参数、重建祖先分布区，并对生物地理演化历史进行抽样。

[English](README.md) · [中文文档](doc/README_zh.md) · [English documentation](doc/README.md)

## 功能

- 支持 DEC、DIVALIKE 和 BAYAREALIKE 及其 +J 版本。+J 模型包含奠基者事件。
- 支持最大似然拟合、祖先分布区概率以及 AIC 和 AICc 模型比较。
- 支持时间分层的扩散和地理约束，也可纳入化石末端。
- 支持生物地理随机映射、扩散源区抽样和事件汇总。
- 支持多树拟合，并按类群汇总祖先分布区概率。
- 支持在给定树上正向模拟节点状态。
- 可选用全局搜索，再对搜索结果做局部优化。

部分似然、祖先状态概率、模型拟合和随机映射结果已与 R 版做过对齐验证。结果可能随输入、优化设置和数值精度而变化。

## 安装

需要 Julia 1.10 或更高版本。在分析所用的 Julia 环境中运行：

```julia
using Pkg
Pkg.add(url = "https://github.com/wyx619/BioGeoBEARS.jl")
```

## 快速开始

在仓库根目录运行以下代码，使用附带的 Psychotria 数据拟合六种模型，并按 AICc 比较。

```julia
using BioGeoBEARS

data = joinpath("test", "data", "psychotria_m0strat")
tree = read_tree(joinpath(data, "Psychotria_5.2.newick"))
tips = read_lagrange_phylip(joinpath(data, "Psychotria_geog.data"))
states = StateSpace(tips.areanames; max_range_size = 4)
tiplikes = tip_condlikes(tree, tips; max_range_size = 4)

models = (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
fits = [fit_model(tree, states, tiplikes, Model(model); calc_ancprobs = true)
        for model in models]
comparison = summary_table(fits; sort_by = :AICc)
```

## 分层随机映射

沿用上面的树与末端数据，按时间分层拟合 DEC，再生成两张随机映射并汇总事件。

```julia
strata = Stratification(
    timesfn = joinpath(data, "timeperiods.txt"),
    areas_allowed_fn = joinpath(data, "areas_allowed_all1s.txt"),
)
fit = fit_model(tree, states, tiplikes, Model(:DEC), strata; calc_ancprobs = true)
maps, rng = run_bsm(tree, states, fit.model, strata, tiplikes;
                    seedval = 12344, n_maps = 2, return_rng = true)
tables = [bsm_tables(map, tree) for map in maps]
simulate_source_areas!(tables, states, rng)
counts = count_ana_clado_events(tables, states)
```

返回的 `rng` 保存最后一张映射结束时的随机数状态，可接着用于扩散源区抽样。若只统计特定距今年龄区间的事件，可向 `count_ana_clado_events` 传入 `timeperiod = (1.0, 2.0)`，区间包含较年轻的边界，不包含较老的边界。

## 多树分析与模拟

用 `fit_multiple_trees(trees, states, tips, model; calc_ancprobs = true)` 在多棵树上拟合同一模型，再用 `summarize_tree_ancestry(master, trees, fits)` 按后代类群汇总枝顶和枝底的祖先状态概率。设置 `matching = :r` 可使用 R 版的类群匹配规则。所有拟合须使用相同的状态空间顺序。

用 `simulate_biogeog_history(tree, states, model, root_state; rng = RRng(1))` 可从指定根状态出发，在给定树上模拟节点状态和分化后的子代状态。状态编号从 1 开始。需要抽样沿枝事件时，参见[生物地理随机映射](doc/stochastic_mapping_zh.md)。

## 许可证

GPL-3.0。
