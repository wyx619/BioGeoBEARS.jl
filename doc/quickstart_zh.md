# 入门指南

[English](quickstart.md) · [目录](README_zh.md) · [项目首页](../README.md)

需要 Julia 1.10 或更高版本。建议为分析建立独立环境。

~~~julia
using Pkg
Pkg.activate("biogeo-analysis")
Pkg.add(url = "https://github.com/wyx619/BioGeoBEARS.jl")
~~~

如果已有本地仓库，可在该环境中用 `Pkg.develop(path = "/path/to/BioGeoBEARS.jl")` 安装。

## 第一次分析

以下代码使用仓库附带的六末端数据。在仓库根目录运行，先在仓库环境中执行 `Pkg.instantiate()`，再以 `julia --project=.` 启动 Julia。

~~~julia
using BioGeoBEARS

data = joinpath("test", "data")
tree = read_tree(joinpath(data, "bsm_balanced.newick"))
tips = read_lagrange_phylip(joinpath(data, "bsm_small.data"))
states = StateSpace(tips.areanames; max_range_size = 3)

fit = fit_model(tree, states, tips, Model(:DEC); calc_ancprobs = true)
display(fit_summary(fit))

labels = states_list_text(states)
root_probs = ancprobs(fit).branch_top[root_node(tree), :]
display(collect(zip(labels, root_probs)))
~~~

最后的输出将候选分布区与其在根节点的边缘概率配对。分析自己的数据时一起替换树和分布文件。区域编码见[输入准备](inputs_zh.md)，参数诊断和 AICc 见[模型拟合](fitting_zh.md)。
