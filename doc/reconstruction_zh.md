# 祖先分布重建

[English](reconstruction.md) · [目录](README_zh.md) · [项目首页](../README_zh.md)

在 `fit_model` 中设置 `calc_ancprobs = true`，再用 `ancprobs(fit)` 取得结果。`branch_top` 给出节点处的状态概率。`branch_bottom` 给出每条入枝在父节点一端、刚经过分化后的状态概率。根节点没有入枝，因此其整个 `branch_bottom` 行都是 `NaN`。两个矩阵都使用 Julia 从 1 开始的节点和状态编号。

~~~julia
probabilities = ancprobs(fit)
root = root_node(tree)
ranges = states_list_text(states)
display(collect(zip(ranges, probabilities.branch_top[root, :])))
~~~

给定参数时，非分层分析可调用 `ancestral_probs(tree, states, tips, model)`，分层分析可调用 `stratified_ancestral_probs(tree, states, tips, model, strata)`。如果多个状态都有较高支持度，应报告完整的分布区概率。例如，把所有包含区域 A 的状态概率加起来，即可得到区域 A 被占据的边缘概率。
