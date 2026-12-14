# 多树分析

[English](multiple_trees.md) · [目录](README_zh.md) · [项目首页](../README_zh.md)

在每棵树上使用相同的状态空间和候选模型。末端观测可共用，也可逐树提供。使用分层分析时，通过 `stratifications` 传入共用的 `Stratification`，或每棵树各自的设置向量。

~~~julia
fits = fit_multiple_trees(trees, states, tips, Model(:DEC); calc_ancprobs = true)
summary = summarize_tree_ancestry(master, trees, fits)
display(summary.matches)
display(summary.branch_top[root_node(master), :])
~~~

汇总通过后代末端名称匹配主树上的类群，因此各树的末端顺序可以不同。采样树均须包含主树的末端，额外的化石末端等在匹配时忽略。默认情况下，每棵树使用最小的匹配类群。设置 `matching = :r` 时，按 R 的规则在全部树中选一个原始类群。

`matches` 给出匹配类群数，`bottom_matches` 给出有有效枝底概率的贡献数。没有有效结果的行用 `NaN` 表示。不同类群的概率可能来自不同树的子集，解读概率时应同时查看匹配数。
