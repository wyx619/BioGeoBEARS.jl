# Analysis across trees

[中文](multiple_trees_zh.md) · [Index](README.md) · [Project home](../README.md)

Use the same state space and candidate model across trees. Tip observations may be shared or supplied separately per tree. For a stratified analysis, pass a shared `Stratification` or a vector of per-tree settings using `stratifications`.

~~~julia
fits = fit_multiple_trees(trees, states, tips, Model(:DEC); calc_ancprobs = true)
summary = summarize_tree_ancestry(master, trees, fits)
display(summary.matches)
display(summary.branch_top[root_node(master), :])
~~~

The summary uses descendant tip labels to match clades on the master tree, so tip order can vary across trees. Each sampled tree must contain the master tree's tips. Extra tips, such as fossils, are ignored when forming the match. By default each tree contributes its smallest matching clade. Use `matching = :r` for the R convention of selecting one original clade across the set of trees.

`matches` counts matched clades and `bottom_matches` counts valid branch-bottom contributions. A row with no support is `NaN`. Check these counts alongside the probability matrices, since different clades can be summarized from different subsets of trees.
