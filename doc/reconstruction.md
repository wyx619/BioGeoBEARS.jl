# Ancestral range reconstruction

[中文](reconstruction_zh.md) · [Index](README.md) · [Project home](../README.md)

Request `calc_ancprobs = true` in `fit_model`, then use `ancprobs(fit)`. The `branch_top` rows describe states at nodes. The `branch_bottom` rows describe states at the parent end of each incoming branch, after the parent's split. The root has no incoming branch, so its entire `branch_bottom` row is `NaN`. Both matrices use Julia's one-based node and state indices.

~~~julia
probabilities = ancprobs(fit)
root = root_node(tree)
ranges = states_list_text(states)
display(collect(zip(ranges, probabilities.branch_top[root, :])))
~~~

Use `ancestral_probs(tree, states, tips, model)` for fixed parameters without time strata. With strata, use `stratified_ancestral_probs(tree, states, tips, model, strata)`. Report the full range distribution when several states have substantial support. For example, the marginal probability that area A was occupied is the sum of the probabilities of all states whose range includes A.
