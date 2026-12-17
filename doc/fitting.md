# Model fitting and comparison

[中文](fitting_zh.md) · [Index](README.md) · [Project home](../README.md)

The three model families differ in which daughter ranges they allow at speciation. Each family has a variant that adds founder-event speciation with weight `j`.

| Family | Julia symbols | Inheritance at speciation |
| --- | --- | --- |
| DEC | `:DEC`, `:DECJ` | Range copying for single-area ranges, subset inheritance and vicariance |
| DIVALIKE | `:DIVALIKE`, `:DIVALIKEJ` | Range copying for single-area ranges and vicariance, including splits between two multi-area ranges |
| BAYAREALIKE | `:BAYAREALIKE`, `:BAYAREALIKEJ` | Daughters copy the ancestral range |

`d` controls range expansion along branches and `e` controls local extinction. `j` is a relative weight at speciation.

~~~julia
models = (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
fits = [fit_model(tree, states, tips, Model(spec)) for spec in models]
display(summary_table(fits; sort_by = :AIC))
~~~

Compare fits on the same tree, observations, state space and geographic constraints. AICc requires `ntips(tree) > nparams(fit) + 1`. Use AIC when the small-sample correction is undefined, and report which criterion you used.

For independent multi-start fits, `fit_model_parallel` runs starts concurrently with the same RNG sequence and reduction order as `fit_model(...; nstarts = n)`. Start Julia with multiple threads to enable it. Single-start non-`+J` fits may evaluate a few screened starting values; these are included in `fit.nfevals`.

For one large non-stratified likelihood, `parallel_likelihood = true` partitions the tree into disjoint subtrees and evaluates them on the Julia thread pool. An Integer selects the subtree worker count. The default is `false`; small trees and one worker use the serial path. Log-likelihood normalizers are combined in canonical node order, so results match the serial path. Avoid nesting many parallel starts with multiple likelihood workers unless the machine has enough cores, because this can oversubscribe the CPU.

DEC+J optimizes finite, strictly positive free-parameter bounds in normalized log coordinates; every other model keeps linear coordinates. Single-start non-`+J` and DEC+J fits screen starting values automatically; DIVALIKE+J and BAYAREALIKE+J use boundary `j` grids. DIRECT-L global search runs in physical coordinates before local refinement. These opt-in keywords can further reduce the number of likelihood evaluations or improve difficult fits:

* `warm_start = previous_fit` (or a free-parameter vector) reuses a previous fit's values as the first start. Values are clamped to the current model bounds; extra starts are still drawn as usual.
* `early_stop_tolerance = t` stops before a later start whose screened log-likelihood is more than `t` below the best completed fit. It also enables screening. This opt-in runs sequentially even through `fit_model_parallel`, so serial and parallel results remain identical; use a generous tolerance if poor initial likelihoods can still lead to good local optima.

~~~julia
refined = fit_model(tree, states, tips, model;
                    warm_start = previous_fit, nstarts = 4,
                    early_stop_tolerance = 2.0)
~~~

Inspect `fit.loglik`, `fit.message`, `fit.algorithm` and `params_table(fit)`. A `MAXEVAL_REACHED` message means the evaluation budget was exhausted, even if `fit.converged` is true. Check estimates near bounds and compare fits from additional starting points where needed. `maxeval` is the budget for each local run. `nstarts` controls the number of starts, and a positive `global_maxeval` enables an initial DIRECT-L search.

Use `loglikelihood(tree, states, tips, model)` to evaluate supplied parameter values. For a fitted model, `fit.model` holds the estimated parameters. Request `calc_ancprobs = true` when you need [ancestral reconstruction](reconstruction.md).
