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

Inspect `fit.loglik`, `fit.message`, `fit.algorithm` and `params_table(fit)`. A `MAXEVAL_REACHED` message means the evaluation budget was exhausted, even if `fit.converged` is true. Check estimates near bounds and compare fits from additional starting points where needed. `maxeval` is the budget for each local run. `nstarts` controls the number of starts, and a positive `global_maxeval` enables an initial DIRECT-L search.

Use `loglikelihood(tree, states, tips, model)` to evaluate supplied parameter values. For a fitted model, `fit.model` holds the estimated parameters. Request `calc_ancprobs = true` when you need [ancestral reconstruction](reconstruction.md).
