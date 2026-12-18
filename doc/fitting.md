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

For independent multi-start fits, `fit_model_parallel` runs starts concurrently with the same RNG sequence and reduction order as `fit_model(...; nstarts = n)`. Start Julia with multiple threads to enable it. Single-start fits may first evaluate a few screening candidates; `fit.nfevals` includes those evaluations.

Large non-stratified fits automatically use the Julia thread pool for each likelihood when the state space or evaluation budget is large enough. Small fits and parallel multi-start fits keep serial likelihoods to avoid setup overhead and CPU oversubscription. Log-likelihood normalizers are combined in canonical node order, so results match the serial path.

All models keep physical parameter coordinates. Starting-value probes depend on the model and on whether a warm start is supplied:

* Without `warm_start`, single-start non-`+J` fits compare the default start with nearby lower-`d` and higher-`d/e` candidates. DEC+J scans a logarithmic `j` grid. DIVALIKE+J and BAYAREALIKE+J scan a boundary `j` grid.
* `warm_start = previous_fit` (or a free-parameter vector) supplies the first start and bypasses those default probes. Values are clamped to the current model bounds; extra starts are still drawn as usual.
* `early_stop_tolerance = t` also enables screening for every start, then refines starts in descending screened likelihood. A later start is skipped when its screened log-likelihood is more than `t` below the best completed fit. Screening is deliberately sequential, including through `fit_model_parallel`, so evaluation counts and results do not depend on thread scheduling. Leave the default `Inf` when you want concurrent starts; use a generous finite tolerance when poor initial likelihoods can still reach good local optima.

DIRECT-L global search runs in physical coordinates before local refinement. These opt-in keywords can further reduce the number of likelihood evaluations or improve difficult fits:

~~~julia
refined = fit_model(tree, states, tips, model;
                    warm_start = previous_fit, nstarts = 4,
                    early_stop_tolerance = 2.0)
~~~

Inspect `fit.loglik`, `fit.message`, `fit.algorithm` and `params_table(fit)`. A `MAXEVAL_REACHED` message means the evaluation budget was exhausted, even if `fit.converged` is true. Check estimates near bounds and compare fits from additional starting points where needed. `maxeval` is the budget for each local run. `nstarts` controls the number of starts, and a positive `global_maxeval` enables an initial DIRECT-L search.

Use `loglikelihood(tree, states, tips, model)` to evaluate supplied parameter values. For a fitted model, `fit.model` holds the estimated parameters. Request `calc_ancprobs = true` when you need [ancestral reconstruction](reconstruction.md).
