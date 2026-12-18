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

## Threads and likelihood evaluation

Start Julia with `julia --threads=4` and check `Threads.nthreads()`. The choice of parallelism depends on the fit.

| Workload | How Julia uses the threads |
| --- | --- |
| `fit_model` or `fit_model_parallel` with one start | Eligible non-stratified trees can use several workers for one likelihood evaluation. |
| `fit_model` with several starts | Fits starts in sequence. Each eligible likelihood can still use several workers. |
| `fit_model_parallel` with several starts | Each start uses a serial likelihood. Starts run concurrently with the default `early_stop_tolerance = Inf`. A finite tolerance makes refinement sequential. |

For a non-stratified fit with multiple threads, the current policy considers subtree parallelism at 256 or more states. At 64 to 255 states it also requires at least 1,000 tips and `maxeval >= 30`. The tree needs at least 32 internal nodes and enough independent subtrees. Use `nstates(states)` to check the size after applying range limits.

Workers can each process several subtrees, assigned by internal node count. They share the grouped speciation events and keep separate transition buffers. The final log likelihood sums the node contributions in a fixed order. With the same RNG state, serial and parallel multi-start fits draw the same starting points and resolve ties in the same order.

For large state spaces with range switching fixed at zero, the fitter can store short sparse rows at a common width. When both branches qualify, each pass over those rows updates the two daughter likelihoods together. Each branch stops at its own convergence point. Long branches still use split steps, and irregular matrices retain the general sparse calculation.

To compare runtimes, warm up each model and report the median of repeated runs. Keep the data, parameters and thread count fixed. For full fits, record `fit.nfevals` and `fit.loglik` alongside elapsed time.

## Starting values and convergence

Optimization uses physical parameter coordinates. For local fits, `fit.nfevals` includes starting-value probes.

* A single-start non-J model with free `d` and `e` and positive finite bounds compares its start with two alternatives. One reduces `d` tenfold and the other increases both rates tenfold, subject to the bounds. These probes can save local evaluations or add overhead when the original start already works well.
* `warm_start = previous_fit` or a free-parameter vector supplies the first start, clamped to the model bounds. The two-rate screen can still probe this start. Without a warm start, single-start DEC+J scans a logarithmic `j` grid, while DIVALIKE+J and BAYAREALIKE+J use a boundary grid.
* A finite `early_stop_tolerance = t` screens all starts and refines them in descending order of screened likelihood. A later start is skipped if its screened log likelihood falls more than `t` below the best completed fit. A small tolerance can skip starts that would improve after refinement.

The following example uses a previous fit as the first of four starts and enables early stopping.

~~~julia
refined = fit_model(tree, states, tips, model;
                    warm_start = previous_fit, nstarts = 4,
                    early_stop_tolerance = 2.0)
~~~

Inspect `fit.loglik`, `fit.message`, `fit.algorithm` and `params_table(fit)`. A `MAXEVAL_REACHED` message means the evaluation budget was exhausted, even if `fit.converged` is true. Check estimates near bounds and compare fits from additional starting points where needed. `maxeval` is the budget for each local run. `nstarts` controls the number of starts, and a positive `global_maxeval` enables an initial DIRECT-L search.

Use `loglikelihood(tree, states, tips, model)` to evaluate supplied parameter values. For a fitted model, `fit.model` holds the estimated parameters. Request `calc_ancprobs = true` when you need [ancestral reconstruction](reconstruction.md).
