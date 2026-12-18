# Parallel multi-start maximum-likelihood fitting.
#
# Starting values are drawn once on the calling thread with the caller's RNG,
# exactly as in serial fit_model. Each start then runs on a Julia thread with a
# newly allocated likelihood workspace and model. Read-only tree, state-space,
# and stratification geometry may be shared; mutable matrices, transition
# caches, split templates, and scratch vectors never are.

"""
    fit_model_parallel(tr, ss, tipcl, model; kwargs...) -> BGBFit
    fit_model_parallel(tr, ss, tips, model; kwargs...) -> BGBFit
    fit_model_parallel(tr, ss, tipcl, model, strat; kwargs...) -> BGBFit
    fit_model_parallel(tr, ss, tips, model, strat; kwargs...) -> BGBFit

Parallel counterpart of [`fit_model`](@ref). Independent starting points are
fitted concurrently with `Threads.@threads`; all optimiser keywords and the
returned [`BGBFit`](@ref) fields have the same meaning as in `fit_model`.

Starting values are generated once, before any task starts, using the supplied
`rng`. Consequently, passing equal RNGs to `fit_model(...; nstarts = n)` and
`fit_model_parallel(...; nstarts = n)` runs the same starts and algorithms. The
best result is reduced in start/algorithm order, so ties and the reported
`nfevals` also match serial fitting. If `global_maxeval > 0`, the deterministic
DIRECT-L phase runs first on the calling thread and its best point is refined
as an additional parallel start.

Every start owns its objective buffers and mutable parameter model. Set
`JULIA_NUM_THREADS` before starting Julia to control the worker count. With one
start, or one Julia thread, starts run sequentially. `warm_start` has the same
meaning as in `fit_model`. All models keep physical parameter coordinates.
Screened starts are refined in descending screened likelihood. A finite
`early_stop_tolerance` deliberately uses sequential local refinement so that
termination and evaluation counts do not depend on thread scheduling; leave it
at `Inf` when concurrent starts are more important than early stopping.
Non-stratified single-start fits automatically use disjoint-subtree
parallelism when the state space or evaluation budget is large enough. Parallel
multi-start fits keep each likelihood serial to avoid oversubscription.
Stratified fits retain their existing implementation.
"""
function fit_model_parallel(tr::BGTree, ss::StateSpace, tipcl::AbstractMatrix,
                            model::Model;
                            algorithms = DEFAULT_ALGORITHMS,
                            maxeval::Integer = 1000,
                            global_maxeval::Integer = 0,
                            ftol_rel::Real = 1e-10,
                            xtol_rel::Real = 0.0,
                            nstarts::Integer = 1,
                            rng::AbstractRNG = Random.default_rng(),
                             warm_start::Union{Nothing,BGBFit,AbstractVector{<:Real}} = nothing,
                             early_stop_tolerance::Real = Inf,
                            calc_ancprobs::Bool = false,
                            penalty::Real = -1e50)
    nthreads = _auto_parallel_likelihood_workers(tr, ss, maxeval, nstarts, true)
    objective_factory = () -> _nonstratified_fit_objective(tr, ss, tipcl, model, penalty;
                                                           parallel_likelihood = nthreads)
    ancprobs_fn = calc_ancprobs ?
        (fitted -> ancestral_probs(tr, ss, tipcl, qmatrix(ss, fitted),
                                   cladogenesis_weights(ss, fitted))) : nothing
    return _fit_model_from_factory(objective_factory, ancprobs_fn, model, ntips(tr);
                                   algorithms = algorithms, maxeval = maxeval,
                                   ftol_rel = ftol_rel, xtol_rel = xtol_rel,
                                   nstarts = nstarts, rng = rng,
                                   global_maxeval = global_maxeval,
                                   boundary_start = true, parallel = true,
                                    warm_start = warm_start,
                                    early_stop_tolerance = early_stop_tolerance)
end

"""
    fit_model_parallel(tr, ss, tipcl, model, strat::Stratification; kwargs...) -> BGBFit
    fit_model_parallel(tr, ss, tips, model, strat::Stratification; kwargs...) -> BGBFit

Parallel time-stratified counterpart of [`fit_model_parallel`](@ref). Accepts
the same optimiser keywords, plus `fixnode` / `fixlikes` and `calc_ancprobs`, as
the corresponding stratified `fit_model` method.
"""
function fit_model_parallel(tr::BGTree, ss::StateSpace, tipcl::AbstractMatrix,
                            model::Model, strat::Stratification;
                            algorithms = DEFAULT_ALGORITHMS,
                            maxeval::Integer = 1000,
                            global_maxeval::Integer = 0,
                            ftol_rel::Real = 1e-10,
                            xtol_rel::Real = 0.0,
                            nstarts::Integer = 1,
                            rng::AbstractRNG = Random.default_rng(),
                             warm_start::Union{Nothing,BGBFit,AbstractVector{<:Real}} = nothing,
                             early_stop_tolerance::Real = Inf,
                            calc_ancprobs::Bool = false,
                            penalty::Real = -1e50,
                            fixnode = nothing, fixlikes = nothing)
    geometry = _stratified_geometry(tr, ss, strat)
    objective_factory = () -> _stratified_fit_objective(
        tr, ss, tipcl, model, strat, geometry, penalty, fixnode, fixlikes)
    ancprobs_fn = calc_ancprobs ?
        (fitted -> _stratified_ancestral_probs(tr, ss, tipcl, fitted, strat, geometry;
                                              fixnode = fixnode,
                                              fixlikes = fixlikes)) : nothing
    return _fit_model_from_factory(objective_factory, ancprobs_fn, model, ntips(tr);
                                   algorithms = algorithms, maxeval = maxeval,
                                   ftol_rel = ftol_rel, xtol_rel = xtol_rel,
                                   nstarts = nstarts, rng = rng,
                                   global_maxeval = global_maxeval,
                                   boundary_start = true, parallel = true,
                                    warm_start = warm_start,
                                    early_stop_tolerance = early_stop_tolerance)
end

function fit_model_parallel(tr::BGTree, ss::StateSpace, tips::TipRanges, model::Model,
                            strat::Stratification; use_ambiguities::Bool = false, kwargs...)
    tipcl = tip_condlikes(tr, tips;
                          max_range_size = ss.max_range_size,
                          include_null_range = ss.include_null_range,
                          use_ambiguities = use_ambiguities)
    return fit_model_parallel(tr, ss, tipcl, model, strat; kwargs...)
end

function fit_model_parallel(tr::BGTree, ss::StateSpace, tips::TipRanges, model::Model;
                            use_ambiguities::Bool = false, kwargs...)
    tipcl = tip_condlikes(tr, tips;
                          max_range_size = ss.max_range_size,
                          include_null_range = ss.include_null_range,
                          use_ambiguities = use_ambiguities)
    return fit_model_parallel(tr, ss, tipcl, model; kwargs...)
end

"""
    fit_model_parallel(tr, ss, tips; model = Model(:DEC), kwargs...) -> BGBFit

Convenience form of [`fit_model_parallel`](@ref) with DEC as the default model.
"""
fit_model_parallel(tr::BGTree, ss::StateSpace, tips::TipRanges;
                   model::Model = Model(:DEC), kwargs...) =
    fit_model_parallel(tr, ss, tips, model; kwargs...)
