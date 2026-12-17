# Parameter optimization.

const DEFAULT_ALGORITHMS = (:LN_BOBYQA, :LN_NELDERMEAD, :LN_SBPLX, :LN_COBYLA)

# These parameters affect only the rate matrix. Linked split weights stay
# constant throughout a fit, including any global search or extra starts.
_fixed_splits(model) = all(name -> name in ("d", "e", "a"), free_names(model))

# The event list is constant when j is the only free split parameter. Keep
# unit weights, so each update uses the same product as a fresh enumeration.
struct _SplitTemplate
    events::CladogenesisWeights
    unit::Vector{Float64}
    ends::NTuple{3,Int}
end

function _fit_splits(ss, model, mult = nothing)
    _fixed_splits(model) && return cladogenesis_weights(ss, linked(model);
                                                       dispersal_multipliers = mult)
    all(name -> name in ("d", "e", "a", "j"), free_names(model)) || return nothing
    param(model, "mx01").kind == "fixed" || return nothing
    all(name -> param(model, name).kind in ("fixed", "mx01"),
        ("mx01y", "mx01s", "mx01v", "mx01j")) || return nothing
    m = linked(model)
    # With distance multipliers, only factor out j for single-area jumps.
    # Fractional size weights require (j * size_weight) * multiplier in order.
    if mult !== nothing
        m["mx01j"] * (nareas(ss) + 1) <= 1 || return nothing
        all(x -> iszero(x) || x >= 1e-12, mult) || return nothing
    end
    for name in ("y", "s", "v", "j")
        p = param(m, name)
        p.kind == "fixed" && iszero(p.est) && continue
        p.est = 1.0
    end
    events, ends = _cladogenesis_blocks(ss, m; dispersal_multipliers = mult)
    return _SplitTemplate(events, copy(events.weight), ends)
end

_fit_weights!(w::CladogenesisWeights, ss, m, mult = nothing) = w
_fit_weights!(::Nothing, ss, m, mult = nothing) =
    cladogenesis_weights(ss, m; dispersal_multipliers = mult)

function _fit_weights!(cache::_SplitTemplate, ss, m, mult = nothing)
    events = cache.events
    first = 1
    for (last, scale) in zip((cache.ends..., length(events)), (m["y"], m["s"], m["v"], m["j"]))
        # A zero or very small coefficient can remove events at the cutoff.
        if first <= last && abs(scale) < 1e-12
            return cladogenesis_weights(ss, m; dispersal_multipliers = mult)
        end
        @inbounds for i in first:last
            events.weight[i] = scale * cache.unit[i]
        end
        first = last + 1
    end
    return events
end

# Return values that mean the optimiser stopped for a legitimate reason.  R's
# optimx reports convcode 0 for all of these.
const _CONVERGED_CODES = (:SUCCESS, :FTOL_REACHED, :XTOL_REACHED,
                          :STOPVAL_REACHED, :MAXEVAL_REACHED)

"""
    fit_model(tr, ss, tipcl, model; kwargs...) -> BGBFit
    fit_model(tr, ss, tips, model; kwargs...) -> BGBFit

Maximise the log-likelihood over the free parameters of `model`.

The starting point is `init_params(model)`; with `nstarts > 1` the remaining
starts are drawn log-uniformly inside the parameter bounds.  For every start
each algorithm in `algorithms` is run and the best result overall is kept.
Finite, strictly positive free-parameter bounds are optimized in normalized
log coordinates for DEC+J; every other model keeps linear coordinates.
Single-start non-`+J` fits and single-start DEC+J fits screen starting values
automatically. DIVALIKE+J and BAYAREALIKE+J use their boundary `j` grids.

Keyword arguments:

* `algorithms` — NLopt algorithms to race, default
  `(:LN_BOBYQA, :LN_NELDERMEAD, :LN_SBPLX, :LN_COBYLA)`
* `maxeval` — evaluation budget per algorithm and start (default 1000)
* `global_maxeval` — if positive, run deterministic DIRECT-L first and refine
  its best point with each local algorithm (default 0, disabled)
* `ftol_rel`, `xtol_rel` — relative stopping tolerances (default `1e-10`, `0`)
* `nstarts` — number of starting points (default 1)
* `rng` — RNG for the extra starting points
* `warm_start` — a `BGBFit` or free-parameter vector used as the first start
  (default `nothing`); values are clamped to the current bounds
* `early_stop_tolerance` — stop before a later start whose screened log-
  likelihood is more than this far below the best completed fit (default
  `Inf`, disabled); a finite value also enables start screening. Early stopping
  runs serially even through `fit_model_parallel` to keep results deterministic.
* DIVALIKE+J and BAYAREALIKE+J single-start fits first scan a small logarithmic
  `j` grid at the lower `d/e` bounds, then start the local optimiser from the
  best point; `nfevals` includes those grid evaluations.
* `calc_ancprobs` — also compute marginal ancestral probabilities at the optimum
* `penalty` — log-likelihood substituted when the calculation returns a
  non-finite value, so the optimiser can back away from that region (R's
  `on_NaN_error`, default `-1e50`)
* `parallel_likelihood` — opt-in disjoint-subtree parallelism for one
  non-stratified likelihood evaluation (default `false`). `true` uses the Julia
  thread pool; an Integer selects a worker count. Small trees and one worker
  use the serial path. Results use the same normalizers and node order as the
  serial downpass. Stratified fitting is unchanged.

The returned [`BGBFit`](@ref) carries a copy of the model with the linked
parameters already updated, so `fit.model["ysv"]` is consistent with `fit.model["j"]`.
"""
function fit_model(tr::BGTree, ss::StateSpace, tipcl::AbstractMatrix,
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
                   penalty::Real = -1e50,
                   parallel_likelihood::Union{Bool,Integer} = false)
    nthreads = _parallel_likelihood_threads(parallel_likelihood)
    objective_factory = () -> _nonstratified_fit_objective(tr, ss, tipcl, model, penalty;
                                                          parallel_likelihood = nthreads)
    ancprobs_fn = calc_ancprobs ?
        (fitted -> ancestral_probs(tr, ss, tipcl, qmatrix(ss, fitted),
                                   cladogenesis_weights(ss, fitted))) : nothing
    return _fit_model_from_factory(objective_factory, ancprobs_fn, model, ntips(tr);
                                   algorithms = algorithms, maxeval = maxeval,
                                   ftol_rel = ftol_rel, xtol_rel = xtol_rel,
                                   nstarts = nstarts, rng = rng, global_maxeval = global_maxeval,
                                   warm_start = warm_start,
                                   early_stop_tolerance = early_stop_tolerance,
                                   boundary_start = true)
end

"""
    fit_model(tr, ss, tipcl, model, strat::Stratification; kwargs...) -> BGBFit
    fit_model(tr, ss, tips, model, strat::Stratification; kwargs...) -> BGBFit

Maximise the time-stratified log-likelihood.  Accepts the same optimiser
keywords as the non-stratified method; with `calc_ancprobs = true` the marginal
ancestral probabilities at the optimum are computed by
[`stratified_ancestral_probs`](@ref).  `fixnode` / `fixlikes` pin the state
likelihoods at one or more internal nodes throughout the optimisation.
"""
function fit_model(tr::BGTree, ss::StateSpace, tipcl::AbstractMatrix,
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
    objective_factory = () ->
        _stratified_fit_objective(tr, ss, tipcl, model, strat, geometry, penalty, fixnode, fixlikes)
    ancprobs_fn = calc_ancprobs ?
        (fitted -> _stratified_ancestral_probs(tr, ss, tipcl, fitted, strat, geometry;
                                              fixnode = fixnode,
                                              fixlikes = fixlikes)) :
        nothing
    return _fit_model_from_factory(objective_factory, ancprobs_fn, model, ntips(tr);
                                   algorithms = algorithms, maxeval = maxeval,
                                   ftol_rel = ftol_rel, xtol_rel = xtol_rel,
                                   nstarts = nstarts, rng = rng, global_maxeval = global_maxeval,
                                   warm_start = warm_start,
                                   early_stop_tolerance = early_stop_tolerance,
                                   boundary_start = true)
end

function _plusj_boundary_start(objective, model::Model)
    model_name(model) in ("DIVALIKE+J", "BAYAREALIKE+J") || return model, 0
    free_names(model) == ["d", "e", "j"] || return model, 0

    boundary = deepcopy(model)
    set_param!(boundary, "d"; kind = "fixed", est = param(boundary, "d").lower)
    set_param!(boundary, "e"; kind = "fixed", est = param(boundary, "e").lower)
    jlo = param(boundary, "j").lower
    jhi = param(boundary, "j").upper
    grid = 10 .^ range(log10(jlo), log10(jhi); length = 9)

    best_j = grid[1]
    best_ll = -Inf
    for j in grid
        ll = objective([j], boundary)
        if ll > best_ll
            best_ll = ll
            best_j = j
        end
    end

    started = deepcopy(model)
    set_param!(started, "j"; init = best_j, est = best_j)
    return started, length(grid)
end

# Run all local algorithms from one start. The objective and mutable model are
# owned by the caller; a parallel caller supplies a fresh pair for every start.
function _fit_start(objective, work::Model, start, nfree::Int, lo, hi;
                   algorithms, maxeval, ftol_rel, xtol_rel)
    best_ll = -Inf
    best_x = Float64[]
    best_alg = :none
    best_ret = :FAILURE
    best_nfev = 0

    for alg in algorithms
        opt = NLopt.Opt(alg, nfree)
        NLopt.lower_bounds!(opt, copy(lo))
        NLopt.upper_bounds!(opt, copy(hi))
        NLopt.maxeval!(opt, maxeval)
        NLopt.ftol_rel!(opt, float(ftol_rel))
        xtol_rel > 0 && NLopt.xtol_rel!(opt, float(xtol_rel))
        NLopt.max_objective!(opt, (x, grad) -> objective(x, work))

        fmax, xmax, ret = NLopt.optimize(opt, start)
        nfev = NLopt.numevals(opt)
        if isfinite(fmax) && fmax > best_ll
            best_ll = fmax
            best_x = copy(xmax)
            best_alg = alg
            best_ret = ret
            best_nfev = nfev
        end
    end
    return (loglik = best_ll, x = best_x, algorithm = best_alg,
            ret = best_ret, nfevals = best_nfev)
end

# Shared serial/parallel driver. `objective_factory` must allocate every mutable
# likelihood buffer needed by its returned objective. Serial fitting calls it
# once and reuses that workspace, matching the original implementation. Parallel
# fitting calls it inside each start's task, so no mutable buffer crosses threads.
function _fit_model_from_factory(objective_factory, ancprobs_fn, model::Model, ntip::Int;
                                 algorithms, maxeval, ftol_rel, xtol_rel, nstarts, rng,
                                 global_maxeval, boundary_start = false, parallel = false,
                                 warm_start = nothing,
                                 screen_starts = false, early_stop_tolerance = Inf)
    nfree = count(p -> p.kind == "free", model.params)
    nfree > 0 || throw(ArgumentError("model $(model_name(model)) has no free parameters"))
    isempty(algorithms) && throw(ArgumentError("algorithms must not be empty"))
    nstarts >= 1 || throw(ArgumentError("nstarts must be at least 1"))
    maxeval > 0 || throw(ArgumentError("maxeval must be positive"))
    global_maxeval >= 0 || throw(ArgumentError("global_maxeval must be nonnegative"))
    isnan(early_stop_tolerance) &&
        throw(ArgumentError("early_stop_tolerance must be nonnegative or Inf"))
    early_stop_tolerance < 0 &&
        throw(ArgumentError("early_stop_tolerance must be nonnegative or Inf"))
    early_stop = isfinite(early_stop_tolerance)

    lo = lower_bounds(model)
    hi = upper_bounds(model)
    warm = _warm_start_values(warm_start, model, lo, hi)
    # DEC+J benefits from a broad j screen, while DIVALIKE+J and
    # BAYAREALIKE+J already use their boundary-grid starts. Multi-start and
    # warm-started fits keep their supplied starts unless early stopping asks
    # for screening explicitly.
    screen_starts |= model_name(model) == "DEC+J" && nstarts == 1 &&
                     warm === nothing && global_maxeval == 0

    # Screening happens once, in start order, before local tasks start. This
    # keeps evaluation counts and selected starts identical in serial/parallel.
    needs_objective = !parallel || nstarts == 1 || global_maxeval > 0 ||
                      screen_starts || early_stop
    objective = nothing
    work = nothing
    if needs_objective
        objective = objective_factory()
        work = deepcopy(model)  # the objective mutates it; keep the caller's model intact
    end

    best_ll = -Inf
    best_x = Float64[]
    best_alg = :none
    best_ret = :FAILURE
    best_nfev = 0

    start_model = model
    boundary_evals = 0
    if boundary_start && warm === nothing && !screen_starts && !early_stop &&
       nstarts == 1 && global_maxeval == 0
        start_model, boundary_evals = _plusj_boundary_start(objective, model)
    end
    starts = _start_values(start_model, nstarts, rng; first_start = warm)
    start_evals = 0
    start_lls = fill(-Inf, length(starts))
    if nstarts == 1 && global_maxeval == 0 && !screen_starts && !early_stop
        if _screen_start_supported(start_model)
            starts[1], start_evals = _screen_start(objective, start_model, starts[1])
        end
    elseif screen_starts || early_stop
        for i in eachindex(starts)
            starts[i], start_lls[i], n = _screen_start(objective, start_model, starts[i];
                                                       with_ll = true)
            start_evals += n
        end
    end
    # Only DEC+J benefits consistently from log coordinates on the validated
    # models. Keep the original linear path for every other model.
    log_mask = model_name(model) == "DEC+J" ? _log_coordinate_mask(lo, hi) :
                                              fill(false, nfree)
    opt_lo, opt_hi = copy(lo), copy(hi)
    if any(log_mask)
        opt_lo[log_mask] = log.(lo[log_mask])
        opt_hi[log_mask] = log.(hi[log_mask])
    end
    raw_to_opt = x -> _to_optimizer_coordinates(x, log_mask)
    raw_to_physical = x -> _to_physical_coordinates(x, log_mask)
    normalize = any(log_mask) && all(isfinite, opt_lo) && all(isfinite, opt_hi)
    if normalize
        # Unit-box coordinates prevent a wide log-d interval from overwhelming
        # a narrow linear parameter (or vice versa) in derivative-free fits.
        span = opt_hi .- opt_lo
        base_lo = copy(opt_lo)
        to_opt = x -> (raw_to_opt(x) .- base_lo) ./ span
        to_physical = x -> raw_to_physical(base_lo .+ x .* span)
        opt_lo, opt_hi = zeros(nfree), ones(nfree)
    else
        to_opt, to_physical = raw_to_opt, raw_to_physical
    end
    opt_starts = [to_opt(start) for start in starts]
    opt_objective = any(log_mask) ?
        ((x, work) -> objective(to_physical(x), work)) : objective

    global_evals = 0
    if global_maxeval > 0
        all(isfinite, lo) && all(isfinite, hi) && all(lo .< hi) ||
            throw(ArgumentError("global search requires finite, distinct parameter bounds"))
        opt = NLopt.Opt(:GN_DIRECT_L, nfree)
        # Keep global exploration in physical coordinates. Log coordinates are
        # excellent for local refinement but can make a narrow physical peak
        # harder for a limited DIRECT-L budget to resolve.
        NLopt.lower_bounds!(opt, lo)
        NLopt.upper_bounds!(opt, hi)
        NLopt.maxeval!(opt, global_maxeval)
        NLopt.max_objective!(opt, (x, grad) -> objective(x, work))
        fmax, xmax, ret = NLopt.optimize(opt, starts[1])
        global_evals = NLopt.numevals(opt)
        if isfinite(fmax)
            best_ll, best_x, best_alg, best_ret = fmax, to_opt(copy(xmax)), :GN_DIRECT_L, ret
            best_nfev = global_evals
            push!(opt_starts, to_opt(xmax))
            push!(start_lls, fmax)
        end
    end

    if parallel && nstarts > 1 && !early_stop
        results = Vector{NamedTuple}(undef, length(opt_starts))
        Threads.@threads :static for i in eachindex(opt_starts)
            local_objective = objective_factory()
            local_work = deepcopy(model)
            local_opt_objective = any(log_mask) ?
                ((x, work) -> local_objective(to_physical(x), work)) : local_objective
            results[i] = _fit_start(local_opt_objective, local_work, opt_starts[i], nfree,
                                    opt_lo, opt_hi; algorithms = algorithms,
                                    maxeval = maxeval, ftol_rel = ftol_rel,
                                    xtol_rel = xtol_rel)
        end
        # Reduce in start order, using the same strict comparison as serial
        # fitting. This also makes ties independent of thread scheduling.
        for result in results
            if isfinite(result.loglik) && result.loglik > best_ll
                best_ll = result.loglik
                best_x = result.x
                best_alg = result.algorithm
                best_ret = result.ret
                best_nfev = result.nfevals
            end
        end
    else
        for i in eachindex(opt_starts)
            # Finite tolerance opts into deterministic sequential early stopping.
            if early_stop && i > 1 && isfinite(start_lls[i]) &&
               isfinite(best_ll) && start_lls[i] < best_ll - early_stop_tolerance
                break
            end
            result = _fit_start(opt_objective, work, opt_starts[i], nfree,
                                opt_lo, opt_hi; algorithms = algorithms,
                                maxeval = maxeval, ftol_rel = ftol_rel,
                                xtol_rel = xtol_rel)
            if isfinite(result.loglik) && result.loglik > best_ll
                best_ll = result.loglik
                best_x = result.x
                best_alg = result.algorithm
                best_ret = result.ret
                best_nfev = result.nfevals
            end
        end
    end

    best_x == Float64[] &&
        throw(ErrorException("every optimisation run returned a non-finite likelihood"))

    best_x = clamp.(to_physical(best_x), lo, hi)
    fitted = update_linked!(set_free_values!(deepcopy(model), best_x))
    anc = ancprobs_fn === nothing ? nothing : ancprobs_fn(fitted)

    return BGBFit(fitted, best_ll, ntip;
                  converged = best_ret in _CONVERGED_CODES,
                  algorithm = best_alg,
                  nfevals = best_nfev + boundary_evals + start_evals,
                  message = String(best_ret),
                  ancprobs = anc)
end

# Backwards-compatible internal entry point used by objective-only tests and
# callers. It owns one objective workspace for the whole serial fit.
_fit_model(objective, ancprobs_fn, model::Model, ntip::Int; kwargs...) =
    _fit_model_from_factory(() -> objective, ancprobs_fn, model, ntip; kwargs...)

function fit_model(tr::BGTree, ss::StateSpace, tips::TipRanges, model::Model,
                   strat::Stratification; use_ambiguities::Bool = false, kwargs...)
    tipcl = tip_condlikes(tr, tips;
                          max_range_size = ss.max_range_size,
                          include_null_range = ss.include_null_range,
                          use_ambiguities = use_ambiguities)
    return fit_model(tr, ss, tipcl, model, strat; kwargs...)
end

function fit_model(tr::BGTree, ss::StateSpace, tips::TipRanges, model::Model;
                   use_ambiguities::Bool = false, kwargs...)
    tipcl = tip_condlikes(tr, tips;
                          max_range_size = ss.max_range_size,
                          include_null_range = ss.include_null_range,
                          use_ambiguities = use_ambiguities)
    return fit_model(tr, ss, tipcl, model; kwargs...)
end

"""
    fit_model(tr, ss, tips; model = Model(:DEC), kwargs...) -> BGBFit

Convenience form with the model defaulting to DEC.
"""
fit_model(tr::BGTree, ss::StateSpace, tips::TipRanges;
          model::Model = Model(:DEC), kwargs...) =
    fit_model(tr, ss, tips, model; kwargs...)

# Construct a complete private objective workspace. Parallel fitting invokes
# this factory in each start's task; serial fitting invokes it once and reuses
# the returned closure across all evaluations.
function _nonstratified_fit_objective(tr::BGTree, ss::StateSpace, tipcl,
                                      model::Model, penalty::Real;
                                      parallel_likelihood::Union{Bool,Integer} = false)
    nthreads = _parallel_likelihood_threads(parallel_likelihood)
    nthreads > 1 && return _parallel_nonstratified_fit_objective(
        tr, ss, tipcl, model, penalty, nthreads)
    buffers = _fit_workspace(tr, ss, model, tipcl)
    weights = _fit_splits(ss, model)
    return (x, work) -> _loglik_at(x, tr, ss, work, penalty, buffers, weights)
end

function _stratified_fit_objective(tr::BGTree, ss::StateSpace, tipcl, model::Model,
                                   strat::Stratification, geometry, penalty::Real,
                                   fixnode, fixlikes)
    buffers = _stratified_fit_workspace(tr, ss, tipcl, model, strat, geometry, fixnode, fixlikes)
    return (x, work) -> begin
        ll = try
            set_free_values!(work, x)
            update_linked!(work)
            _stratified_fit_loglikelihood!(buffers, tr, work, geometry)
        catch
            NaN
        end
        isfinite(ll) ? ll : float(penalty)
    end
end

# The log-likelihood at one parameter vector.  `work` is reused across calls so
# the optimiser does not allocate a new model every evaluation.
function _loglik_at(x, tr::BGTree, ss::StateSpace,
                    work::Model, penalty::Real, buffers, weights)
    ll = try
        set_free_values!(work, x)
        update_linked!(work)
        q = _fit_qmatrix!(buffers.rates, ss, work)
        transitions = _downpass_transitions(q, buffers.transitions)
        w = _fit_weights!(weights, ss, work)
        _fit_loglikelihood!(buffers, tr, ss, w, transitions)
    catch
        NaN
    end
    return isfinite(ll) ? ll : float(penalty)
end

# First start is the model's own initial values; the rest are log-uniform draws
# inside the bounds, which spans the several orders of magnitude that d and e
# usually cover.
function _start_values(model::Model, nstarts::Integer, rng::AbstractRNG; first_start = nothing)
    starts = Vector{Vector{Float64}}()
    push!(starts, first_start === nothing ? init_params(model) : copy(first_start))
    nstarts == 1 && return starts

    lo = lower_bounds(model)
    hi = upper_bounds(model)
    for _ in 2:nstarts
        x = Vector{Float64}(undef, length(lo))
        for i in eachindex(lo)
            a = max(lo[i], 1e-12)
            b = max(hi[i], a * (1 + 1e-9))
            x[i] = exp(log(a) + rand(rng) * (log(b) - log(a)))
        end
        push!(starts, x)
    end
    return starts
end

function _warm_start_values(warm_start, model::Model, lo, hi)
    warm_start === nothing && return nothing
    if warm_start isa BGBFit
        free_names(warm_start.model) == free_names(model) ||
            throw(ArgumentError("warm_start fit must have the same free parameters as model"))
        x = free_values(warm_start.model)
    else
        x = warm_start
    end
    x isa AbstractVector || throw(ArgumentError("warm_start must be a BGBFit, vector, or nothing"))
    length(x) == length(lo) || throw(ArgumentError("warm_start has the wrong number of parameters"))
    all(isfinite, x) || throw(ArgumentError("warm_start must contain only finite values"))
    return clamp.(collect(Float64, x), lo, hi)
end

function _log_coordinate_mask(lo, hi)
    return [isfinite(a) && isfinite(b) && a > 0 && b > a for (a, b) in zip(lo, hi)]
end

function _to_optimizer_coordinates(x, log_mask)
    y = collect(Float64, x)
    y[log_mask] = log.(y[log_mask])
    return y
end

function _to_physical_coordinates(x, log_mask)
    y = collect(Float64, x)
    y[log_mask] = exp.(y[log_mask])
    return y
end
