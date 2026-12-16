# Parallel batches of stochastic maps.
#
# Preparation is serial and read-only during mapping. Transition actions are
# templates only: each thread gets its own _TransitionCache or _Uniformization,
# so mutable matrix caches, uniformization buffers, and jump dictionaries are
# never shared between threads.

"""
    _LocalTransitions

An immutable transition template for non-stratified maps. It records whether
serial `run_bsm` uses dense transition caching or sparse uniformization, but
does not compute or retain any transition matrices.
"""
struct _LocalTransitions{Q<:AbstractMatrix}
    q::Q
    sparse::Bool
end

# Construct the same transition action as serial run_bsm, with private mutable
# workspaces. The rate matrix itself is read-only and safe to share.
function _local_transitions(template::_LocalTransitions)
    return template.sparse ? _sparse_transitions(template.q) : _TransitionCache(template.q)
end

function _local_transitions(action::_Uniformization)
    return _sparse_transitions(action.q)
end

function _local_transitions(cache::_TransitionCache)
    return _TransitionCache(cache.q)
end

# Static thread scheduling gives each thread its own slot. Reusing that slot
# across maps avoids recomputing transition matrices (or a uniformized matrix
# transpose) for every map, without sharing mutable workspaces between threads.
struct _ThreadLocalTransitions{T}
    template::T
    slots::Vector{Any}
end

function _ThreadLocalTransitions(template)
    slots = fill!(Vector{Any}(undef, Threads.maxthreadid()), nothing)
    return _ThreadLocalTransitions(template, slots)
end

function _local_transitions(workspace::_ThreadLocalTransitions)
    slot = Threads.threadid()
    action = workspace.slots[slot]
    if action === nothing
        action = _local_transitions(workspace.template)
        workspace.slots[slot] = action
    end
    return action
end

# Likelihood inputs and transition templates are shared read-only. Each map
# gets private jump dictionaries; transition actions are private to its thread.
function _parallel_stratified_inputs(inputs)
    layers = map(inputs.layers) do layer
        (; layer..., transitions = _ThreadLocalTransitions(layer.transitions))
    end
    return (; inputs..., layers)
end

function _local_stratified_inputs(inputs)
    layers = map(inputs.layers) do layer
        (; layer..., transitions = _local_transitions(layer.transitions),
           jumps = Dict{Int,_JumpRow}(), full_jumps = Dict{Int,_JumpRow}())
    end
    return (; inputs..., layers)
end

"""
    run_bsm_parallel(tr, ss, q, w, dp, ap; seedval, n_maps = 50, kwargs...)
        -> (Vector{BSMResult}, Xoshiro)

Draw `n_maps` stochastic maps with shared read-only preparation and Julia
threads. Map `m` uses exactly the same seed (`seedval + m`) as
[`run_bsm`](@ref), and results are independent of thread scheduling. Each map
owns its RNG and jump cache; each thread reuses a private, lazily populated
transition cache/action rather than sharing materialised transition matrices.

The last map runs on the calling thread so the returned RNG is exactly the
state after that map, as in serial `run_bsm`. Other maps run in a static
`Threads.@threads` loop. Set `JULIA_NUM_THREADS` before starting Julia to use
multiple threads.
"""
function run_bsm_parallel(tr::BGTree, ss::StateSpace, q::AbstractMatrix,
                          w::CladogenesisWeights, dp::DownpassResult,
                          ap::AncestralProbs; seedval::Integer, n_maps::Integer = 50,
                          kwargs...)
    n_maps > 0 || throw(ArgumentError("n_maps must be positive"))
    n_maps == 1 && return run_bsm(tr, ss, q, w, dp, ap; seedval, n_maps, kwargs...)

    # Match _downpass_transitions' choice without populating its serial
    # workspace: sparse actions for large sparse matrices, dense caches otherwise.
    sparse = q isa SparseMatrixCSC{Float64,Int} &&
             nstates(ss) >= _SPARSE_LIKELIHOOD_MIN_STATES
    transitions = _ThreadLocalTransitions(_LocalTransitions(q, sparse))
    root_probs = ap.branch_top[root_node(tr), :]
    maps = Vector{BSMResult}(undef, n_maps)

    # _stochastic_map does not expose its RNG. Running the final map serially
    # preserves the serial API's returned RNG without replaying any draws.
    last_seed = seedval + n_maps
    rng = _seed_rng(last_seed)
    maps[n_maps] = _stochastic_map(tr, ss, w, dp, root_probs,
        _local_transitions(transitions);
        seedval = last_seed, rng = rng, jumps = Dict{Int,_JumpRow}(), kwargs...)

    Threads.@threads :static for m in 1:(n_maps - 1)
        maps[m] = _stochastic_map(tr, ss, w, dp, root_probs,
            _local_transitions(transitions);
            seedval = seedval + m, jumps = Dict{Int,_JumpRow}(), kwargs...)
    end
    return maps, rng
end

"""
    run_bsm_parallel(tr, ss, model, dp, ap; seedval, n_maps = 50, kwargs...)

Parallel convenience form of [`run_bsm_parallel`](@ref), using `Q` and the
cladogenesis weights constructed from `model`.
"""
function run_bsm_parallel(tr::BGTree, ss::StateSpace, model::Model,
                          dp::DownpassResult, ap::AncestralProbs; kwargs...)
    return run_bsm_parallel(tr, ss, qmatrix(ss, model),
                            cladogenesis_weights(ss, model), dp, ap; kwargs...)
end

"""
    run_bsm_parallel(tr, ss, model, strat, tipcl; seedval, n_maps = 50,
                     min_branchlength = 1e-6, return_rng = false, kwargs...)
        -> Vector{BSMResult}

Parallel time-stratified counterpart of [`run_bsm`](@ref). Likelihood
preparation is performed once, then maps use independent RNG streams and jump
caches with thread-local transition actions. With `return_rng=true`, returns
`(maps, rng)` where `rng` is the final map's RNG state.
"""
function run_bsm_parallel(tr::BGTree, ss::StateSpace, model::Model,
                          strat::Stratification, tipcl::AbstractMatrix;
                          seedval::Integer, n_maps::Integer = 50,
                          min_branchlength::Real = 1e-6,
                          return_rng::Bool = false, kwargs...)
    n_maps > 0 || throw(ArgumentError("n_maps must be positive"))
    n_maps == 1 && return run_bsm(tr, ss, model, strat, tipcl;
                                 seedval = seedval, n_maps = n_maps,
                                 min_branchlength = min_branchlength,
                                 return_rng = return_rng, kwargs...)

    inputs = _parallel_stratified_inputs(
        _prepare_stratified_map(tr, ss, model, strat, tipcl, min_branchlength))
    maps = Vector{BSMResult}(undef, n_maps)
    rngs = Vector{Xoshiro}(undef, n_maps)
    Threads.@threads :static for m in 1:n_maps
        map_inputs = _local_stratified_inputs(inputs)
        map, rng = _stochastic_map_stratified(tr, ss, map_inputs;
            seedval = Base.checked_add(seedval, m), min_branchlength = min_branchlength,
            return_rng = true, kwargs...)
        maps[m], rngs[m] = map, rng
    end
    return return_rng ? (maps, rngs[n_maps]) : maps
end
