# Parallel batches of stochastic maps.
#
# Preparation is serial and read-only during mapping. In particular, the
# mutable _TransitionCache workspaces and jump dictionaries from the serial
# implementation are never shared between maps: transitions are materialised
# once below, while each map owns its jump dictionaries.

"""
    _PreparedTransitions

An immutable set of precomputed transition matrices. `_transition_row` returns a
copy, just like indexing a matrix in the serial implementation, because callers
may mask the null-range entry.
"""
struct _PreparedTransitions{Q<:AbstractMatrix}
    q::Q
    matrices::Dict{Float64,Matrix{Float64}}
end

function _PreparedTransitions(transitions, lengths)
    matrices = Dict{Float64,Matrix{Float64}}()
    for t in lengths
        t = Float64(t)
        haskey(matrices, t) && continue
        if transitions isa _TransitionCache
            matrices[t] = copy(transitions(t))
        else
            # Stratified preparation may retain a uniformization action. Ask
            # its row interface for every row so the numerical path is the
            # same as in serial run_bsm.
            n = size(transitions.q, 1)
            matrices[t] = Matrix{Float64}(undef, n, n)
            for state in 1:n
                matrices[t][state, :] .= _transition_row(transitions, t, state)
            end
        end
    end
    return _PreparedTransitions(transitions.q, matrices)
end

function _transition_row(transitions::_PreparedTransitions, t::Float64, state::Integer)
    return transitions.matrices[t][state, :]
end

# Serial non-stratified maps use all branch lengths. A stratified layer uses
# its piece lengths, including subbranches and the phantom entries in `order`.
function _prepare_layer_transitions(layer)
    lengths = Float64[]
    for (_, p) in layer.order
        push!(lengths, p.length)
        # A subtree piece also walks all of its internal child branches.
        if p.kind == :subtree
            append!(lengths, (branch_length(p.sub, n) for n in pruning_order(p.sub)))
        end
    end
    return _PreparedTransitions(layer.transitions, lengths)
end

# The prepared likelihood inputs are shared read-only. Mutable jump caches are
# copied per map (and therefore owned by one Threads.@threads iteration).
function _parallel_stratified_inputs(inputs)
    layers = map(inputs.layers) do layer
        (; layer..., transitions = _prepare_layer_transitions(layer))
    end
    return (; inputs..., layers)
end

function _local_stratified_inputs(inputs)
    layers = map(inputs.layers) do layer
        (; layer..., jumps = Dict{Int,_JumpRow}(), full_jumps = Dict{Int,_JumpRow}())
    end
    return (; inputs..., layers)
end

"""
    run_bsm_parallel(tr, ss, q, w, dp, ap; seedval, n_maps = 50, kwargs...)
        -> (Vector{BSMResult}, Xoshiro)

Draw `n_maps` stochastic maps with shared read-only preparation and Julia
threads. Map `m` uses exactly the same seed (`seedval + m`) as
[`run_bsm`](@ref), and results are independent of thread scheduling. Each map
owns its RNG and jump cache; transition matrices are precomputed once.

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

    lengths = (branch_length(tr, n) for n in pruning_order(tr))
    serial_transitions = _downpass_transitions(q, _likelihood_workspace(tr, nstates(ss)))
    transitions = _PreparedTransitions(serial_transitions, lengths)
    root_probs = ap.branch_top[root_node(tr), :]
    maps = Vector{BSMResult}(undef, n_maps)

    # _stochastic_map does not expose its RNG. Running the final map serially
    # preserves the serial API's returned RNG without replaying any draws.
    last_seed = seedval + n_maps
    rng = _seed_rng(last_seed)
    maps[n_maps] = _stochastic_map(tr, ss, w, dp, root_probs, transitions;
        seedval = last_seed, rng = rng, jumps = Dict{Int,_JumpRow}(), kwargs...)

    Threads.@threads :static for m in 1:(n_maps - 1)
        maps[m] = _stochastic_map(tr, ss, w, dp, root_probs, transitions;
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
caches with shared precomputed transitions. With `return_rng=true`, returns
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
