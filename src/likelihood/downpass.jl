# Likelihood downpass.

"""
    DownpassResult

The conditional likelihoods computed by [`downpass`](@ref), laid out like R's
`calc_loglike_sp(return_what="all")` output.

* `loglik` — the log-likelihood of the whole tree
* `node_condlikes` — `nnodes × nstates`, conditional likelihoods (not normalised)
* `node_relprobs` — the same, normalised per node
* `node_total` — the scalar that was divided out at each node
* `branch_bottom` — `nnodes × nstates`, the normalised conditional likelihoods
  at the bottom of each node's branch (R's
  `relative_probs_of_each_state_at_branch_bottom_below_node_DOWNPASS`); the
  uppass needs it for the sister branch
* `rootedge_bottom` — the conditional likelihoods at the bottom of the root
  stem, or an empty vector when the stem was not included

`loglik` includes the root-stem segment when it was used.
"""
struct DownpassResult
    loglik::Float64
    node_condlikes::Matrix{Float64}
    node_relprobs::Matrix{Float64}
    node_total::Vector{Float64}
    branch_bottom::Matrix{Float64}
    rootedge_bottom::Vector{Float64}
end

function Base.show(io::IO, r::DownpassResult)
    print(io, "DownpassResult: loglik = ", r.loglik)
end

# A downpass visits each edge once. Reserve matrix storage only for lengths
# that recur, and reuse the same buffers across objective evaluations.
function _downpass_workspace(tr::BGTree, ns::Int)
    seen = Set{Float64}()
    repeated = Dict{Float64,Matrix{Float64}}()
    capacity = _transition_capacity(ns)
    for n in pruning_order(tr)
        length(repeated) == capacity && break
        t = branch_length(tr, n)
        if t in seen && !haskey(repeated, t)
            repeated[t] = Matrix{Float64}(undef, ns, ns)
        end
        push!(seen, t)
    end
    return (; pade = _PadeWorkspace(ns), repeated)
end

function _downpass_transitions(q, buffers)
    # Each evaluation has a new Q, even when all the branch lengths agree.
    for (t, P) in buffers.repeated
        copyto!(P, _pade_transition!(buffers.pade, q, t))
    end
    return _TransitionCache(q, buffers.repeated, 0, buffers.pade)
end

const _SPARSE_LIKELIHOOD_MIN_STATES = 16
_likelihood_workspace(tr, ns) =
    ns < _SPARSE_LIKELIHOOD_MIN_STATES ? _downpass_workspace(tr, ns) : nothing
_likelihood_workspace(tr, ns, q) = q isa SparseMatrixCSC{Float64,Int} ?
    _likelihood_workspace(tr, ns) : _downpass_workspace(tr, ns)
_downpass_transitions(q::SparseMatrixCSC{Float64,Int}, ::Nothing) = _sparse_transitions(q)
_downpass_transitions(q::AbstractMatrix, ::Nothing) = _TransitionCache(q)
_downpass_transitions(q, action::_Uniformization) = _reuse_sparse_transitions!(action, q)

_fit_sparse_transitions(q, ss, rates) =
    _sparse_transitions(q, rates isa _RateTemplate ? nareas(ss) + 1 : 0)

# Fitting only needs normalized messages and one scalar per internal node.
# Store each message contiguously and reuse the daughter vectors across nodes.
function _fit_workspace(tr, ss, model, tipcl)
    ns = nstates(ss)
    size(tipcl) == (ntips(tr), ns) ||
        throw(ArgumentError("tip_condlikes is $(size(tipcl)), expected ($(ntips(tr)), $ns)"))
    messages = Matrix{Float64}(undef, ns, nnodes(tr))
    messages[:, 1:ntips(tr)] .= transpose(tipcl)
    topology = _fit_topology(tr)
    rates = _fit_rates(ss, model)
    transitions = if ns < _SPARSE_LIKELIHOOD_MIN_STATES
        _downpass_workspace(tr, ns)
    else
        # Keep the shifted sparse matrix and its scratch vectors across
        # objective evaluations; only Q's numerical values change.
        _fit_sparse_transitions(_fit_qmatrix!(rates, ss, model), ss, rates)
    end
    return (; messages, internals = topology.ancestors, topology, rates,
            totals = zeros(nnodes(tr)), left = zeros(ns), right = zeros(ns),
            node = zeros(ns), row_sums = zeros(ns), groups = _EventGroups(ns),
            transitions)
end

_fit_order(tr) = push!(filter(n -> is_internal(tr, n), pruning_order(tr)), root_node(tr))

# Everything the pruning loop reads from the tree is parameter-independent.
# Cache it beside the reusable message buffers instead of walking accessors for
# every objective evaluation.
struct _FitTopology
    ancestors::Vector{Int}
    left::Vector{Int}
    right::Vector{Int}
    left_length::Vector{Float64}
    right_length::Vector{Float64}
    hook::BitVector
end

function _fit_topology(tr::BGTree)
    ancestors = _fit_order(tr)
    n = length(ancestors)
    left = Vector{Int}(undef, n)
    right = Vector{Int}(undef, n)
    left_length = Vector{Float64}(undef, n)
    right_length = Vector{Float64}(undef, n)
    hook = BitVector(undef, n)
    @inbounds for (i, anc) in enumerate(ancestors)
        l, r = left_child(tr, anc), right_child(tr, anc)
        left[i], right[i] = l, r
        left_length[i] = branch_length(tr, l)
        right_length[i] = branch_length(tr, r)
        hook[i] = left_length[i] < 1e-6 || right_length[i] < 1e-6
    end
    return _FitTopology(ancestors, left, right, left_length, right_length, hook)
end

function _prune_messages!(buffers, tr, ss, w, rs, transitions,
                          topology::_FitTopology, groups::_EventGroups,
                          fixes = nothing,
                          record = nothing)
    (; messages, totals, left, right, node) = buffers
    ancestors, left_children, right_children = topology.ancestors, topology.left, topology.right
    left_lengths, right_lengths, hooks = topology.left_length, topology.right_length, topology.hook
    @inbounds for i in eachindex(ancestors)
        anc = ancestors[i]
        l, r = left_children[i], right_children[i]
        _apply_daughters!(left, right, transitions, left_lengths[i], right_lengths[i],
                          view(messages, :, l), view(messages, :, r))
        if hooks[i]
            @. node = left * right
        else
            _combine_split_grouped!(node, left, right, w, rs, ss.include_null_range, groups)
        end
        if fixes !== nothing
            index = findfirst(==(anc), fixes[1])
            index === nothing || (node .*= view(fixes[2], index, :))
        end
        if record !== nothing
            out, original, keep = record
            out[original[anc - ntips(tr)], keep] .= node
        end
        total = sum(node)
        totals[anc] = total
        messages[:, anc] .= node ./ total
    end
    return nothing
end

function _fit_loglikelihood!(buffers, tr, ss, w, transitions)
    rs = _row_sums!(buffers.row_sums, w)
    groups = _event_groups!(buffers.groups, w, nstates(ss))
    _prune_messages!(buffers, tr, ss, w, rs, transitions, buffers.topology, groups)
    # Preserve the summation order of the full downpass.
    ll = 0.0
    for n in (ntips(tr) + 1):nnodes(tr)
        ll += log(buffers.totals[n])
    end
    return ll
end

"""
    downpass(tr, ss, tipcl, q, w; kwargs...) -> DownpassResult

Run the tip-to-root pass and return a [`DownpassResult`](@ref).

`tipcl` is the `ntips × nstates` tip conditional likelihood matrix from
[`tip_condlikes`](@ref); `q` is the rate matrix and `w` the cladogenesis weights,
both built for the same `ss`.  Splitting them out lets a caller reuse one `Q`
and one weight table across a whole optimisation.

Keyword arguments:

* `min_branchlength` — branches shorter than this are hook branches
* `probs_of_states_at_root` — optional prior on the root state, multiplied into
  the root's split likelihood
* `rootedge` — if `true` and the tree has a stem (`tr.root_edge > 0`), one more
  `exp(t·Q)` is applied below the root and its scalar is added to `loglik`
* `fixnode` / `fixlikes` — fix the state likelihoods at one or more nodes.  The
  fixed likelihood vector is multiplied into the node's split likelihood before
  normalisation, as R's `calc_loglike_sp()` does; this is how ML ancestral
  states are pinned down.
"""
function downpass(tr::BGTree, ss::StateSpace, tipcl::AbstractMatrix,
                  q::AbstractMatrix, w::CladogenesisWeights; kwargs...)
    transitions = _downpass_transitions(q, _likelihood_workspace(tr, LinearAlgebra.checksquare(q), q))
    return _downpass(tr, ss, tipcl, w, transitions; kwargs...)
end

function _downpass(tr::BGTree, ss::StateSpace, tipcl::AbstractMatrix,
                   w::CladogenesisWeights, transitions;
                   min_branchlength::Real = 1e-6,
                   probs_of_states_at_root = nothing,
                   rootedge::Bool = false,
                   fixnode = nothing, fixlikes = nothing)
    nn = nnodes(tr)
    ns = nstates(ss)
    size(tipcl) == (ntips(tr), ns) ||
        throw(ArgumentError("tip_condlikes is $(size(tipcl)), expected ($(ntips(tr)), $ns)"))

    if probs_of_states_at_root !== nothing
        length(probs_of_states_at_root) == ns ||
            throw(ArgumentError("probs_of_states_at_root has $(length(probs_of_states_at_root)) " *
                                "entries, expected $ns"))
    end

    fixes = _normalise_fixes(nn, ns, fixnode, fixlikes)

    condlikes = zeros(Float64, nn, ns)
    relprobs = zeros(Float64, nn, ns)
    totals = zeros(Float64, nn)
    branch_bottom = zeros(Float64, nn, ns)

    for t in 1:ntips(tr)
        condlikes[t, :] .= view(tipcl, t, :)
        relprobs[t, :] .= view(tipcl, t, :)
        # R sets the per-tip factor to rowSums/rowSums = 1: tips are observations,
        # not likelihoods to be accumulated.
        totals[t] = 1.0
    end

    rs = row_sums(w, ns)

    # `pruning_order` excludes the root (it has no parent), so it is appended:
    # the root is where the last cladogenesis event happens and where the
    # log-likelihood is accumulated.
    for anc in (pruning_order(tr)..., root_node(tr))
        is_tip(tr, anc) && continue
        l = left_child(tr, anc)
        r = right_child(tr, anc)
        Ll = _apply_transition(transitions, branch_length(tr, l), view(relprobs, l, :))
        Lr = _apply_transition(transitions, branch_length(tr, r), view(relprobs, r, :))
        branch_bottom[l, :] .= Ll ./ sum(Ll)
        branch_bottom[r, :] .= Lr ./ sum(Lr)

        node = if branch_length(tr, l) < min_branchlength ||
                  branch_length(tr, r) < min_branchlength
            Ll .* Lr                      # hook branch: no cladogenesis event
        else
            _combine_split(Ll, Lr, w, rs, ss.include_null_range)
        end

        if fixes !== nothing
            k = findfirst(==(anc), fixes[1])
            k === nothing || (node = node .* view(fixes[2], k, :))
        end

        if probs_of_states_at_root !== nothing && is_root(tr, anc)
            node = node .* probs_of_states_at_root
        end

        tot = sum(node)
        totals[anc] = tot
        condlikes[anc, :] .= node
        relprobs[anc, :] .= node ./ tot
    end

    loglik = 0.0
    for n in 1:nn
        is_tip(tr, n) && continue
        loglik += log(totals[n])
    end

    # Optional stem below the lowest fork.  R appends this segment to the node
    # tables; here it is kept apart so the per-node matrices stay one row per
    # node (R's append makes its own uppass recycling go wrong).
    rootedge_bottom = Float64[]
    if rootedge && root_edge(tr) > 0
        top = view(relprobs, root_node(tr), :)
        rootedge_bottom = vec(_apply_transition(transitions, root_edge(tr), top))
        tot = sum(rootedge_bottom)
        loglik += log(tot)
        rootedge_bottom ./= tot
    end

    return DownpassResult(loglik, condlikes, relprobs, totals, branch_bottom,
                          rootedge_bottom)
end

# Normalise `fixnode` / `fixlikes` into a node vector and a `k × nstates`
# matrix of likelihoods.  Returns `nothing` when no node is fixed.
function _normalise_fixes(nn::Int, ns::Int, fixnode, fixlikes)
    fixnode === nothing && return nothing
    fixlikes === nothing &&
        throw(ArgumentError("fixnode was given without fixlikes"))
    nodes = fixnode isa Integer ? Int[fixnode] : Int[fixnode...]
    isempty(nodes) && return nothing
    for n in nodes
        1 <= n <= nn ||
            throw(ArgumentError("fixnode contains $n, but the tree has $nn nodes"))
    end
    mat = if fixlikes isa AbstractVector
        length(nodes) == 1 ||
            throw(ArgumentError("fixlikes must be a matrix with one row per fixnode " *
                                "($(length(nodes)) rows), got a vector"))
        length(fixlikes) == ns ||
            throw(ArgumentError("fixlikes has $(length(fixlikes)) entries, expected $ns"))
        reshape(Float64.(fixlikes), 1, ns)
    else
        size(fixlikes, 1) == length(nodes) && size(fixlikes, 2) == ns ||
            throw(ArgumentError("fixlikes is $(size(fixlikes)), expected " *
                                "($(length(nodes)), $ns)"))
        Matrix{Float64}(fixlikes)
    end
    return (nodes, mat)
end

# One speciation event: sum the weight of every (left, right) pair that could
# produce each ancestral range, then normalise by that ancestor's total weight.
# R's `rcpp_calc_splitlikes_using_COOweights_columnar` does exactly this, in the
# null-range-free index space.
function _combine_split(Ll, Lr, w::CladogenesisWeights, rs, include_null::Bool)
    return _combine_split!(Vector{Float64}(undef, length(Ll)), Ll, Lr, w, rs, include_null)
end

function _combine_split!(node, Ll, Lr, w, rs, include_null)
    fill!(node, 0.0)
    @inbounds for k in eachindex(w.weight)
        node[w.ancestor[k]] += Ll[w.left[k]] * Lr[w.right[k]] * w.weight[k]
    end
    @inbounds for a in eachindex(node)
        if include_null && a == 1
            node[1] = 0.0             # the null range never speciates
            continue
        end
        rs[a] > 0 && (node[a] /= rs[a])
    end
    return node
end

function _combine_split_grouped!(node, Ll, Lr, w, rs, include_null, groups::_EventGroups)
    daughters, weight = groups.daughters, groups.weight
    starts = groups.starts
    @inbounds for a in eachindex(node)
        total = 0.0
        for pos in starts[a]:(starts[a + 1] - 1)
            left, right = daughters[pos]
            total += Ll[left] * Lr[right] * weight[pos]
        end
        if include_null && a == 1
            node[a] = 0.0             # the null range never speciates
        elseif rs[a] > 0
            node[a] = total / rs[a]
        else
            node[a] = total
        end
    end
    return node
end

"""
    loglikelihood(tr, ss, model, tipcl; kwargs...) -> Float64

Build `Q` and the cladogenesis weights from `model` and return the
log-likelihood of the tree given the tip conditional likelihoods.

The derived parameters (`ysv`, `ys`, `y`, `s`, `v`, `mx01*`) are recomputed from
the free ones first, as R's `calc_loglike_for_optim()` does — see
[`update_linked!`](@ref).  A copy is used, so `model` is not modified.
"""
function loglikelihood(tr::BGTree, ss::StateSpace, model::Model,
                       tipcl::AbstractMatrix; kwargs...)
    m = linked(model)
    q = qmatrix(ss, m)
    w = cladogenesis_weights(ss, m)
    transitions = _downpass_transitions(q, _likelihood_workspace(tr, nstates(ss)))
    return _downpass(tr, ss, tipcl, w, transitions; kwargs...).loglik
end

"""
    loglikelihood(tr, ss, tips::TipRanges, model; kwargs...) -> Float64

Convenience form that derives the tip conditional likelihoods from a geography
table, matching the tree's tip order.
"""
function loglikelihood(tr::BGTree, ss::StateSpace, tips::TipRanges, model::Model;
                       use_ambiguities::Bool = false, kwargs...)
    tipcl = tip_condlikes(tr, tips;
                          max_range_size = ss.max_range_size,
                          include_null_range = ss.include_null_range,
                          use_ambiguities = use_ambiguities)
    return loglikelihood(tr, ss, model, tipcl; kwargs...)
end
