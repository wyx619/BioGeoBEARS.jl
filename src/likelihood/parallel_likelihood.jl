# Parallel non-stratified likelihood by disjoint subtrees.
#
# A frontier cuts the binary tree into disjoint descendant subtrees. Each task
# owns its transition action and scratch vectors. Event groups and row sums
# are read-only during pruning. Messages and totals are output arrays: tasks
# write disjoint node columns, then join before the caller evaluates the
# remaining ancestors. No mutable likelihood workspace is shared between tasks.

const _MIN_PARALLEL_LIKELIHOOD_NODES = 32

# true uses the Julia thread pool; an Integer explicitly selects the worker
# count. false and one worker use the original serial downpass unchanged.
function _parallel_likelihood_threads(parallel_likelihood)
    parallel_likelihood isa Bool && return parallel_likelihood ? Threads.nthreads() : 1
    parallel_likelihood isa Integer || throw(ArgumentError(
        "parallel_likelihood must be a Bool or a nonnegative Integer"))
    parallel_likelihood >= 0 || throw(ArgumentError("parallel_likelihood must be nonnegative"))
    return Int(parallel_likelihood)
end

# Automatic policy for public fitting calls. Large state spaces benefit even
# for short fits; 64-state fits need enough evaluations to amortize workspace
# setup. Parallel starts already own the thread pool, so their likelihoods stay
# serial to avoid oversubscription.
function _auto_parallel_likelihood_workers(tr::BGTree, ss::StateSpace,
                                           maxeval::Integer, nstarts::Integer,
                                           parallel_starts::Bool)
    threads = Threads.nthreads()
    (threads > 1 && nnodes(tr) >= _MIN_PARALLEL_LIKELIHOOD_NODES) || return 1
    (parallel_starts && nstarts > 1) && return 1
    nstates(ss) >= 256 && return threads
    (nstates(ss) >= 64 && ntips(tr) >= 1000 && maxeval >= 30) && return threads
    return 1
end

function _topology_subset(topology::_FitTopology, indices)
    return _FitTopology(topology.ancestors[indices], topology.left[indices],
                        topology.right[indices], topology.left_length[indices],
                        topology.right_length[indices], topology.hook[indices])
end

# Greedily replace the heaviest frontier subtree by its two children. Subtree
# weights count internal nodes, the expensive part of a downpass. Ties retain
# frontier order, making the partition deterministic.
function _parallel_frontier(tr::BGTree, topology::_FitTopology, nthreads::Int;
                            max_subtrees::Int = nthreads)
    nthreads <= 1 && return Int[], _FitTopology[], topology
    weights = zeros(Int, nnodes(tr))
    for anc in topology.ancestors
        weights[anc] = 1 + weights[left_child(tr, anc)] + weights[right_child(tr, anc)]
    end
    frontier = Int[root_node(tr)]
    ncuts = 0
    while length(frontier) < max_subtrees
        heaviest = findmax(@view weights[frontier])
        weight, position = heaviest
        weight <= 1 && break
        # Limit the serial merge, especially on trees with long single-child
        # chains. A balanced cut needs no further subdivision.
        length(frontier) >= nthreads &&
            (weight * nthreads <= length(topology.ancestors) || ncuts >= max_subtrees) && break
        node = popat!(frontier, position)
        ncuts += 1
        for child in (left_child(tr, node), right_child(tr, node))
            is_internal(tr, child) && push!(frontier, child)
        end
    end
    length(frontier) < 2 && return Int[], _FitTopology[], topology

    # Propagate frontier labels from parents to children in reverse pruning
    # order. This is linear even for highly pectinate trees.
    labels = zeros(Int, nnodes(tr))
    njobs = min(nthreads, length(frontier))
    if length(frontier) > njobs
        # Pack largest subtrees first, retaining one workspace per worker.
        loads = zeros(Int, njobs)
        for node in sort(frontier; by = i -> weights[i], rev = true)
            worker = argmin(loads)
            labels[node] = worker
            loads[worker] += weights[node]
        end
    else
        for (i, node) in enumerate(frontier)
            labels[node] = i
        end
    end
    for anc in Iterators.reverse(topology.ancestors)
        labels[anc] == 0 && !is_root(tr, anc) &&
            (labels[anc] = labels[parent_node(tr, anc)])
    end
    indices = [Int[] for _ in 1:(njobs + 1)]
    for (i, anc) in enumerate(topology.ancestors)
        push!(indices[1 + labels[anc]], i)
    end
    jobs = [_topology_subset(topology, indices[i + 1]) for i in 1:njobs]
    remaining = _topology_subset(topology, indices[1])
    return frontier, jobs, remaining
end

function _parallel_fit_workspace(tr::BGTree, ss::StateSpace, tipcl, model::Model,
                                 nthreads::Int)
    topology = _fit_topology(tr)
    ninternal = length(topology.ancestors)
    nthreads = min(nthreads, ninternal ÷ 2)
    frontier = Int[]
    jobs = _FitTopology[]
    remaining = topology
    if nthreads > 1 && ninternal >= _MIN_PARALLEL_LIKELIHOOD_NODES &&
       ninternal >= 2 * nthreads
        max_subtrees = clamp(ninternal ÷ 32, nthreads, 4 * nthreads)
        frontier, jobs, remaining = _parallel_frontier(tr, topology, nthreads; max_subtrees)
    end
    isempty(jobs) && return (; _fit_workspace(tr, ss, model, tipcl)...,
                             jobs, remaining = topology)

    ns = nstates(ss)
    messages = Matrix{Float64}(undef, ns, nnodes(tr))
    messages[:, 1:ntips(tr)] .= transpose(tipcl)
    totals = zeros(nnodes(tr))
    rates = _fit_rates(ss, model)
    q = _fit_qmatrix!(rates, ss, model)
    scratch = map(jobs) do job
        transitions = if ns < _SPARSE_LIKELIHOOD_MIN_STATES
            _downpass_workspace(tr, ns)
        elseif q isa SparseMatrixCSC{Float64,Int}
            _fit_sparse_transitions(q, ss, rates)
        else
            error("non-stratified fit rate matrices must be sparse")
        end
        (; transitions, left = zeros(ns), right = zeros(ns), node = zeros(ns))
    end
    merge_transitions = if ns < _SPARSE_LIKELIHOOD_MIN_STATES
        _downpass_workspace(tr, ns)
    else
        _fit_sparse_transitions(q, ss, rates)
    end
    merge = (; messages, totals, left = zeros(ns), right = zeros(ns), node = zeros(ns),
              row_sums = zeros(ns), groups = _EventGroups(ns), transitions = merge_transitions)
    return (; topology, messages, totals, frontier, jobs, remaining, scratch, rates, merge)
end

_refresh_parallel_transitions!(q, action::_Uniformization) =
    _reuse_sparse_transitions!(action, q)
_refresh_parallel_transitions!(q, cache::_TransitionCache) = cache
_refresh_parallel_transitions!(q, workspace) = _downpass_transitions(q, workspace)

function _parallel_fit_loglikelihood!(buffers, tr::BGTree, ss::StateSpace,
                                      w::CladogenesisWeights, q::AbstractMatrix)
    isempty(buffers.jobs) && return _fit_loglikelihood!(buffers, tr, ss, w,
        _downpass_transitions(q, buffers.transitions))
    jobs, scratch, messages, totals = buffers.jobs, buffers.scratch,
                                       buffers.messages, buffers.totals
    merge_buffers = buffers.merge
    rs = _row_sums!(merge_buffers.row_sums, w)
    groups = _event_groups!(merge_buffers.groups, w, nstates(ss))
    # Dynamic scheduling permits this objective to run inside parallel-start
    # tasks too. Each job still owns a fixed, disjoint output region and private
    # scratch; task scheduling therefore cannot affect the result.
    Threads.@threads for i in eachindex(jobs)
        local_buffers = (; messages, totals, scratch[i]...)
        transitions = _refresh_parallel_transitions!(q, local_buffers.transitions)
        _prune_messages!(local_buffers, tr, ss, w, rs, transitions, jobs[i], groups)
    end
    # The join publishes every frontier message before any ancestor reads it.
    # The caller owns this merge scratch and reuses it across evaluations.
    transitions = _refresh_parallel_transitions!(q, merge_buffers.transitions)
    _prune_messages!(merge_buffers, tr, ss, w, rs, transitions, buffers.remaining, groups)

    # Canonical node order, not task completion order, is part of the numerical
    # contract and makes the result exactly reproducible across thread counts.
    ll = 0.0
    for n in (ntips(tr) + 1):nnodes(tr)
        ll += log(totals[n])
    end
    return ll
end

function _parallel_nonstratified_fit_objective(tr::BGTree, ss::StateSpace, tipcl,
                                               model::Model, penalty::Real,
                                               nthreads::Int)
    buffers = _parallel_fit_workspace(tr, ss, tipcl, model, nthreads)
    weights = _fit_splits(ss, model)
    return (x, work) -> begin
        ll = try
            set_free_values!(work, x)
            update_linked!(work)
            q = _fit_qmatrix!(buffers.rates, ss, work)
            w = _fit_weights!(weights, ss, work)
            _parallel_fit_loglikelihood!(buffers, tr, ss, w, q)
        catch
            NaN
        end
        isfinite(ll) ? ll : float(penalty)
    end
end
