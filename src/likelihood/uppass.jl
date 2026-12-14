# Ancestral-state probability calculations.

"""
    AncestralProbs

Marginal ancestral state probabilities, matching R's `calc_loglike_sp()`
`return_what="all"` fields.

* `branch_top` — `nnodes × nstates`, probabilities at the node (R's
  `ML_marginal_prob_each_state_at_branch_top_AT_node`)
* `branch_bottom` — the same at the bottom of each node's branch
* `uppass_top` / `uppass_bottom` — the raw uppass probabilities
* `downpass` — the [`DownpassResult`](@ref) they were combined with

Rows sum to one.  The null-range column is zero for internal nodes.
"""
struct AncestralProbs
    branch_top::Matrix{Float64}
    branch_bottom::Matrix{Float64}
    uppass_top::Matrix{Float64}
    uppass_bottom::Matrix{Float64}
    downpass::DownpassResult
end

function Base.show(io::IO, a::AncestralProbs)
    print(io, "AncestralProbs: ", size(a.branch_top, 1), " nodes × ",
          size(a.branch_top, 2), " states, loglik = ", a.downpass.loglik)
end

"""
    ancestral_probs(tr, ss, tipcl, q, w; kwargs...) -> AncestralProbs

Run the downpass and the root-to-tip uppass and return the marginal ancestral
state probabilities.

`rootedge` and `fixnode`/`fixlikes` are forwarded to [`downpass`](@ref); fixed
nodes also have their uppass probability multiplied by the same fixed
likelihood vector, as R does (R's `use_fixnodes_on_uppass` block).  A root stem
changes the likelihood but not the uppass start, which stays uniform — that is
what R computes, since its `starting_probs` is only used for `length()`.
"""
function ancestral_probs(tr::BGTree, ss::StateSpace, tipcl::AbstractMatrix,
                         q::AbstractMatrix, w::CladogenesisWeights;
                         min_branchlength::Real = 1e-6,
                         rootedge::Bool = false,
                         fixnode = nothing, fixlikes = nothing,
                         r_float32::Bool = false)
    lengths = (branch_length(tr, n) for n in pruning_order(tr))
    transitions = _TransitionCache(q, r_float32; batch_lengths = lengths)
    dp = _downpass(tr, ss, tipcl, w, transitions; min_branchlength = min_branchlength,
                   rootedge = rootedge, fixnode = fixnode, fixlikes = fixlikes)
    nn = nnodes(tr)
    ns = nstates(ss)
    splits = _uppass_workspace(w, ns, r_float32)
    fixes = _normalise_fixes(nn, ns, fixnode, fixlikes)

    uppass_top = zeros(Float64, nn, ns)
    uppass_bottom = zeros(Float64, nn, ns)

    root = root_node(tr)
    uppass_top[root, :] .= 1.0 / ns        # R: 1/length(starting_probs)

    # Root first, then every other internal node parent-before-child.
    for anc in (root, reverse(pruning_order(tr))...)
        is_tip(tr, anc) && continue

        l = left_child(tr, anc)
        r = right_child(tr, anc)
        hook = branch_length(tr, l) < min_branchlength ||
               branch_length(tr, r) < min_branchlength
        split = hook ? _uppass_workspace(_identity_weights(ss), ns, r_float32) : splits

        if anc != root
            mother = parent_node(tr, anc)
            sister = left_child(tr, mother) == anc ? right_child(tr, mother) :
                     left_child(tr, mother)
            sister_is_left = left_child(tr, mother) == sister

            # 2. uppass probabilities at the bottom of anc's branch
            _uppass_child!(view(uppass_bottom, anc, :), split, view(uppass_top, mother, :),
                           view(dp.branch_bottom, sister, :), !sister_is_left)
            # 3. forward exponentiation up to the focal node
            uppass_top[anc, :] .= _apply_transition_transpose(
                transitions, branch_length(tr, anc), uppass_bottom[anc, :])
        end

        # 4. propagate to the tips.  The tip's own uppass probability is the
        # marginal on ITS side of the split, with the sibling's downpass
        # likelihoods on the other side.
        if is_tip(tr, l)
            _uppass_child!(view(uppass_bottom, l, :), split, view(uppass_top, anc, :),
                           view(dp.branch_bottom, r, :), true)
            uppass_top[l, :] .= _apply_transition_transpose(
                transitions, branch_length(tr, l), uppass_bottom[l, :])
        end
        if is_tip(tr, r)
            _uppass_child!(view(uppass_bottom, r, :), split, view(uppass_top, anc, :),
                           view(dp.branch_bottom, l, :), false)
            uppass_top[r, :] .= _apply_transition_transpose(
                transitions, branch_length(tr, r), uppass_bottom[r, :])
        end

        # R applies the fixed likelihoods to the uppass at the END of the node's
        # iteration, after the tip propagation above.
        if fixes !== nothing
            k = findfirst(==(anc), fixes[1])
            k === nothing || (uppass_top[anc, :] .*= view(fixes[2], k, :))
        end
    end

    # 5. combine
    top = dp.node_relprobs .* uppass_top
    top[root, :] .= dp.node_relprobs[root, :]
    _normalise_rows!(top, r_float32)

    bottom = dp.branch_bottom .* uppass_bottom
    _normalise_rows!(bottom, r_float32)

    return AncestralProbs(top, bottom, uppass_top, uppass_bottom, dp)
end

function _normalise_rows!(M::Matrix{Float64}, exact::Bool = false)
    for i in 1:size(M, 1)
        s = r_sum(view(M, i, :), exact)
        s > 0 && (M[i, :] ./= s)
    end
    return M
end

function _uppass_workspace(w, ns, exact = false)
    rs = row_sums(w, ns; r_float32 = exact)
    share = [rs[a] <= 0 ? 0.0 : w.weight[k] / rs[a] for (k, a) in enumerate(w.ancestor)]
    groups = if exact
        indices = ([Int[] for _ in 1:ns], [Int[] for _ in 1:ns])
        for k in eachindex(w.weight)
            push!(indices[1][w.left[k]], k)
            push!(indices[2][w.right[k]], k)
        end
        indices
    end
    return (; w, share, p = similar(share), groups)
end

# Only the focal daughter is needed. Keep the original event order when
# marginalizing the scenario probabilities, including R's grouped sums.
function _uppass_child!(out, split, ancestor, sister, is_left)
    (; w, share, p, groups) = split
    focal, other = is_left ? (w.left, w.right) : (w.right, w.left)
    fill!(out, 0.0)
    for k in eachindex(w.weight)
        p[k] = ancestor[w.ancestor[k]] * sister[other[k]] * share[k]
    end
    total = r_sum(p, groups !== nothing)
    total > 0 || return out
    if groups === nothing
        for k in eachindex(p)
            out[focal[k]] += p[k] / total
        end
    else
        p ./= total
        indices = is_left ? groups[1] : groups[2]
        for n in eachindex(out)
            isempty(indices[n]) || (out[n] = r_sum(view(p, indices[n])))
        end
    end
    return out
end

# The "no cladogenesis" table R substitutes for hook branches: every non-null
# state splits into itself, with weight 1.
function _identity_weights(ss::StateSpace)
    anc = Int[]
    left = Int[]
    right = Int[]
    weight = Float64[]
    offset = ss.include_null_range ? 1 : 0
    i = offset
    for state in ss.states
        isempty(state) && continue
        i += 1
        push!(anc, i); push!(left, i); push!(right, i); push!(weight, 1.0)
    end
    return CladogenesisWeights(anc, left, right, weight)
end

"""
    ancestral_probs(tr, ss, model, tipcl; kwargs...) -> AncestralProbs

Build `Q` and the cladogenesis weights from `model` (with its linked parameters
applied) and return the marginal ancestral state probabilities.
"""
function ancestral_probs(tr::BGTree, ss::StateSpace, model::Model,
                         tipcl::AbstractMatrix; kwargs...)
    m = linked(model)
    return ancestral_probs(tr, ss, tipcl, qmatrix(ss, m), cladogenesis_weights(ss, m);
                           kwargs...)
end

"""
    ancestral_probs(tr, ss, tips::TipRanges, model; kwargs...) -> AncestralProbs

Convenience form that builds `Q` and the cladogenesis weights from `model`
(with its linked parameters applied, as [`loglikelihood`](@ref) does).
"""
function ancestral_probs(tr::BGTree, ss::StateSpace, tips::TipRanges, model::Model;
                         use_ambiguities::Bool = false, kwargs...)
    m = linked(model)
    tipcl = tip_condlikes(tr, tips;
                          max_range_size = ss.max_range_size,
                          include_null_range = ss.include_null_range,
                          use_ambiguities = use_ambiguities)
    return ancestral_probs(tr, ss, tipcl, qmatrix(ss, m), cladogenesis_weights(ss, m);
                           kwargs...)
end
