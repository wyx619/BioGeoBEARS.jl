# Anagenetic transition rates.

"""
    qmatrix(ss::StateSpace, model::Model;
            dispersal_multipliers=nothing, extinction_modifiers=nothing,
            r_float32=false) -> SparseMatrixCSC

The instantaneous anagenesis rate matrix for `ss`, built from the model's `d`,
`e` and `a`.

`dispersal_multipliers` is the `nareas × nareas` matrix of distance / manual
multipliers applied to `d` and `a`; `extinction_modifiers` is the length-`nareas`
vector of area-dependent extinction multipliers applied to `e`.  Both default to
all ones, which is what a non-stratified analysis without distance matrices
uses.

The diagonal is minus the sum of off-diagonal entries, so each row sums to zero.

`r_float32` reproduces a quirk of R's `cladoRcpp::rcpp_states_list_to_DEmat()`:
it accumulates both dispersal entries and row sums in C `float`, visiting
destinations in state order. This matters when the result feeds a fixed-seed
simulation that must match R bit for bit (see [`stochastic_map`](@ref)); for
likelihood work the double version is the accurate one.
"""
function qmatrix(ss::StateSpace, model::Model;
                 dispersal_multipliers = nothing,
                 distances = nothing,
                 extinction_modifiers = nothing,
                 r_float32::Bool = false)
    n = nareas(ss)
    d = model["d"]
    e = model["e"]
    a = model["a"]

    mult = dispersal_multipliers === nothing ? ones(n, n) :
           Matrix{Float64}(dispersal_multipliers)
    mult = _apply_distance_exponent(mult, distances, model["x"], n)
    emod = extinction_modifiers === nothing ? ones(n) :
           Vector{Float64}(extinction_modifiers)
    size(mult) == (n, n) ||
        throw(ArgumentError("dispersal_multipliers is $(size(mult)), expected ($n, $n)"))
    length(emod) == n ||
        throw(ArgumentError("extinction_modifiers has $(length(emod)) entries, expected $n"))

    dmat = d .* mult
    amat = a .* mult
    elist = e .* emod

    ns = length(ss)
    lookup = Dict{Vector{Int},Int}(state => i for (i, state) in enumerate(ss.states))

    rows = Int[]
    cols = Int[]
    vals = Float64[]

    for i in 1:ns
        state = ss.states[i]

        # range expansion: add one area
        for x in 1:n
            x in state && continue
            target = sort!(vcat(state, x))
            j = get(lookup, target, 0)
            j == 0 && continue
            w = if r_float32
                total = 0.0f0
                for from in state
                    total += Float32(dmat[from, x])
                end
                Float64(total)
            else
                sum((dmat[from, x] for from in state); init = 0.0)
            end
            w == 0 && continue
            push!(rows, i); push!(cols, j); push!(vals, w)
        end

        # range contraction: drop one area (a size-1 range contracts to the null range)
        for x in state
            target = [y for y in state if y != x]
            j = get(lookup, target, 0)
            j == 0 && continue
            w = elist[x]
            w == 0 && continue
            push!(rows, i); push!(cols, j); push!(vals, w)
        end

        # single-area range switching (the "a" parameter; zero by default)
        if length(state) == 1
            from = state[1]
            for to in 1:n
                to == from && continue
                j = get(lookup, [to], 0)
                j == 0 && continue
                w = amat[from, to]
                w == 0 && continue
                push!(rows, i); push!(cols, j); push!(vals, w)
            end
        end
    end

    totals = zeros(Float64, ns)
    if r_float32
        # cladoRcpp scans columns in order and rounds after every addition.
        vals .= Float32.(vals)
        for k in sortperm(cols)
            i = rows[k]
            totals[i] = Float32(totals[i] + vals[k])
        end
    else
        for k in eachindex(vals)
            totals[rows[k]] += vals[k]
        end
    end
    for (i, s) in enumerate(totals)
        if s >= 1e-15
            push!(rows, i); push!(cols, i)
            push!(vals, -s)
        end
    end

    return sparse(rows, cols, vals, ns, ns)
end

"""
    row_sums(q) -> Vector{Float64}

Row sums of a rate matrix; all zero for a well-formed `Q`.
"""
row_sums(q::AbstractMatrix) = vec(sum(q, dims = 2))

# In a fit with no range switching, Q has one entry per
# expansion or contraction. Locate them once using positive d and e.
struct _RateTemplate
    q::SparseMatrixCSC{Float64,Int}
    gains::Vector{Int}
    destinations::Vector{Int}
    losses::Vector{Int}
    diagonal::Vector{Int}
    totals::Vector{Float64}
    expansion::Vector{Float64}
end

function _RateTemplate(ss::StateSpace, mult = nothing)
    mult === nothing || size(mult) == (nareas(ss), nareas(ss)) ||
        throw(ArgumentError("dispersal multipliers must match the number of areas"))
    q = qmatrix(ss, Model(:DEC))
    gains, losses, diagonal = Int[], Int[], Int[]
    destinations = Int[]
    for j in axes(q, 2), k in nzrange(q, j)
        i = rowvals(q)[k]
        if i == j
            push!(diagonal, k)
        elseif length(ss.states[i]) < length(ss.states[j])
            push!(gains, k)
            if mult !== nothing
                push!(destinations, only(x for x in ss.states[j] if x ∉ ss.states[i]))
            end
        else
            push!(losses, k)
        end
    end
    if mult !== nothing
        # qmatrix adds gains in destination-area order within each row.
        order = sortperm(destinations)
        gains, destinations = gains[order], destinations[order]
    end
    return _RateTemplate(q, gains, destinations, losses, diagonal, zeros(length(ss)), zeros(nareas(ss)))
end

_fit_rates(ss, model, mult = nothing) =
    param(model, "a").kind == "fixed" && iszero(model["a"]) ? _RateTemplate(ss, mult) : nothing
_fit_qmatrix!(::Nothing, ss, model, mult = nothing) =
    qmatrix(ss, model; dispersal_multipliers = mult)

function _fit_qmatrix!(rates::_RateTemplate, ss, model, mult = nothing)
    (; q, gains, losses, diagonal, totals, expansion) = rates
    d, e = model["d"], model["e"]
    rows, vals = rowvals(q), nonzeros(q)
    fill!(totals, 0.0)
    # Keep the repeated additions of d, then the gains-before-losses row
    # sum used by qmatrix. Multiplying d by range size can round differently.
    if mult === nothing
        rate = 0.0
        for n in eachindex(expansion)
            rate += d
            expansion[n] = rate
        end
        for k in gains
            i = rows[k]
            vals[k] = expansion[length(ss.states[i])]
            totals[i] += vals[k]
        end
    else
        for (k, x) in zip(gains, rates.destinations)
            i = rows[k]
            vals[k] = sum((d * mult[a, x] for a in ss.states[i]); init = 0.0)
            totals[i] += vals[k]
        end
    end
    for k in losses
        vals[k] = e
        totals[rows[k]] += e
    end
    for k in diagonal
        total = totals[rows[k]]
        vals[k] = total >= 1e-15 ? -total : 0.0
    end
    return q
end

# R multiplies the manual dispersal multipliers by `distances^x`, where `x` is
# the model's distance exponent (`calc_transition_matrices_v1.R:114`).  With
# `x = 0` the distances have no effect; `x = -1` is inverse-distance weighting.
function _apply_distance_exponent(mult::Matrix{Float64}, distances, xexp::Float64,
                                  n::Int)
    distances === nothing && return mult
    dmat = Matrix{Float64}(distances)
    size(dmat) == (n, n) ||
        throw(ArgumentError("distances is $(size(dmat)), expected ($n, $n)"))
    any(<(0), dmat) &&
        throw(ArgumentError("distances must be non-negative"))
    return mult .* dmat .^ xexp
end
