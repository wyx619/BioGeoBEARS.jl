"""
    transition_matrix(Q, t) -> Matrix{Float64}

Return `exp(t·Q)` using Julia's dense scaling-and-squaring implementation.
This materialises the full matrix; for large sparse rate matrices use
[`apply_transition`](@ref) or [`apply_transition_transpose`](@ref) instead.
"""
function transition_matrix(Q::AbstractMatrix, t::Real)
    n = size(Q, 1)
    size(Q, 2) == n ||
        throw(ArgumentError("transition_matrix needs a square matrix, got $(size(Q))"))
    t == 0 && return Matrix{Float64}(I, n, n)
    return exp(Matrix{Float64}(Q) .* float(t))
end

# Scratch matrices for the balanced Padé approximation used by LinearAlgebra.exp.
# A cache owns its workspace. An uncached result lives until the next call.
struct _PadeWorkspace
    scaled::Matrix{Float64}
    square::Matrix{Float64}
    fourth::Matrix{Float64}
    sixth::Matrix{Float64}
    odd::Matrix{Float64}
    even::Matrix{Float64}
end

_PadeWorkspace(n::Int) = _PadeWorkspace(ntuple(_ -> Matrix{Float64}(undef, n, n), 6)...)

_transition_capacity(n) = min(128, (1 << 20) ÷ max(1, n * n))

# The rate matrix is fixed for the cache's lifetime.
struct _TransitionCache{Q<:AbstractMatrix}
    q::Q
    matrices::Dict{Float64,Matrix{Float64}}
    capacity::Int
    work::Union{Nothing,_PadeWorkspace}
end

function _TransitionCache(q::AbstractMatrix; batch_lengths = nothing)
    n = LinearAlgebra.checksquare(q)
    capacity = _transition_capacity(n)
    if batch_lengths !== nothing
        limit = (16 << 20) ÷ max(1, sizeof(Float64) * n * n)
        capacity = min(length(Set(batch_lengths)), limit)
    end
    return _TransitionCache(q, Dict{Float64,Matrix{Float64}}(), capacity, _PadeWorkspace(n))
end

function (cache::_TransitionCache)(t::Float64)
    P = get(cache.matrices, t, nothing)
    P === nothing || return P
    P = _pade_transition!(cache.work, cache.q, t)
    if length(cache.matrices) < cache.capacity
        P = copy(P)
        cache.matrices[t] = P
    end
    return P
end

# Higham's scaling-and-squaring algorithm. Keep the polynomial evaluation
# order of LinearAlgebra.exp so the same rates yield the same likelihoods.
function _pade_transition!(work::_PadeWorkspace, q, t)
    A = work.scaled
    if iszero(t)
        copyto!(A, I)
        return A
    end
    if q isa Matrix
        @. A = q * t
    else
        copyto!(A, q)
        rmul!(A, t)
    end
    issymmetric(A) && return LinearAlgebra.exp!(A)
    lo, hi, scale = LAPACK.gebal!('B', A)
    norm1 = opnorm(A, 1)
    if norm1 <= 2.1
        X = _pade_small!(work, norm1)
    else
        X = _pade_large!(work, norm1)
    end
    # Undo the diagonal scaling and the permutations from GEBAL.
    for j in lo:hi
        @views X[j, :] .*= scale[j]
        @views X[:, j] ./= scale[j]
    end
    for j in (lo - 1):-1:1
        LinearAlgebra.rcswap!(j, Int(scale[j]), X)
    end
    for j in (hi + 1):size(A, 1)
        LinearAlgebra.rcswap!(j, Int(scale[j]), X)
    end
    return X
end

function _pade_small!(work, norm1)
    coefficients = if norm1 <= 0.015
        (120., 60., 12., 1.)
    elseif norm1 <= 0.25
        (30240., 15120., 3360., 420., 30., 1.)
    elseif norm1 <= 0.95
        (17297280., 8648640., 1995840., 277200., 25200., 1512., 56., 1.)
    else
        (17643225600., 8821612800., 2075673600., 302702400., 30270240.,
         2162160., 110880., 3960., 90., 1.)
    end
    A, A2 = work.scaled, work.square
    odd, even = work.odd, work.even
    mul!(A2, A, A)
    @. odd = coefficients[4] * A2
    @. even = coefficients[3] * A2
    for i in diagind(A)
        odd[i] += coefficients[2]
        even[i] += coefficients[1]
    end
    power = A2
    for k in 6:2:length(coefficients)
        dest = power === work.fourth ? work.sixth : work.fourth
        power = mul!(dest, power, A2)
        @. odd += coefficients[k] * power
        @. even += coefficients[k - 1] * power
    end
    mul!(power, A, odd)
    @. odd = even + power
    @. even -= power
    return LAPACK.gesv!(even, odd)[1]
end

function _pade_large!(work, norm1)
    A, A2, A4, A6 = work.scaled, work.square, work.fourth, work.sixth
    odd, even = work.odd, work.even
    squarings = max(0, ceil(Int, log2(norm1 / 5.4)))
    squarings > 0 && (A ./= exp2(squarings))
    mul!(A2, A, A)
    mul!(A4, A2, A2)
    mul!(A6, A2, A4)

    # Order 13, grouping powers by A^6. Reuse A once the odd part is complete.
    @. odd = A6 + 16380. * A4 + 40840800. * A2
    @. even = 33522128640. * A6 + 10559470521600. * A4 + 1187353796428800. * A2
    for i in diagind(A)
        even[i] += 32382376266240000.
    end
    mul!(even, A6, odd, 1.0, 1.0)
    mul!(odd, A, even)
    @. A = 182. * A6 + 960960. * A4 + 1323241920. * A2
    @. even = 670442572800. * A6 + 129060195264000. * A4 + 7771770303897600. * A2
    for i in diagind(A)
        even[i] += 64764752532480000.
    end
    mul!(even, A6, A, 1.0, 1.0)
    @. A = even + odd
    @. even -= odd
    X = LAPACK.gesv!(even, A)[1]
    for _ in 1:squarings
        mul!(even, X, X)
        X, even = even, X
    end
    return X
end

function _apply_transition(cache::_TransitionCache, t::Float64, v::AbstractVector)
    t == 0 && cache.q isa SparseMatrixCSC && return Vector{Float64}(v)
    P = cache(t)
    return P * v
end

function _apply_transition!(dest, cache::_TransitionCache, t, v)
    iszero(t) && return copyto!(dest, v)
    P = cache(t)
    return mul!(dest, P, v)
end

function _apply_transition_transpose(cache::_TransitionCache, t::Float64, v::AbstractVector)
    P = cache(t)
    return P' * v
end

function _apply_transition_transpose!(dest, cache::_TransitionCache, t, v)
    P = cache(t)
    return mul!(dest, P', v)
end

_transition_row(cache::_TransitionCache, t::Float64, state::Integer) = cache(t)[state, :]

# A likelihood-only pass needs exp(tQ)v once per branch. Uniformization
# evaluates this action with sparse products and nonnegative terms, avoiding a
# dense matrix exponential when the number of states is large. For positive
# times, large x = rate*t is handled by splitting the interval into steps with
# x <= _UNIFORMIZATION_MAX_X and applying the nonnegative sparse action
# repeatedly. This is much cheaper than a dense Padé exponential when one rate
# matrix is reused across many branches.
const _UNIFORMIZATION_MAX_X = 256.0
const _UNIFORMIZATION_MAX_TERMS = 512

# On a full range space without switching, a row has at most one neighbour
# per area plus the diagonal. Store those short rows contiguously for repeated
# products. The width is bounded to keep padding and specialization small.
struct _UniformizationRows{W}
    columns::Matrix{Int32}
    values::Matrix{Float64}
    counts::Vector{Int}
    right_term::Vector{Float64}
    right_next::Vector{Float64}
end

function _pack_rows!(rows::_UniformizationRows{W}, shifted) where W
    (; columns, values, counts) = rows
    n = length(counts)
    size(shifted) == (n, n) || return nothing
    fill!(counts, 0)
    fill!(values, 0.0)
    # Traverse CSC columns in order so each dot product has the same rounding
    # as mul!. Unused slots have zero weight and a valid column index.
    @inbounds for j in axes(shifted, 2), p in nzrange(shifted, j)
        i = rowvals(shifted)[p]
        k = counts[i] + 1
        k > W && return nothing
        counts[i] = k
        columns[k, i] = j
        values[k, i] = nonzeros(shifted)[p]
    end
    return rows
end

function _packed_rows(shifted, width)
    n = size(shifted, 1)
    256 <= n <= typemax(Int32) && 1 <= width <= 16 || return nothing
    # Require at least 80% occupancy to limit work on padded zeros.
    5 * nnz(shifted) >= 4 * n * width || return nothing
    rows = _UniformizationRows{width}(ones(Int32, width, n), zeros(width, n),
                                     zeros(Int, n), zeros(n), zeros(n))
    return _pack_rows!(rows, shifted)
end

mutable struct _Uniformization{R}
    q::SparseMatrixCSC{Float64,Int}
    shifted::SparseMatrixCSC{Float64,Int}
    shiftedT::Union{Nothing,SparseMatrixCSC{Float64,Int}}
    packed::Union{Nothing,R}
    rate::Float64
    term::Vector{Float64}
    next::Vector{Float64}
    basis::Vector{Float64}
    rows::Dict{Tuple{Float64,Int},Vector{Float64}}
    row_capacity::Int
end

_transition_row_capacity(n) = min(1 << 20, (4 << 20) ÷ max(1, n * sizeof(Float64)))

function _sparse_transitions(q::SparseMatrixCSC{Float64,Int}, width::Int = 0)
    # The largest exit rate bounds all entries of a generator. Include small
    # off-diagonal entries even if the diagonal rounded to zero.
    rate = maximum(abs, nonzeros(q); init = 0.0)
    shifted = q + rate * I
    any(<(0), nonzeros(shifted)) && return _TransitionCache(q)
    rate > 0 && (nonzeros(shifted) ./= rate)
    n = size(q, 1)
    packed = _packed_rows(shifted, width)
    return _Uniformization{typeof(packed)}(q, shifted, nothing, packed, rate,
        zeros(n), zeros(n), zeros(n), Dict{Tuple{Float64,Int},Vector{Float64}}(),
        _transition_row_capacity(n))
end

function _reuse_sparse_transitions!(action::_Uniformization,
                                     q::SparseMatrixCSC{Float64,Int})
    rate = maximum(abs, nonzeros(q); init = 0.0)
    same_pattern = action.q === q ||
        (size(action.shifted) == size(q) && nnz(action.shifted) == nnz(q) &&
         rowvals(action.shifted) == rowvals(q) && colptr(action.shifted) == colptr(q))
    if same_pattern
        copyto!(action.shifted, q)
        @inbounds for i in axes(q, 1)
            action.shifted[i, i] += rate
        end
    else
        action.shifted = q + rate * I
    end
    rate > 0 && (nonzeros(action.shifted) ./= rate)
    action.q = q
    action.rate = rate
    action.shiftedT = nothing
    if action.packed !== nothing
        action.packed = _pack_rows!(action.packed, action.shifted)
    end
    # Cached transition rows belong to the previous Q.
    empty!(action.rows)
    return action
end

function _apply_transition(action::_Uniformization, t::Float64, v::AbstractVector)
    return _apply_transition!(Vector{Float64}(undef, length(v)), action, t, v)
end

function _apply_transition!(result, action::_Uniformization, t, v)
    shifted = action.packed === nothing ? action.shifted : action.packed
    return _uniformization_action!(result, shifted, action, t, v, false)
end

function _apply_transition_transpose(action::_Uniformization, t::Float64, v::AbstractVector)
    return _apply_transition_transpose!(Vector{Float64}(undef, length(v)), action, t, v)
end

function _apply_transition_transpose!(dest, action::_Uniformization, t, v)
    if action.shiftedT === nothing
        action.shiftedT = SparseMatrixCSC(transpose(action.shifted))
    end
    return _uniformization_action!(dest, action.shiftedT, action, t, v, true)
end

function _transition_row(action::_Uniformization, t::Float64, state::Integer)
    key = (t, Int(state))
    cached = get(action.rows, key, nothing)
    cached !== nothing && return copy(cached)
    fill!(action.basis, 0.0)
    action.basis[state] = 1.0
    row = _apply_transition_transpose(action, t, action.basis)
    if length(action.rows) < action.row_capacity
        action.rows[key] = copy(row)
    end
    return row
end

function _uniformization_term!(next, result, shifted, term, factor)
    mul!(next, shifted, term)
    unchanged = true
    @inbounds for i in eachindex(result)
        next[i] *= factor
        updated = result[i] + next[i]
        unchanged &= updated == result[i]
        result[i] = updated
    end
    return unchanged
end

function _uniformization_term!(next, result, rows::_UniformizationRows{W}, term, factor) where W
    (; columns, values) = rows
    unchanged = true
    # Scale only after the dot product. Fuse the update and convergence test
    # with the product without moving the factor into individual summands.
    @inbounds @simd for i in eachindex(result)
        s = 0.0
        for k in 1:W
            s = muladd(values[k, i], term[columns[k, i]], s)
        end
        next[i] = s * factor
        updated = result[i] + next[i]
        unchanged &= updated == result[i]
        result[i] = updated
    end
    return unchanged
end

# Reuse each index and coefficient for both daughters. Branch lengths, Poisson
# factors and convergence are independent, including when one branch finishes
# many terms before its sister.
function _apply_daughters!(left, right, action, tl, tr, vl, vr)
    if action isa _Uniformization && action.packed !== nothing
        xl, xr = action.rate * tl, action.rate * tr
        if 0 < xl <= _UNIFORMIZATION_MAX_X && 0 < xr <= _UNIFORMIZATION_MAX_X &&
           !any(<(0), vl) && !any(<(0), vr)
            copyto!(left, vl)
            copyto!(right, vr)
            return _uniformization_pair!(left, right, action, action.packed, xl, xr)
        end
    end
    _apply_transition!(left, action, tl, vl)
    _apply_transition!(right, action, tr, vr)
    return nothing
end

function _uniformization_pair!(left, right, action, rows::_UniformizationRows{W}, xl, xr) where W
    (; columns, values) = rows
    lterm, lnext = copyto!(action.term, left), action.next
    rterm, rnext = copyto!(rows.right_term, right), rows.right_next
    ldone = rdone = false
    for k in 1:_uniformization_limit(max(xl, xr))
        if ldone
            rdone = _uniformization_term!(rnext, right, rows, rterm, xr / k) && k > xr
        elseif rdone
            ldone = _uniformization_term!(lnext, left, rows, lterm, xl / k) && k > xl
        else
            fl, fr = xl / k, xr / k
            ldone, rdone = k > xl, k > xr
            @inbounds @simd for i in eachindex(left, right)
                sl = sr = 0.0
                for p in 1:W
                    j, c = columns[p, i], values[p, i]
                    sl = muladd(c, lterm[j], sl)
                    sr = muladd(c, rterm[j], sr)
                end
                lnext[i], rnext[i] = sl * fl, sr * fr
                ul, ur = left[i] + lnext[i], right[i] + rnext[i]
                ldone &= ul == left[i]
                rdone &= ur == right[i]
                left[i], right[i] = ul, ur
            end
        end
        if ldone && rdone
            all(isfinite, left) && all(isfinite, right) || break
            rmul!(left, exp(-xl))
            rmul!(right, exp(-xr))
            return nothing
        end
        lterm, lnext = lnext, lterm
        rterm, rnext = rnext, rterm
    end
    throw(ErrorException("uniformization series did not converge"))
end

_uniformization_limit(x) = max(_UNIFORMIZATION_MAX_TERMS, ceil(Int, x + 16 * sqrt(x) + 64))

function _uniformization_step!(result, shifted, action::_Uniformization, x)
    term, next = action.term, action.next
    copyto!(term, result)
    for k in 1:_uniformization_limit(x)
        unchanged = _uniformization_term!(next, result, shifted, term, x / k)
        if unchanged && k > x
            all(isfinite, result) || return false
            rmul!(result, exp(-x))
            return true
        end
        term, next = next, term
    end
    return false
end

function _uniformization_nonnegative!(result, shifted, action::_Uniformization,
                                      steps::Int, step_x::Float64, source)
    copyto!(result, source)
    for _ in 1:steps
        _uniformization_step!(result, shifted, action, step_x) ||
            throw(ErrorException("uniformization series did not converge"))
    end
    return result
end

function _uniformization_action!(result, shifted, action::_Uniformization, t, v, transpose_action::Bool)
    (t == 0 || action.rate == 0) && return copyto!(result, v)
    x = action.rate * t
    if x < 0
        # Negative times are outside the probabilistic domain; keep the general
        # matrix-exponential definition for this rarely used public action.
        P = transition_matrix(Matrix(action.q), t)
        return transpose_action ? mul!(result, transpose(P), v) : mul!(result, P, v)
    end
    steps = max(1, ceil(Int, x / _UNIFORMIZATION_MAX_X))
    step_x = x / steps
    if !any(<(0), v)
        return _uniformization_nonnegative!(result, shifted, action, steps, step_x, v)
    end
    # Uniformization converges monotonically for nonnegative inputs. Handle
    # signed public inputs by linearity using positive and negative parts.
    positive = similar(v)
    negative = similar(v)
    @inbounds for i in eachindex(v)
        value = v[i]
        if value < 0
            positive[i] = 0.0
            negative[i] = -value
        else
            positive[i] = value
            negative[i] = 0.0
        end
    end
    _uniformization_nonnegative!(result, shifted, action, steps, step_x, positive)
    if any(>(0), negative)
        neg_result = similar(v)
        _uniformization_nonnegative!(neg_result, shifted, action, steps, step_x, negative)
        @. result -= neg_result
    end
    return result
end

"""
    apply_transition(Q, t, v) -> Vector{Float64}

Return `exp(t·Q) · v`.

Sparse rate matrices with sufficiently many states use uniformization for
nonnegative `t` instead of forming a dense exponential. Large `rate * t`
products are split into several nonnegative sparse steps, so long branches and
large trial rates do not fall back to a dense matrix exponential. Signed `v`
is handled by linearity.
"""
function apply_transition(Q::AbstractMatrix, t::Real, v::AbstractVector)
    if Q isa SparseMatrixCSC{Float64,Int} &&
       size(Q, 1) >= _SPARSE_LIKELIHOOD_MIN_STATES
        return _apply_transition(_sparse_transitions(Q), Float64(t), v)
    end
    return transition_matrix(Q, t) * v
end

"""
    apply_transition_transpose(Q, t, v) -> Vector{Float64}

Return `exp(t·Q)' · v`, using the same sparse uniformization and split-step
strategy as [`apply_transition`](@ref).
"""
function apply_transition_transpose(Q::AbstractMatrix, t::Real, v::AbstractVector)
    if Q isa SparseMatrixCSC{Float64,Int} &&
       size(Q, 1) >= _SPARSE_LIKELIHOOD_MIN_STATES
        return _apply_transition_transpose(_sparse_transitions(Q), Float64(t), v)
    end
    return transition_matrix(Q, t)' * v
end
