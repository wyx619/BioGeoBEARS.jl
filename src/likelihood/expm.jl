# Matrix exponentiation and transition probabilities.

"""
    r_sum(v, exact = true) -> Float64

R's `sum()` for a double vector.

R accumulates the terms sequentially in a `long double` (a 64-bit mantissa on
x86-64) and rounds once at the end, whereas Julia uses pairwise summation in
`Float64`.  The two can differ by an ulp, which is enough to flip a BSM sample,
so the R-faithful paths use this instead of `sum`.

`exact = false` falls back to `sum(v)`.
"""
function r_sum(v, exact::Bool = true)
    exact || return Float64(sum(v))
    acc = BigFloat(0.0; precision = 64)
    for x in v
        acc = acc + BigFloat(x; precision = 64)
    end
    return Float64(acc)
end

"""
    transition_matrix(Q, t; exact = true) -> Matrix{Float64}

`exp(t·Q)`, the transition matrix over time `t`, with
`P[i, j] = Pr(j at time t | i at time 0)`.

`Q` is a rate matrix (rows sum to zero), so every row of `P` sums to one.  A
zero-length branch returns the identity, which also keeps the null-range row
(a row of zeros) from being exponentiated.

The dense path is [`expm_expokit`](@ref), a port of EXPOKIT's `DGPADM`.  With
`exact = true` it is not merely numerically equivalent to R's
`expokit_dgpadm_Qmat()`: it performs the same floating-point operations in the
same order. BSM sampling can depend on those details.
`exact = false` swaps the reference BLAS/LAPACK kernels for the
optimised ones, which is faster but differs in the last bits.
"""
function transition_matrix(Q::AbstractMatrix, t::Real; exact::Bool = true)
    n = size(Q, 1)
    size(Q, 2) == n ||
        throw(ArgumentError("transition_matrix needs a square matrix, got $(size(Q))"))
    t == 0 && return Matrix{Float64}(I, n, n)
    # `exact` reproduces R's EXPOKIT + netlib order; the fast path is Padé with
    # scaling and squaring from LinearAlgebra, which is several times quicker on
    # the 16-256 state spaces a typical analysis has.
    exact && return expm_expokit(Q, t)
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

# The matrix and numeric mode are fixed for the cache's lifetime.
struct _TransitionCache{Q<:AbstractMatrix}
    q::Q
    exact::Bool
    matrices::Dict{Float64,Matrix{Float64}}
    capacity::Int
    work::Union{Nothing,_PadeWorkspace}
end

function _TransitionCache(q::AbstractMatrix, exact::Bool; batch_lengths = nothing)
    n = LinearAlgebra.checksquare(q)
    capacity = _transition_capacity(n)
    if batch_lengths !== nothing
        # A batch revisits every length on every map. Allow up to 16 MiB of
        # matrices when this covers more of the tree than the single-pass cache.
        limit = (16 << 20) ÷ max(1, sizeof(Float64) * n * n)
        capacity = min(length(Set(batch_lengths)), limit)
    end
    work = exact ? nothing : _PadeWorkspace(n)
    return _TransitionCache(q, exact, Dict{Float64,Matrix{Float64}}(), capacity, work)
end

function (cache::_TransitionCache)(t::Float64)
    P = get(cache.matrices, t, nothing)
    P === nothing || return P
    P = cache.exact ? transition_matrix(cache.q, t) : _pade_transition!(cache.work, cache.q, t)
    if length(cache.matrices) < cache.capacity
        P = cache.exact ? P : copy(P)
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
    copyto!(A, q)
    rmul!(A, t)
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
    return cache.exact ? _ref_gemv!(zeros(Float64, size(P, 1)), P, v) : P * v
end

function _apply_transition!(dest, cache::_TransitionCache, t, v)
    iszero(t) && return copyto!(dest, v)
    P = cache(t)
    return cache.exact ? _ref_gemv!(dest, P, v) : mul!(dest, P, v)
end

function _apply_transition_transpose(cache::_TransitionCache, t::Float64, v::AbstractVector)
    P = cache(t)
    return cache.exact ? _ref_gemvT!(zeros(Float64, size(P, 1)), P, v) : P' * v
end

# A likelihood-only pass needs exp(tQ)v once per branch. Uniformization
# evaluates this action with sparse products and nonnegative terms, avoiding
# a dense matrix exponential when the number of states is large.
mutable struct _Uniformization
    q::SparseMatrixCSC{Float64,Int}
    shifted::SparseMatrixCSC{Float64,Int}
    rate::Float64
    term::Vector{Float64}
    next::Vector{Float64}
    fallback::Union{Nothing,_TransitionCache{SparseMatrixCSC{Float64,Int}}}
end

function _sparse_transitions(q::SparseMatrixCSC{Float64,Int})
    # The largest exit rate bounds all entries of a generator. Include small
    # off-diagonal entries even if the diagonal rounded to zero.
    rate = maximum(abs, nonzeros(q); init = 0.0)
    shifted = q + rate * I
    any(<(0), nonzeros(shifted)) && return _TransitionCache(q, false)
    rate > 0 && (nonzeros(shifted) ./= rate)
    n = size(q, 1)
    return _Uniformization(q, shifted, rate, zeros(n), zeros(n), nothing)
end

function _dense_fallback!(dest, action::_Uniformization, t, v)
    if action.fallback === nothing
        action.fallback = _TransitionCache(action.q, false)
    end
    return _apply_transition!(dest, action.fallback, t, v)
end

function _apply_transition(action::_Uniformization, t::Float64, v::AbstractVector)
    return _apply_transition!(Vector{Float64}(undef, length(v)), action, t, v)
end

function _apply_transition!(result, action::_Uniformization, t, v)
    (t == 0 || action.rate == 0) && return copyto!(result, v)
    x = action.rate * t
    # Large Poisson means need many terms. Signed inputs can cancel and
    # invalidate the componentwise convergence check.
    if !(0 <= x <= 32) || any(<(0), v)
        return _dense_fallback!(result, action, t, v)
    end
    copyto!(result, v)
    term, next = action.term, action.next
    copyto!(term, v)
    for k in 1:256
        mul!(next, action.shifted, term)
        factor = x / k
        converged = k > x
        @inbounds for i in eachindex(result)
            next[i] *= factor
            updated = result[i] + next[i]
            converged &= updated == result[i]
            result[i] = updated
        end
        if converged
            all(isfinite, result) || break
            rmul!(result, exp(-x))
            return result
        end
        term, next = next, term
    end
    return _dense_fallback!(result, action, t, v)
end

"""
    expm_expokit(Q, t; ideg = 6, exact = true) -> Matrix{Float64}

`exp(t·Q)` by EXPOKIT's `DGPADM`: an irreducible rational Padé approximation of
degree `ideg` combined with scaling and squaring.

This is a line-by-line port of `rexpokit/src/lapack/my_expokit.f`, the routine
BioGeoBEARS calls through `expokit_dgpadm_Qmat()`.  R passes `t(Q)` as the
Fortran array and reads the result back row-major, so the net effect is
`exp(t·Q)`; the two transposes are reproduced here because they change which
operands the matrix products see.
"""
function expm_expokit(Q::AbstractMatrix, t::Real; ideg::Integer = 6)
    n = size(Q, 1)
    size(Q, 2) == n ||
        throw(ArgumentError("expm_expokit needs a square matrix, got $(size(Q))"))
    ideg >= 2 || throw(ArgumentError("ideg must be at least 2, got $ideg"))
    n == 0 && return Matrix{Float64}(undef, 0, 0)
    H = permutedims(Matrix{Float64}(Q))          # R hands Fortran t(Q)
    return permutedims(_dgpadm(H, float(t), Int(ideg)))
end

# `exp(t·H)` for a dense `H`, following DGPADM statement by statement.
function _dgpadm(H::Matrix{Float64}, t::Float64, ideg::Int)
    m = size(H, 1)

    # scaling: hnorm = ||t*H||_inf, with the row sums accumulated in the
    # Fortran's own order (one pass over columns per row).
    hnorm = 0.0
    for i in 1:m
        s = 0.0
        for j in 1:m
            s += abs(H[i, j])
        end
        hnorm = max(hnorm, s)
    end
    hnorm = abs(t * hnorm)
    hnorm == 0.0 && return Matrix{Float64}(I, m, m)

    ns = max(0, trunc(Int, log(hnorm) / log(2.0)) + 2)
    scale = t / ldexp(1.0, ns)
    scale2 = scale * scale

    # Padé coefficients, in the Fortran's recurrence order.
    c = Vector{Float64}(undef, ideg + 1)
    c[1] = 1.0
    ii = ideg + 1
    jj = 2 * ideg + 1
    for k in 1:ideg
        c[k + 1] = (c[k] * Float64(ii - k)) / Float64(k * (jj - k))
    end
    cp = c[ideg]
    cq = c[ideg + 1]

    # H2 = scale2 * H * H
    H2 = zeros(Float64, m, m)
    _ref_gemm!(H2, H, H, scale2, 0.0)

    # p = cp*I, q = cq*I, plus the free workspace block.
    p = zeros(Float64, m, m)
    q = zeros(Float64, m, m)
    for j in 1:m
        p[j, j] = cp
        q[j, j] = cq
    end
    buf = zeros(Float64, m, m)

    # Horner: the Fortran rotates three blocks; `buf` is always the free one.
    iodd = 1
    k = ideg - 1
    while true
        src = iodd == 1 ? q : p
        _ref_gemm!(buf, src, H2, 1.0, 0.0)
        for j in 1:m
            buf[j, j] += c[k]
        end
        if iodd == 1
            q = buf
        else
            p = buf
        end
        buf = src
        iodd = 1 - iodd
        k -= 1
        k > 0 || break
    end

    # (+/-)(I + 2*(p\q))
    if iodd == 1
        old = q
        _ref_gemm!(buf, old, H, scale, 0.0)
        q = buf
        buf = old
    else
        old = p
        _ref_gemm!(buf, old, H, scale, 0.0)
        p = buf
        buf = old
    end

    # iq := iq - ip  (DAXPX with da = -1)
    @inbounds for idx in eachindex(q, p)
        q[idx] = q[idx] + (-1.0) * p[idx]
    end

    # DGESV: solve iq * X = ip, overwriting ip with X.
    _ref_gesv!(q, p)

    @inbounds for idx in eachindex(p)     # DSCALX with da = 2
        p[idx] = 2.0 * p[idx]
    end
    for j in 1:m
        p[j, j] += 1.0
    end

    if ns == 0 && iodd == 1
        @inbounds for idx in eachindex(p)
            p[idx] = -1.0 * p[idx]
        end
        return p
    end

    # squaring: exp(tH) = (exp(tH/2^ns))^(2^ns); the Fortran resets iodd here
    iput = p
    iodd = 1
    for _ in 1:ns
        if iodd == 1
            _ref_gemm!(q, p, p, 1.0, 0.0)
            iput = q
        else
            _ref_gemm!(p, q, q, 1.0, 0.0)
            iput = p
        end
        iodd = 1 - iodd
    end
    return iput
end

# ---------------------------------------------------------------------------
# netlib BLAS / LAPACK kernels
# ---------------------------------------------------------------------------
#
# R's rexpokit ships the netlib reference implementations. Reproduce their
# summation order for fixed-seed mapping with R-compatible precision.

# `C = alpha*A*B + beta*C`, square, no transposes.  This is the exact loop nest
# of netlib `dgemm`'s `NOTA && NOTB` branch: the inner loop is over rows of a
# column, so `C[:, j] += (alpha*B[l, j]) * A[:, l]`.
function _ref_gemm!(C::Matrix{Float64}, A::Matrix{Float64}, B::Matrix{Float64},
                    alpha::Float64, beta::Float64)
    m = size(C, 1)
    @inbounds for j in 1:m
        if beta == 0.0
            for i in 1:m
                C[i, j] = 0.0
            end
        elseif beta != 1.0
            for i in 1:m
                C[i, j] = beta * C[i, j]
            end
        end
        for l in 1:m
            temp = alpha * B[l, j]
            @simd for i in 1:m
                C[i, j] = C[i, j] + temp * A[i, l]
            end
        end
    end
    return C
end



# netlib `dgemv`'s `'N'` branch: `y = A*x`, accumulated one column at a time.
# R computes `P %*% v` the same way, so this ordering matters for bit-exactness.
function _ref_gemv!(y::AbstractVector{Float64}, A::AbstractMatrix{Float64},
                    x::AbstractVector{Float64})
    m = size(A, 1)
    fill!(y, 0.0)
    @inbounds for j in 1:size(A, 2)
        xj = x[j]
        xj == 0.0 && continue
        @simd for i in 1:m
            y[i] = y[i] + xj * A[i, j]
        end
    end
    return y
end

# netlib `dgemv`'s `'T'` branch: `y = A'*x`, a plain dot product per column.
function _ref_gemvT!(y::AbstractVector{Float64}, A::AbstractMatrix{Float64},
                     x::AbstractVector{Float64})
    @inbounds for j in 1:size(A, 2)
        s = 0.0
        for i in 1:size(A, 1)
            s = s + A[i, j] * x[i]
        end
        y[j] = s
    end
    return y
end

# netlib `dgesv` for a small system: unblocked `dgetf2` factorisation followed
# by `dgetrs`.  `A` is overwritten by its LU factors, `B` by the solution.
function _ref_gesv!(A::Matrix{Float64}, B::Matrix{Float64})
    n = size(A, 1)
    nrhs = size(B, 2)
    ipiv = Vector{Int}(undef, n)

    @inbounds for j in 1:n
        # pivot: first index of the largest magnitude in the column
        p = j
        amax = abs(A[j, j])
        for i in j+1:n
            if abs(A[i, j]) > amax
                amax = abs(A[i, j])
                p = i
            end
        end
        ipiv[j] = p
        if A[p, j] != 0.0
            if p != j
                for col in 1:n
                    A[j, col], A[p, col] = A[p, col], A[j, col]
                end
            end
            for i in j+1:n
                A[i, j] = A[i, j] * (1.0 / A[j, j])
            end
        end
        if j < n
            for col in j+1:n
                if A[j, col] != 0.0
                    for i in j+1:n
                        A[i, col] = A[i, col] - A[i, j] * A[j, col]
                    end
                end
            end
        end
    end

    # dgetrs: apply the row interchanges, then solve L*Y = PB and U*X = Y.
    @inbounds for i in 1:n-1
        if ipiv[i] != i
            for col in 1:nrhs
                B[i, col], B[ipiv[i], col] = B[ipiv[i], col], B[i, col]
            end
        end
    end
    @inbounds for col in 1:nrhs
        for k in 1:n
            if B[k, col] != 0.0
                for i in k+1:n
                    B[i, col] = B[i, col] - B[k, col] * A[i, k]
                end
            end
        end
        for k in n:-1:1
            if B[k, col] != 0.0
                B[k, col] = B[k, col] / A[k, k]
                for i in 1:k-1
                    B[i, col] = B[i, col] - B[k, col] * A[i, k]
                end
            end
        end
    end
    return B
end

"""
    apply_transition(Q, t, v; exact = true) -> Vector{Float64}

`exp(t·Q) · v`.

`Q` is normally sparse (the rate matrix produced by `qmatrix`), but R's
likelihood path densifies it and uses `expokit_dgpadm_Qmat()`, so `exact = true`
goes through the same [`expm_expokit`](@ref) port. `exact = false` densifies
`Q` and calls `LinearAlgebra.exp`.

Both paths satisfy `exp(tA)·0 = 0`, so an unreachable segment stays
at zero instead of producing NaNs.
"""
apply_transition(Q::AbstractMatrix, t::Real, v::AbstractVector; exact::Bool = true) =
    exact ? _ref_gemv!(zeros(Float64, size(Q, 1)), _dense_transition(Q, t), v) :
            transition_matrix(Q, t; exact = false) * v

# `exp(t·Q)` as a dense matrix, shared by the exact matvec path.
_dense_transition(Q, t) = transition_matrix(Q, t; exact = true)

function apply_transition(Q::SparseMatrixCSC, t::Real, v::AbstractVector;
                          exact::Bool = true)
    t == 0 && return Vector{Float64}(v)
    exact && return _ref_gemv!(zeros(Float64, size(Q, 1)), _dense_transition(Q, t), v)
    return transition_matrix(Q, t; exact = false) * v
end

"""
    apply_transition_transpose(Q, t, v; exact = true) -> Vector{Float64}

`exp(t·Q)' · v`, the direction R's uppass uses (`v %*% expokit_dgpadm_Qmat2(...)`).

With `exact = true` the product accumulates in the same order as netlib
`dgemv`'s `'T'` branch, so it is bit-identical to R.
"""
function apply_transition_transpose(Q::AbstractMatrix, t::Real, v::AbstractVector;
                                    exact::Bool = true)
    exact || return transition_matrix(Q, t; exact = false)' * v
    return _ref_gemvT!(zeros(Float64, size(Q, 2)), _dense_transition(Q, t), v)
end
