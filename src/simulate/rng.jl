using Random

_seed_rng(seed::Integer) = Random.Xoshiro(seed)
_runif(rng::AbstractRNG) = rand(rng)
_runif(rng::AbstractRNG, n::Integer) = rand(rng, n)
_rexp(rng::AbstractRNG, rate::Real) = randexp(rng) / rate

function _normalise_sample_probs!(p, k, replace)
    total = 0.0
    npos = 0
    for x in p
        isfinite(x) || throw(ArgumentError("NA/Inf in probability vector"))
        x < 0 && throw(ArgumentError("negative probability"))
        if x > 0
            npos += 1
            total += x
        end
    end
    npos > 0 || throw(ArgumentError("no positive probabilities"))
    (!replace && k > npos) && throw(ArgumentError("too few positive probabilities"))
    p ./= total
    return p
end

function _sample_prob(rng::AbstractRNG, prob::AbstractVector{<:Real}; replace::Bool = true)
    return _sample_prob(rng, prob, 1; replace = replace)[1]
end

function _sample_prob(rng::AbstractRNG, prob::AbstractVector{<:Real}, k::Integer;
                      replace::Bool = true)
    p = Float64.(prob)
    _normalise_sample_probs!(p, k, replace)
    out = Vector{Int}(undef, k)
    if replace
        for i in 1:k
            u = rand(rng)
            cumulative = 0.0
            selected = length(p)
            for j in eachindex(p)
                cumulative += p[j]
                if u <= cumulative
                    selected = j
                    break
                end
            end
            out[i] = selected
        end
    else
        for i in 1:k
            u = rand(rng)
            cumulative = 0.0
            selected = 0
            for j in eachindex(p)
                cumulative += p[j]
                if u <= cumulative
                    selected = j
                    break
                end
            end
            selected == 0 && (selected = findlast(>(0), p))
            out[i] = selected
            p[selected] = 0.0
        end
    end
    return out
end

function _sample_int(rng::AbstractRNG, n::Integer, k::Integer; replace::Bool = true)
    replace && return rand(rng, 1:n, k)
    k <= n || throw(ArgumentError("sample size exceeds population"))
    return randperm(rng, n)[1:k]
end
