# Likelihood-screened starting values for non-+J anagenetic fits.
#
# This file is intentionally independent of optimize.jl so the strategy can be
# tested (and adopted incrementally) without changing the optimiser.

"""
    screen_start(objective, model::Model) -> (start::Vector{Float64}, nfevals::Int)

Choose a starting vector for a two-parameter, non-`+J` `DEC`, `DIVALIKE`, or
`BAYAREALIKE` fit by comparing the model's own initial values with two nearby,
bound-respecting alternatives: tenfold lower `d`, and tenfold higher `d` and
`e`. This public helper deliberately retains its original three-candidate
behavior; the optimiser also uses internal screening for single-start DEC+J
fits and whenever early stopping requires screened start likelihoods.

The alternatives span the narrow-valley/extinction trade-off which makes the
usual `d = e = 0.01` start slow for `BAYAREALIKE`. Screening uses the same
objective and work buffer as local optimisation; its evaluations are returned
separately so callers can include them in `BGBFit.nfevals`. Ties and invalid
candidates retain the earlier start, with the model's own start preferred.

Other models, additional free parameters, non-positive bounds, and non-finite
bounds return `init_params(model)` without evaluating the objective. No model
metadata or current estimates are modified.

The objective has the same `(x, work)` calling convention as the optimiser.
"""
function screen_start(objective, model::Model)
    start = init_params(model)
    _screen_start_supported(model) || return start, 0
    return _screen_start(objective, model, start)
end

# Internal, model-agnostic screening. Each scalable positive coordinate gets
# nearby geometric alternatives. Non-positive or unbounded coordinates remain
# fixed in that candidate, so mixed-bound models can still be screened safely.
function _screen_start(objective, model::Model, start::AbstractVector; with_ll = false)
    lo = lower_bounds(model)
    hi = upper_bounds(model)
    start = clamp.(collect(Float64, start), lo, hi)
    candidates = [start]
    names = free_names(model)

    scalable(name) = begin
        i = findfirst(==(name), names)
        i !== nothing && isfinite(lo[i]) && isfinite(hi[i]) &&
            lo[i] > 0 && lo[i] < hi[i]
    end
    add_candidate!(x) = x in candidates || push!(candidates, x)

    if scalable("d")
        x = copy(start)
        # Use the actual free-parameter indices, not the model table indices.
        di = findfirst(==("d"), names)
        x[di] = clamp(start[di] * 0.1, lo[di], hi[di])
        add_candidate!(x)
    end
    if scalable("d") && scalable("e")
        x = copy(start)
        di, ei = findfirst(==("d"), names), findfirst(==("e"), names)
        x[di] = clamp(start[di] * 10, lo[di], hi[di])
        x[ei] = clamp(start[ei] * 10, lo[ei], hi[ei])
        add_candidate!(x)
    end
    # +J needs a broad logarithmic probe: local tenfold moves from the tiny
    # default j can miss the entire useful basin. Other extra parameters get
    # independent nearby geometric probes.
    for name in names
        (name in ("d", "e") || !scalable(name)) && continue
        i = findfirst(==(name), names)
        scales = name == "j" ?
            10 .^ range(log10(lo[i]), log10(hi[i]); length = 9) : (0.1, 10.0)
        for scale in scales
            x = copy(start)
            value = name == "j" ? scale : start[i] * scale
            x[i] = clamp(value, lo[i], hi[i])
            add_candidate!(x)
        end
    end

    best = start
    best_ll = -Inf
    nfevals = 0
    work = deepcopy(model)
    for x in candidates
        nfevals += 1
        ll = try
            objective(x, work)
        catch
            -Inf
        end
        # Strict improvement keeps the default on ties, including -Inf.
        if isfinite(ll) && ll > best_ll
            best, best_ll = x, ll
        end
    end
    return with_ll ? (best, best_ll, nfevals) : (best, nfevals)
end

function _screen_start_supported(model::Model)
    model_name(model) in ("DEC", "DIVALIKE", "BAYAREALIKE") || return false
    free_names(model) == ["d", "e"] || return false
    lo, hi = lower_bounds(model), upper_bounds(model)
    return all(isfinite, lo) && all(isfinite, hi) &&
           all(x -> x > 0, lo) && all(lo .< hi)
end
