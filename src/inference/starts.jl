# Likelihood-screened starting values for non-+J anagenetic fits.
#
# This file is intentionally independent of optimize.jl so the strategy can be
# tested (and adopted incrementally) without changing the optimiser.

"""
    screen_start(objective, model::Model) -> (start::Vector{Float64}, nfevals::Int)

Choose a starting vector for a two-parameter, non-`+J` `DEC`, `DIVALIKE`, or
`BAYAREALIKE` fit by comparing the model's own initial values with two nearby,
bound-respecting alternatives: tenfold lower `d`, and tenfold higher `d` and
`e`.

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

    lo = lower_bounds(model)
    hi = upper_bounds(model)
    start = clamp.(start, lo, hi)
    candidates = [start]
    for scale in (0.1, 10.0)
        x = copy(start)
        x[1] = clamp(start[1] * scale, lo[1], hi[1])
        scale == 10.0 && (x[2] = clamp(start[2] * scale, lo[2], hi[2]))
        x in candidates && continue
        push!(candidates, x)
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
    return best, nfevals
end

function _screen_start_supported(model::Model)
    model_name(model) in ("DEC", "DIVALIKE", "BAYAREALIKE") || return false
    free_names(model) == ["d", "e"] || return false
    lo, hi = lower_bounds(model), upper_bounds(model)
    return all(isfinite, lo) && all(isfinite, hi) &&
           all(x -> x > 0, lo) && all(lo .< hi)
end
