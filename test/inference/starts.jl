using BioGeoBEARS, Test, Random
using BioGeoBEARS: screen_start

@testset "Likelihood-screened starts" begin
    @testset "Eligibility and model preservation" begin
        for spec in (:BAYAREALIKEJ, :DIVALIKEJ, :DECJ)
            m = Model(spec)
            before = deepcopy(m)
            calls = Ref(0)
            x, n = screen_start((x, _) -> (calls[] += 1; 0.0), m)
            @test x == init_params(m)
            @test n == 0
            @test calls[] == 0
            snapshot(m) = [(p.name, p.kind, p.init, p.lower, p.upper, p.est, p.desc)
                           for p in m.params]
            @test snapshot(m) == snapshot(before) && m.label == before.label
        end

        # Extra free parameters and non-logarithmic bounds are not supported.
        for modify in (
            m -> set_param!(m, "a"; kind = "free", init = 0.01, est = 0.01),
            m -> set_param!(m, "d"; lower = -1.0),
            m -> set_param!(m, "e"; upper = Inf),
        )
            m = Model(:BAYAREALIKE)
            modify(m)
            x, n = screen_start((_, _) -> error("must not evaluate"), m)
            @test x == init_params(m) && n == 0
        end

        m = Model(:BAYAREALIKE)
        before = deepcopy(m)
        set_free_values!(m, [0.3, 0.4])
        x, n = screen_start((x, work) -> begin
            # Receiving the mutable work model is intentional: the optimiser
            # reuses it, and screening must do the same.
            work["d"] = x[1]
            work["e"] = x[2]
            0.0
        end, m)
        @test x == [0.01, 0.01]       # all ties retain the default
        @test n == 3
        @test m["d"] == 0.3 && m["e"] == 0.4
        @test m.params[1].init == before.params[1].init
        @test m.params[2].init == before.params[2].init
    end

    @testset "Candidates, bounds, and selection" begin
        m = Model(:BAYAREALIKE)
        seen = Vector{Float64}[]
        x, n = screen_start((x, _) -> (push!(seen, copy(x)); 0.0), m)
        @test seen == [[0.01, 0.01], [0.001, 0.01], [0.1, 0.1]]
        @test x == [0.01, 0.01] && n == 3

        # DEC and DIVALIKE receive the same scale-independent screen, not a
        # model-name-specific hard-coded parameter vector.
        for spec in (:DEC, :DIVALIKE)
            m = Model(spec)
            seen = Vector{Float64}[]
            x, n = screen_start((x, _) -> (push!(seen, copy(x)); 0.0), m)
            @test seen == [[0.01, 0.01], [0.001, 0.01], [0.1, 0.1]]
            @test x == [0.01, 0.01] && n == 3
        end

        # Choose the high-d/e seed for a valley in the opposite direction.
        m = Model(:BAYAREALIKE)
        x, n = screen_start((x, _) -> -((x[1] - 0.1)^2 + (x[2] - 0.1)^2), m)
        @test x ≈ [0.1, 0.1] && n == 3

        # Choose the low-d seed, without changing fixed parameters.
        x, n = screen_start((x, _) -> -((x[1] - 0.001)^2 + (x[2] - 0.01)^2), m)
        @test x ≈ [0.001, 0.01] && n == 3
        @test m["s"] == 0.0 && m["v"] == 0.0 && m["j"] == 0.0

        # Respect custom initial values and bounds, including collapsed seeds.
        set_param!(m, "d"; init = 0.002, est = 0.002, lower = 0.0001, upper = 0.003)
        set_param!(m, "e"; init = 0.02, est = 0.02, lower = 0.001, upper = 0.03)
        seen = Vector{Float64}[]
        x, n = screen_start((x, _) -> (push!(seen, copy(x)); 0.0), m)
        @test seen == [[0.002, 0.02], [0.0002, 0.02], [0.003, 0.03]]
        @test all(lo <= x <= hi for (lo, x, hi) in zip([0.0001, 0.001], x, [0.003, 0.03]))
        @test n == 3
    end

    @testset "Invalid objectives" begin
        m = Model(:BAYAREALIKE)
        x, n = screen_start((_, _) -> NaN, m)
        @test x == [0.01, 0.01] && n == 3
        x, n = screen_start((x, _) -> x[1] == 0.001 ? error("bad") : 0.0, m)
        @test x == [0.01, 0.01] && n == 3
        x, n = screen_start((x, _) -> x[1] == 0.001 ? 2.0 : 1.0, m)
        @test x == [0.001, 0.01] && n == 3
    end

    @testset "Screened seed refined by BOBYQA" begin
        # Screening only chooses a seed; the local optimiser must still reach
        # the maximum rather than returning the screening likelihood.
        m = Model(:BAYAREALIKE)
        set_param!(m, "d"; lower = 0.0001, upper = 1.0)
        set_param!(m, "e"; lower = 0.0001, upper = 1.0)
        objective = (x, _) -> max(2.0 - (x[1] - 0.1)^2 - (x[2] - 0.1)^2,
                                  1.82 - 20 * ((x[1] - 0.001)^2 + (x[2] - 0.01)^2))
        screened, n = screen_start(objective, m)
        @test screened == [0.1, 0.1] && n == 3
        started = deepcopy(m)
        set_param!(started, "d"; init = screened[1], est = screened[1])
        set_param!(started, "e"; init = screened[2], est = screened[2])
        fit = BioGeoBEARS._fit_model(objective, nothing, started, 10;
            algorithms = (:LN_BOBYQA,), maxeval = 100, ftol_rel = 1e-12,
            xtol_rel = 0.0, nstarts = 1, rng = Random.Xoshiro(1), global_maxeval = 0)
        @test fit.loglik ≈ 2.0 atol = 1e-7
        @test fit.model["d"] ≈ 0.1 atol = 1e-4
        @test fit.model["e"] ≈ 0.1 atol = 1e-4
    end
end

# Opt-in real-data regression. These are the benchmark inputs, not synthetic
# fixtures. From the repository root:
#   julia --project=. -e 'ENV["BGB_REAL_DATA_TESTS"]="1"; include("test/inference/starts.jl")'
if get(ENV, "BGB_REAL_DATA_TESTS", "0") == "1"
    @testset "Cyrtandra128 and Psychotria non-+J starts" begin
        root = dirname(dirname(@__DIR__))
        data_root = isdir(joinpath(root, "validation", "data")) ?
            joinpath(root, "validation", "data") : joinpath(root, "validation", "test", "data")
        function real_inputs(name, stratified)
            if name == "cyrtandra128"
                tr = read_tree(joinpath(data_root, "cyrtandra", "Cyrtandra.newick"))
                tips = read_lagrange_phylip(joinpath(data_root, "cyrtandra", "Cyrtandra_geog.data"))
                ss = StateSpace(tips.areanames)
            else
                tr = read_tree(joinpath(data_root, "Psychotria_5.2.newick"))
                tips = read_lagrange_phylip(joinpath(data_root, "Psychotria_geog.data"))
                ss = StateSpace(tips.areanames; max_range_size = 4)
            end
            tc = tip_condlikes(tr, tips)
            strat = stratified ?
                Stratification(read_times(joinpath(data_root, "psychotria_m0strat", "timeperiods.txt"))) : nothing
            return tr, ss, tc, strat
        end
        function real_fit(inputs, m)
            tr, ss, tc, strat = inputs
            options = (algorithms = (:LN_BOBYQA,), maxeval = 500,
                       ftol_rel = 1e-8, xtol_rel = 1e-5)
            return strat === nothing ? fit_model(tr, ss, tc, m; options...) :
                fit_model(tr, ss, tc, m, strat; options...)
        end
        for (name, stratified) in (("cyrtandra128", false), ("psychotria", false),
                                   ("psychotria", true)), spec in (:DEC, :DIVALIKE, :BAYAREALIKE)
            inputs = real_inputs(name, stratified)
            baseline = real_fit(inputs, Model(spec))
            m = Model(spec)
            tr, ss, tc, strat = inputs
            # Screening calls the public likelihoods through a disposable work
            # model. fit_model itself still uses its cached objective.
            objective = (x, work) -> begin
                set_free_values!(work, x)
                strat === nothing ? loglikelihood(tr, ss, work, tc) :
                    stratified_loglikelihood(tr, ss, tc, work, strat)
            end
            x, nscreen = screen_start(objective, m)
            expected = if name == "cyrtandra128"
                [0.001, 0.01]
            elseif spec == :DEC
                [0.01, 0.01]
            else
                [0.1, 0.1]
            end
            @test x ≈ expected
            set_param!(m, "d"; init = x[1], est = x[1])
            set_param!(m, "e"; init = x[2], est = x[2])
            improved = real_fit(inputs, m)
            @test nscreen == 3
            @test improved.loglik >= baseline.loglik - 1e-6
            @test m["d"] == x[1] && m["e"] == x[2]
            if name == "cyrtandra128"
                # fit_model already applies its default screen; the explicit
                # screen above chooses/validates the same seed and is counted
                # separately here. Public-fit evaluation counts should match.
                @test improved.nfevals <= baseline.nfevals
            end
            if spec == :BAYAREALIKE
                # The 61-evaluation Cyrtandra target, including screening.
                @test improved.nfevals + nscreen <= (name == "cyrtandra128" ? 45 : 55)
            end
        end
    end
end
