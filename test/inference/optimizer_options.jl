using BioGeoBEARS, Test, Random

@testset "Optimizer coordinate and start options" begin
    @testset "Physical coordinates and mixed bounds" begin
        m = Model(:DEC)
        set_param!(m, "e"; lower = 0.0)
        seen = Vector{Float64}[]
        objective = (x, _) -> begin
            push!(seen, copy(x))
            -((x[1] - 0.1)^2 + x[2]^2)
        end
        fit = BioGeoBEARS._fit_model(objective, nothing, m, 10;
            algorithms = (:LN_BOBYQA,), maxeval = 100, ftol_rel = 1e-12,
            xtol_rel = 0.0, nstarts = 1, rng = Xoshiro(1), global_maxeval = 0)
        @test fit.loglik ≈ 0.0 atol = 1e-12
        @test fit.model["d"] ≈ 0.1 rtol = 1e-4
        @test fit.model["e"] ≈ 0.0 atol = 1e-8
        @test all(x -> 0 <= x[2] <= 5 - 1e-12 && 1e-12 <= x[1] <= 5 - 1e-12, seen)

        narrow = Model(:DEC)
        set_param!(narrow, "e"; kind = "fixed")
        set_param!(narrow, "d"; lower = 1e-8, upper = 1e-2, init = 1e-6, est = 1e-6)
        fit = BioGeoBEARS._fit_model((x, _) -> -abs2(x[1] - 1e-4), nothing, narrow, 10;
            algorithms = (:LN_BOBYQA,), maxeval = 100, ftol_rel = 1e-12,
            xtol_rel = 0.0, nstarts = 1, rng = Xoshiro(3), global_maxeval = 0)
        @test fit.model["d"] ≈ 1e-4 rtol = 1e-6
    end

    @testset "Warm starts accept fits/vectors and enforce bounds" begin
        m = Model(:DEC)
        set_param!(m, "e"; kind = "fixed")
        set_param!(m, "d"; init = 0.01, est = 0.01, lower = 0.001, upper = 1.0)
        seen = Vector{Float64}[]
        objective = (x, _) -> (push!(seen, copy(x)); -abs2(x[1] - 0.2))
        fit = BioGeoBEARS._fit_model(objective, nothing, m, 10;
            algorithms = (:LN_BOBYQA,), maxeval = 1, ftol_rel = 1e-10,
            xtol_rel = 0.0, nstarts = 1, rng = Xoshiro(2), global_maxeval = 0,
            warm_start = [0.2])
        @test seen[1] ≈ [0.2]
        @test fit.model["d"] ≈ 0.2 atol = 1e-12
        @test fit.nfevals == 1

        empty!(seen)
        previous = BGBFit(m, -1.0, 10)
        fit = BioGeoBEARS._fit_model(objective, nothing, m, 10;
            algorithms = (:LN_BOBYQA,), maxeval = 1, ftol_rel = 1e-10,
            xtol_rel = 0.0, nstarts = 1, rng = Xoshiro(2), global_maxeval = 0,
            warm_start = previous)
        @test seen[1] ≈ [0.01]

        fit = BioGeoBEARS._fit_model(objective, nothing, m, 10;
            algorithms = (:LN_BOBYQA,), maxeval = 1, ftol_rel = 1e-10,
            xtol_rel = 0.0, nstarts = 1, rng = Xoshiro(2), global_maxeval = 0,
            warm_start = [-10.0])
        @test seen[end] ≈ [0.001]
        @test_throws ArgumentError BioGeoBEARS._fit_model(objective, nothing, m, 10;
            algorithms = (:LN_BOBYQA,), maxeval = 1, ftol_rel = 1e-10,
            xtol_rel = 0.0, nstarts = 1, rng = Xoshiro(2), global_maxeval = 0,
            warm_start = [0.1, 0.2])
        @test_throws ArgumentError BioGeoBEARS._fit_model(objective, nothing, m, 10;
            algorithms = (:LN_BOBYQA,), maxeval = 1, ftol_rel = 1e-10,
            xtol_rel = 0.0, nstarts = 1, rng = Xoshiro(2), global_maxeval = 0,
            warm_start = [NaN])
    end

    @testset "All-model screening probes the full +J range" begin
        m = Model(:DECJ)
        seen = Vector{Float64}[]
        objective = (x, _) -> begin
            push!(seen, copy(x))
            -((log(x[1] / 0.001))^2 + (log(x[2] / 0.01))^2 +
              (log(x[3] / 0.01))^2)
        end
        x, ll, n = BioGeoBEARS._screen_start(objective, m, init_params(m); with_ll = true)
        @test n == 12
        @test length(seen) == n
        @test x[1] ≈ 0.001
        @test x[2] ≈ 0.01
        @test x[3] ≈ 0.01 rtol = 0.2
        @test isfinite(ll) && ll <= 0
        @test all(v -> all(lo <= v[i] <= hi for (i, (lo, hi)) in
                   enumerate(zip(lower_bounds(m), upper_bounds(m)))), seen)
        @test params_table(m) == params_table(Model(:DECJ))

        calls = Ref(0)
        fit = BioGeoBEARS._fit_model((x, _) -> (calls[] += 1; 0.0), nothing, m, 10;
            algorithms = (:LN_BOBYQA,), maxeval = 1, ftol_rel = 1e-10,
            xtol_rel = 0.0, nstarts = 1, rng = Xoshiro(4), global_maxeval = 0,
            screen_starts = true)
        @test calls[] == 13
        @test fit.nfevals == 13
    end

    @testset "Screened starts refine the best candidate first" begin
        m = Model(:DEC)
        rng_a = Xoshiro(123)
        starts = BioGeoBEARS._start_values(m, 3, rng_a)
        target = starts[2]
        seen = Vector{Float64}[]
        objective = (x, _) -> begin
            push!(seen, copy(x))
            return -sum(abs2, x .- target)
        end
        fit = BioGeoBEARS._fit_model(objective, nothing, m, 10;
            algorithms = (:LN_BOBYQA,), maxeval = 40, ftol_rel = 1e-10,
            xtol_rel = 0.0, nstarts = 3, rng = Xoshiro(123), global_maxeval = 0,
            screen_starts = true, early_stop_tolerance = 1e-6)
        @test fit.loglik ≈ 0.0 atol = 1e-10
        # Three candidates per start are screened before the first local call,
        # and the best screened candidate is refined first.
        @test seen[10] ≈ target
        @test fit.model["d"] ≈ target[1] atol = 1e-6
        @test fit.model["e"] ≈ target[2] atol = 1e-6
    end

    @testset "Early stopping is deterministic and saves evaluations" begin
        m = Model(:DEC)
        target = [0.1, 0.1]
        calls = Threads.Atomic{Int}(0)
        objective = (x, _) -> begin
            Threads.atomic_add!(calls, 1)
            return -sum(abs2, x .- target)
        end
        factory = () -> objective
        common = (algorithms = (:LN_BOBYQA,), maxeval = 40, ftol_rel = 1e-10,
                  xtol_rel = 0.0, nstarts = 4, rng = Xoshiro(44),
                  global_maxeval = 0, warm_start = target, screen_starts = true)
        full = BioGeoBEARS._fit_model_from_factory(factory, nothing, m, 10; common...)
        full_calls = calls[]
        calls[] = 0
        early = BioGeoBEARS._fit_model_from_factory(factory, nothing, m, 10;
            common..., early_stop_tolerance = 0.01)
        early_calls = calls[]
        @test early_calls < full_calls
        @test early.loglik ≈ full.loglik atol = 1e-8
        @test early.model["d"] ≈ 0.1 atol = 1e-5

        calls[] = 0
        parallel = BioGeoBEARS._fit_model_from_factory(factory, nothing, m, 10;
            common..., early_stop_tolerance = 0.01, parallel = true)
        @test parallel.loglik == early.loglik
        @test parallel.nfevals == early.nfevals
        @test params_table(parallel.model) == params_table(early.model)
        @test calls[] == early_calls
        @test_throws ArgumentError BioGeoBEARS._fit_model_from_factory(factory, nothing, m, 10;
            common..., early_stop_tolerance = -1.0)
        @test_throws ArgumentError BioGeoBEARS._fit_model_from_factory(factory, nothing, m, 10;
            common..., early_stop_tolerance = NaN)
    end
end
