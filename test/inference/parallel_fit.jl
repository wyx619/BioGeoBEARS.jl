using BioGeoBEARS, Test, Random, StableRNGs

include(joinpath(@__DIR__, "..", "synthetic_inputs.jl"))

function test_same_fit(serial, parallel; atol = 1e-9)
    @test parallel isa BGBFit
    @test parallel.loglik ≈ serial.loglik atol = atol
    @test parallel.numparams == serial.numparams
    @test parallel.ntips == serial.ntips
    @test parallel.converged == serial.converged
    @test parallel.algorithm == serial.algorithm
    @test parallel.nfevals == serial.nfevals
    @test parallel.message == serial.message
    @test params_table(parallel.model) == params_table(serial.model)
    return nothing
end

@testset "Parallel multi-start fitting" begin
    tr = synthetic_tree()
    tips = synthetic_tips()
    ss = StateSpace(tips.areanames; max_range_size = 2)
    strat = synthetic_stratification()
    options = (algorithms = (:LN_BOBYQA, :LN_NELDERMEAD), maxeval = 80,
               ftol_rel = 1e-10, xtol_rel = 0.0, nstarts = 4)

    @testset "Non-stratified matches serial nstarts" begin
        model = Model(:DEC)
        original = params_table(model)
        serial_rng = StableRNG(912)
        parallel_rng = StableRNG(912)
        serial = fit_model(tr, ss, tips, model; options..., rng = serial_rng)
        parallel = fit_model_parallel(tr, ss, tips, model; options..., rng = parallel_rng)
        test_same_fit(serial, parallel)
        @test params_table(model) == original
        # Both APIs draw exactly the same starts and advance the RNG equally.
        @test rand(serial_rng, 10) == rand(parallel_rng, 10)
    end

    @testset "Stratified matches serial nstarts" begin
        serial_rng = StableRNG(413)
        parallel_rng = StableRNG(413)
        serial = fit_model(tr, ss, tips, Model(:DEC), strat;
                           options..., rng = serial_rng, calc_ancprobs = true)
        parallel = fit_model_parallel(tr, ss, tips, Model(:DEC), strat;
                                      options..., rng = parallel_rng, calc_ancprobs = true)
        test_same_fit(serial, parallel)
        @test size(ancprobs(parallel).branch_top) == (nnodes(tr), nstates(ss))
        @test ancprobs(parallel).downpass.loglik ≈ parallel.loglik atol = 1e-9
    end

    @testset "TipRanges and default-model convenience forms" begin
        serial = fit_model(tr, ss, tips; nstarts = 2, rng = StableRNG(8), maxeval = 40,
                           algorithms = (:LN_BOBYQA,))
        parallel = fit_model_parallel(tr, ss, tips; nstarts = 2, rng = StableRNG(8),
                                      maxeval = 40, algorithms = (:LN_BOBYQA,))
        test_same_fit(serial, parallel)
    end

    @testset "Single start and global refinement match serial" begin
        single_options = (algorithms = (:LN_BOBYQA,), maxeval = 60)
        serial = fit_model(tr, ss, tips, Model(:DEC); single_options..., rng = StableRNG(21))
        parallel = fit_model_parallel(tr, ss, tips, Model(:DEC); single_options..., rng = StableRNG(21))
        test_same_fit(serial, parallel)

        global_options = (algorithms = (:LN_BOBYQA,), maxeval = 60, nstarts = 2,
                          global_maxeval = 50)
        serial = fit_model(tr, ss, tips, Model(:DEC); global_options..., rng = StableRNG(22))
        parallel = fit_model_parallel(tr, ss, tips, Model(:DEC); global_options..., rng = StableRNG(22))
        test_same_fit(serial, parallel)
    end

    @testset "Warm-start, screening, and early-stop options match serial" begin
        for spec in (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ),
            stratified in (false, true)
            @testset "$spec stratified=$stratified" begin
                model = Model(spec)
                previous = BGBFit(model, -1.0, ntips(tr))
                options = (algorithms = (:LN_BOBYQA,), maxeval = 50, nstarts = 2,
                           warm_start = previous, early_stop_tolerance = 0.5)
                serial = stratified ?
                    fit_model(tr, ss, tips, model, strat; options..., rng = StableRNG(71)) :
                    fit_model(tr, ss, tips, model; options..., rng = StableRNG(71))
                parallel = stratified ?
                    fit_model_parallel(tr, ss, tips, model, strat; options..., rng = StableRNG(71)) :
                    fit_model_parallel(tr, ss, tips, model; options..., rng = StableRNG(71))
                test_same_fit(serial, parallel)
                @test all(lo <= v <= hi for (v, lo, hi) in
                          zip(free_values(serial.model), lower_bounds(model), upper_bounds(model)))
            end
        end

        # Global exploration stays in physical coordinates while local
        # refinement uses the default normalized log coordinates.
        options = (algorithms = (:LN_BOBYQA,), maxeval = 30, nstarts = 2,
                   global_maxeval = 20)
        serial = fit_model(tr, ss, tips, Model(:DECJ); options..., rng = StableRNG(72))
        parallel = fit_model_parallel(tr, ss, tips, Model(:DECJ); options..., rng = StableRNG(72))
        test_same_fit(serial, parallel)
    end

    @testset "Sparse non-stratified workspace matches serial" begin
        sparse_ss = StateSpace(tips.areanames; max_range_size = 4)
        sparse_options = (algorithms = (:LN_BOBYQA,), maxeval = 30, nstarts = 2)
        serial = fit_model(tr, sparse_ss, tips, Model(:DEC); sparse_options..., rng = StableRNG(31))
        parallel = fit_model_parallel(tr, sparse_ss, tips, Model(:DEC); sparse_options..., rng = StableRNG(31))
        test_same_fit(serial, parallel)
    end

    @testset "Validation is shared with serial fitting" begin
        @test_throws ArgumentError fit_model_parallel(tr, ss, tips, Model(:DEC);
                                                      nstarts = 0)
        @test_throws ArgumentError fit_model_parallel(tr, ss, tips, Model(:DEC);
                                                      maxeval = 0)
        @test_throws ArgumentError fit_model_parallel(tr, ss, tips, Model(:DEC);
                                                      algorithms = ())
        fixed = Model(:DEC)
        set_param!(fixed, "d"; kind = "fixed")
        set_param!(fixed, "e"; kind = "fixed")
        @test_throws ArgumentError fit_model_parallel(tr, ss, tips, fixed)
    end

    @testset "Each start receives a private objective workspace" begin
        model = Model(:DEC)
        set_param!(model, "e"; kind = "fixed")
        set_param!(model, "d"; kind = "free", init = 0.2, est = 0.2,
                   lower = 0.001, upper = 5.0)
        mutex = ReentrantLock()
        workspace_ids = UInt[]
        work_ids = UInt[]
        workspace_keepalive = Any[]
        overlapped = Threads.Atomic{Bool}(false)

        function record_ids(workspace_id, work_id)
            lock(mutex)
            try
                push!(workspace_ids, workspace_id)
                push!(work_ids, work_id)
            finally
                unlock(mutex)
            end
        end

        objective_factory = () -> begin
            workspace = Ref(0.0)
            workspace_id = objectid(workspace)
            lock(mutex)
            try
                push!(workspace_keepalive, workspace)
            finally
                unlock(mutex)
            end
            active = Threads.Atomic{Int}(0)
            return function (x, work)
                record_ids(workspace_id, objectid(work))
                if Threads.atomic_add!(active, 1) != 0
                    overlapped[] = true
                end
                yield()
                workspace[] += 1.0
                result = -(x[1] - 0.2)^2 + workspace[] * eps(Float64)
                Threads.atomic_sub!(active, 1)
                return result
            end
        end

        fit = BioGeoBEARS._fit_model_from_factory(
            objective_factory, nothing, model, ntips(tr);
            algorithms = (:LN_BOBYQA,), maxeval = 30, ftol_rel = 1e-10,
            xtol_rel = 0.0, nstarts = 4, rng = Xoshiro(77),
            global_maxeval = 0, boundary_start = false, parallel = true)
        @test isfinite(fit.loglik)
        @test length(unique(workspace_ids)) == 4
        @test length(unique(work_ids)) == 4
        @test !overlapped[]
    end
end
