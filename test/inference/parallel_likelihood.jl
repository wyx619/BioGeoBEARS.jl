using BioGeoBEARS, LinearAlgebra, Random, StableRNGs, Test

# A balanced tree large enough to pass the parallel likelihood's small-tree
# threshold, with hook branches on both sides of the root frontier.
function parallel_likelihood_tree(; ntip = 64, long_branches = false, root_split = ntip ÷ 2)
    function build(labels, depth)
        length(labels) == 1 && return labels[1]
        mid = depth == 0 ? root_split : length(labels) ÷ 2
        edge_length = long_branches ? 1e6 :
                      (depth == 0 || depth == 3 ? 1e-8 : 0.2 + depth / 10)
        return "($(build(labels[1:mid], depth + 1)):$edge_length," *
               "$(build(labels[mid + 1:end], depth + 1)):$edge_length)"
    end
    return read_tree(build(string.("T", 1:ntip), 0) * ";")
end

function parallel_likelihood_inputs(tr; nareas = 3, include_null_range = false)
    ss = StateSpace(string.(1:nareas); include_null_range)
    rng = Xoshiro(903)
    tc = zeros(Float64, ntips(tr), nstates(ss))
    for i in 1:ntips(tr), j in 1:2
        tc[i, rand(rng, 1:nstates(ss))] += 1.0
    end
    tc ./= sum(tc; dims = 2)
    return ss, tc
end

@testset "Disjoint subtree likelihood partitions" begin
    B = BioGeoBEARS
    for tr in (parallel_likelihood_tree(), parallel_likelihood_tree(; ntip = 80)),
        requested in (1, 2, 4)
        ss, tc = parallel_likelihood_inputs(tr)
        topology = B._fit_topology(tr)
        frontier, jobs, remaining = B._parallel_frontier(tr, topology, requested)
        internals = filter(n -> !is_tip(tr, n), 1:nnodes(tr))
        if requested == 1
            @test isempty(jobs)
            @test remaining.ancestors == topology.ancestors
            continue
        end
        @test length(frontier) == length(jobs) == requested
        @test length(remaining.ancestors) + sum(length(job.ancestors) for job in jobs) ==
              length(internals)
        @test sort!(vcat(remaining.ancestors, (job.ancestors for job in jobs)...)) ==
              sort!(collect(internals))
        @test root_node(tr) in remaining.ancestors
        for (i, job) in enumerate(jobs)
            @test !isempty(job.ancestors)
            @test job.ancestors[end] == frontier[i]
            @test job.ancestors == filter(n -> n in job.ancestors, topology.ancestors)
        end
    end

    # Small trees and one requested worker use the complete serial workspace.
    small = read_tree("((A:0.1,B:0):0.2,C:0.3);")
    ss, tc = parallel_likelihood_inputs(small)
    for requested in (0, 1, 2, 4)
        buffers = B._parallel_fit_workspace(small, ss, tc, Model(:DEC), requested)
        @test isempty(buffers.jobs)
        @test buffers.topology.ancestors == B._fit_topology(small).ancestors
    end
    @test_throws ArgumentError B._parallel_likelihood_threads(-1)
    @test_throws ArgumentError B._parallel_likelihood_threads(1.5)
    if Threads.nthreads() > 1
        tr = parallel_likelihood_tree()
        ss, tc = parallel_likelihood_inputs(tr)
        model = Model(:DEC)
        expected = B._nonstratified_fit_objective(tr, ss, tc, model, -1e50)(
            init_params(model), deepcopy(model))
        got = B._nonstratified_fit_objective(tr, ss, tc, model, -1e50;
                                             parallel_likelihood = true)(
            init_params(model), deepcopy(model))
        @test got == expected
    end
end

@testset "Uneven trees share multiple subtrees per worker" begin
    B = BioGeoBEARS
    tr = parallel_likelihood_tree(; ntip = 256, root_split = 224)
    ss, tc = parallel_likelihood_inputs(tr; nareas = 8, include_null_range = true)
    m = Model(:DECJ)
    buffers = B._parallel_fit_workspace(tr, ss, tc, m, 4)
    _, original, _ = B._parallel_frontier(tr, buffers.topology, 4)
    @test length(buffers.frontier) > 4
    @test length(buffers.scratch) == length(buffers.jobs) == 4
    @test maximum(job -> length(job.ancestors), buffers.jobs) <
          maximum(job -> length(job.ancestors), original)
    covered = vcat(buffers.remaining.ancestors, (job.ancestors for job in buffers.jobs)...)
    @test sort(covered) == sort(buffers.topology.ancestors)
    serial = B._nonstratified_fit_objective(tr, ss, tc, m, -1e50)
    parallel = B._nonstratified_fit_objective(tr, ss, tc, m, -1e50; parallel_likelihood = 4)
    for x in ([0.02, 0.01, 0.2], [0.01, 0.03, 0.0], [0.02, 0.01, 0.2])
        ll = serial(x, deepcopy(m))
        @test isfinite(ll) && ll > -1e50
        @test parallel(x, deepcopy(m)) == ll
    end
end

@testset "Parallel likelihood numerical equivalence" begin
    B = BioGeoBEARS
    for include_null in (false, true), workers in (1, 2, 4)
        tr = parallel_likelihood_tree()
        ss, tc = parallel_likelihood_inputs(tr; include_null_range = include_null)
        for spec in (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
            @testset "$spec null=$include_null workers=$workers" begin
                model = Model(spec)
                is_free(model, "j") && (model["j"] = 0.07)
                work = deepcopy(model)
                serial = B._nonstratified_fit_objective(tr, ss, tc, model, -1e50)
                parallel = B._nonstratified_fit_objective(tr, ss, tc, model, -1e50;
                                                          parallel_likelihood = workers)
                for scale in (1.0, 0.01, 1.0)
                    x = scale .* init_params(model)
                    expected = serial(x, deepcopy(work))
                    got = parallel(x, deepcopy(work))
                    @test got == expected
                    @test got isa Float64
                    @test isfinite(got)
                end
            end
        end
    end
end

@testset "Parallel fitting matches serial fits for all six models" begin
    B = BioGeoBEARS
    tr = parallel_likelihood_tree()
    ss, tc = parallel_likelihood_inputs(tr)
    options = (algorithms = (:LN_BOBYQA,), maxeval = 45, ftol_rel = 1e-11,
               xtol_rel = 0.0, nstarts = 1, global_maxeval = 0)
    for spec in (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ),
        workers in (1, 2, 4)
        @testset "$spec workers=$workers" begin
            model = Model(spec)
            serial_objective = B._nonstratified_fit_objective(tr, ss, tc, model, -1e50)
            parallel_objective = B._nonstratified_fit_objective(tr, ss, tc, model, -1e50;
                                                                parallel_likelihood = workers)
            serial = B._fit_model(serial_objective, nothing, model, ntips(tr);
                                  options..., rng = Xoshiro(17))
            parallel = B._fit_model(parallel_objective, nothing, model, ntips(tr);
                                    options..., rng = Xoshiro(17))
            @test parallel.loglik == serial.loglik
            @test params_table(parallel.model) == params_table(serial.model)
            @test parallel.nfevals == serial.nfevals
            @test parallel.algorithm == serial.algorithm
            @test parallel.converged == serial.converged
        end
    end

    @testset "Automatic worker policy avoids oversubscription" begin
        large_ss = StateSpace(string.(1:8))
        expected = Threads.nthreads() > 1 ? Threads.nthreads() : 1
        @test B._auto_parallel_likelihood_workers(tr, large_ss, 12, 1, false) == expected
        @test B._auto_parallel_likelihood_workers(tr, large_ss, 50, 2, true) == 1
        @test B._auto_parallel_likelihood_workers(tr, ss, 50, 1, false) == 1
    end
end

@testset "Private sparse transition workspaces" begin
    B = BioGeoBEARS
    tr = parallel_likelihood_tree(; ntip = 64, long_branches = true)
    ss, tc = parallel_likelihood_inputs(tr; nareas = 5)
    model = Model(:DEC)
    buffers = B._parallel_fit_workspace(tr, ss, tc, model, 4)
    @test length(buffers.jobs) == 4
    @test all(job -> job.transitions isa B._Uniformization, buffers.scratch)
    @test length(unique(objectid.(getproperty.(buffers.scratch, :node)))) == 4
    @test length(buffers.merge.row_sums) == nstates(ss)
    work = deepcopy(model)
    set_free_values!(work, init_params(model))
    update_linked!(work)
    q = B._fit_qmatrix!(buffers.rates, ss, work)
    w = B._fit_weights!(B._fit_splits(ss, model), ss, work)
    got = B._parallel_fit_loglikelihood!(buffers, tr, ss, w, q)
    expected = B._nonstratified_fit_objective(tr, ss, tc, model, -1e50)(
        init_params(model), deepcopy(model))
    @test got == expected
    actions = [job.transitions for job in buffers.scratch]
    @test all(action -> action isa B._Uniformization, actions)
    @test length(unique(objectid.(actions))) == 4
    @test length(unique(objectid.(getproperty.(getproperty.(buffers.scratch, :transitions), :term)))) == 4
    @test buffers.merge.transitions isa B._Uniformization
    @test buffers.merge.transitions !== buffers.scratch[1].transitions
    @test buffers.merge.transitions.term !== buffers.scratch[1].transitions.term
    @test buffers.merge.transitions.next !== buffers.scratch[1].transitions.next

    # Concurrency must not leak actions or scratch between independent fits.
    transition_ids = Vector{Vector{UInt}}(undef, 16)
    results = Vector{Float64}(undef, 16)
    keepalive = Vector{Any}(undef, 16)
    Threads.@threads :static for i in eachindex(results)
        local_buffers = B._parallel_fit_workspace(tr, ss, tc, model, 2)
        keepalive[i] = local_buffers
        local_objective = B._nonstratified_fit_objective(tr, ss, tc, model, -1e50;
                                                         parallel_likelihood = 2)
        results[i] = local_objective(init_params(model), deepcopy(model))
        transition_ids[i] = UInt[objectid(job.transitions) for job in local_buffers.scratch]
    end
    @test all(==(expected), results)
    @test length(unique(vcat(transition_ids...))) == 32
end

@testset "Dense transition path matches serial exactly" begin
    B = BioGeoBEARS
    tr = parallel_likelihood_tree()
    ss, tc = parallel_likelihood_inputs(tr)
    model = Model(:DECJ)
    serial_buffers = B._fit_workspace(tr, ss, model, tc)
    @test serial_buffers.transitions.pade isa B._PadeWorkspace
    parallel_buffers = B._parallel_fit_workspace(tr, ss, tc, model, 4)
    @test all(job -> job.transitions.pade isa B._PadeWorkspace, parallel_buffers.scratch)
    @test length(unique(objectid.(getproperty.(getproperty.(parallel_buffers.scratch, :transitions), :pade)))) == 4
    work = deepcopy(model)
    set_free_values!(work, init_params(model))
    update_linked!(work)
    q = B._fit_qmatrix!(parallel_buffers.rates, ss, work)
    w = B._fit_weights!(B._fit_splits(ss, model), ss, work)
    serial_transitions = B._downpass_transitions(q, serial_buffers.transitions)
    expected = B._fit_loglikelihood!(serial_buffers, tr, ss, w, serial_transitions)
    for _ in 1:3
        @test B._parallel_fit_loglikelihood!(parallel_buffers, tr, ss, w, q) == expected
    end
end
