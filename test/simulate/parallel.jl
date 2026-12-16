using BioGeoBEARS, Test, Random, SparseArrays

function _same_map(a::BSMResult, b::BSMResult)
    getfield.(Ref(a), fieldnames(BSMResult)) == getfield.(Ref(b), fieldnames(BSMResult))
end

@testset "Parallel BSM matches serial seeds" begin
    tr = synthetic_tree()
    tips = synthetic_tips()
    ss = StateSpace(tips.areanames; max_range_size = 2)
    tc = tip_condlikes(tr, tips; max_range_size = 2)
    model = Model(:DECJ)
    model["d"] = 0.13
    model["e"] = 0.07
    model["j"] = 0.04
    q = qmatrix(ss, model)
    w = cladogenesis_weights(ss, model)
    ap = ancestral_probs(tr, ss, tc, q, w)

    # Dense transitions are templates, not eagerly materialised matrices. Each
    # map receives a private cache with the same lazy numerical path as run_bsm.
    dense_template = BioGeoBEARS._LocalTransitions(q, false)
    dense_a = BioGeoBEARS._local_transitions(dense_template)
    dense_b = BioGeoBEARS._local_transitions(dense_template)
    @test dense_a isa BioGeoBEARS._TransitionCache
    @test dense_a !== dense_b
    @test dense_a.q === q && dense_b.q === q
    @test isempty(dense_a.matrices) && isempty(dense_b.matrices)
    @test BioGeoBEARS._transition_row(dense_a, 1.0, 1) ==
          BioGeoBEARS._transition_row(dense_b, 1.0, 1)
    @test dense_a.matrices !== dense_b.matrices
    dense_workspace = BioGeoBEARS._ThreadLocalTransitions(dense_template)
    @test all(isnothing, dense_workspace.slots)
    @test BioGeoBEARS._local_transitions(dense_workspace) ===
          BioGeoBEARS._local_transitions(dense_workspace)
    Threads.@threads :static for _ in 1:Threads.nthreads()
        BioGeoBEARS._local_transitions(dense_workspace)
    end
    dense_slots = filter(!isnothing, dense_workspace.slots)
    @test allunique(objectid.(dense_slots))

    # Both convenience and explicit Q/W entry points, including the RNG state
    # after the final map and the serial single-map fast path.
    # Non-stratified run_bsm always returns its RNG.
    serial, serial_rng = run_bsm(tr, ss, model, ap.downpass, ap;
                                  seedval = 700, n_maps = 4)
    parallel, parallel_rng = run_bsm_parallel(tr, ss, model, ap.downpass, ap;
                                              seedval = 700, n_maps = 4)
    @test all(((a, b),) -> _same_map(a, b), zip(parallel, serial))
    @test parallel_rng == serial_rng
    @test rand(parallel_rng, 32) == rand(serial_rng, 32)

    explicit, _ = run_bsm_parallel(tr, ss, q, w, ap.downpass, ap;
                                    seedval = 701, n_maps = 2)
    @test _same_map(explicit[2], serial[3])
    single, single_rng = run_bsm_parallel(tr, ss, model, ap.downpass, ap;
                                          seedval = 704, n_maps = 1)
    serial_single, serial_single_rng = run_bsm(tr, ss, model, ap.downpass, ap;
                                               seedval = 704, n_maps = 1)
    @test _same_map(only(single), only(serial_single))
    @test single_rng == serial_single_rng
    @test_throws ArgumentError run_bsm_parallel(tr, ss, model, ap.downpass, ap;
                                                seedval = 1, n_maps = 0)

    strat = synthetic_stratification()
    strat_serial, strat_serial_rng = run_bsm(tr, ss, model, strat, tc;
        seedval = 900, n_maps = 12, return_rng = true)
    strat_parallel, strat_parallel_rng = run_bsm_parallel(tr, ss, model, strat, tc;
        seedval = 900, n_maps = 12, return_rng = true)
    @test all(((a, b),) -> _same_map(a, b), zip(strat_parallel, strat_serial))
    @test strat_parallel_rng == strat_serial_rng
    @test rand(strat_parallel_rng, 32) == rand(strat_serial_rng, 32)
    @test strat_parallel isa Vector{BSMResult}
    strat_single = run_bsm_parallel(tr, ss, model, strat, tc;
                                     seedval = 900, n_maps = 1)
    @test _same_map(only(strat_single), strat_serial[1])
    @test_throws ArgumentError run_bsm_parallel(tr, ss, model, strat, tc;
                                                seedval = 1, n_maps = 0)

    # Large sparse rate matrices take serial run_bsm's uniformization-action
    # path; precomputing its rows must preserve that path's results too.
    tips5 = TipRanges(tr.tip_labels, ["A", "B", "C", "D", "E"],
        ['1' '0' '0' '0' '0'; '0' '1' '0' '0' '0'; '0' '0' '1' '0' '0';
         '0' '0' '0' '1' '0'; '0' '0' '0' '0' '1'; '1' '1' '0' '0' '0'])
    ss5 = StateSpace(tips5.areanames; max_range_size = 3)
    tc5 = tip_condlikes(tr, tips5; max_range_size = 3)
    q5 = sparse(qmatrix(ss5, model))

    # Sparse maps retain the serial uniformization action instead of expanding
    # it into dense rows, while all mutable workspaces remain map-local.
    sparse_template = BioGeoBEARS._LocalTransitions(q5, true)
    sparse_a = BioGeoBEARS._local_transitions(sparse_template)
    sparse_b = BioGeoBEARS._local_transitions(sparse_template)
    @test sparse_a isa BioGeoBEARS._Uniformization
    @test sparse_a !== sparse_b
    @test sparse_a.q === q5 && sparse_b.q === q5
    @test sparse_a.shifted !== sparse_b.shifted
    @test sparse_a.term !== sparse_b.term
    @test sparse_a.next !== sparse_b.next
    @test sparse_a.basis !== sparse_b.basis
    @test isempty(sparse_a.rows) && isempty(sparse_b.rows)
    @test sparse_a.rows !== sparse_b.rows
    @test BioGeoBEARS._transition_row(sparse_a, 1.0, 1) ==
          BioGeoBEARS._transition_row(sparse_b, 1.0, 1)
    sparse_workspace = BioGeoBEARS._ThreadLocalTransitions(sparse_template)
    @test all(isnothing, sparse_workspace.slots)
    @test BioGeoBEARS._local_transitions(sparse_workspace) ===
          BioGeoBEARS._local_transitions(sparse_workspace)
    Threads.@threads :static for _ in 1:Threads.nthreads()
        BioGeoBEARS._local_transitions(sparse_workspace)
    end
    sparse_slots = filter(!isnothing, sparse_workspace.slots)
    @test allunique(objectid.(sparse_slots))

    w5 = cladogenesis_weights(ss5, model)
    ap5 = ancestral_probs(tr, ss5, tc5, q5, w5)
    sparse_serial, sparse_serial_rng = run_bsm(tr, ss5, q5, w5, ap5.downpass, ap5;
                                               seedval = 500, n_maps = 4)
    sparse_parallel, sparse_parallel_rng = run_bsm_parallel(tr, ss5, q5, w5,
        ap5.downpass, ap5; seedval = 500, n_maps = 4)
    @test all(((a, b),) -> _same_map(a, b), zip(sparse_parallel, sparse_serial))
    @test sparse_parallel_rng == sparse_serial_rng

    # Large dense inputs must retain the dense cache rather than attempting
    # to construct a sparse uniformization action.
    dense5_serial, _ = run_bsm(tr, ss5, Matrix(q5), w5, ap5.downpass, ap5;
                               seedval = 501, n_maps = 2)
    dense5_parallel, _ = run_bsm_parallel(tr, ss5, Matrix(q5), w5, ap5.downpass, ap5;
                                          seedval = 501, n_maps = 2)
    @test all(((a, b),) -> _same_map(a, b), zip(dense5_parallel, dense5_serial))
end
