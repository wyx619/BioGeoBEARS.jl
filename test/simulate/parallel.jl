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
    w5 = cladogenesis_weights(ss5, model)
    ap5 = ancestral_probs(tr, ss5, tc5, q5, w5)
    sparse_serial, sparse_serial_rng = run_bsm(tr, ss5, q5, w5, ap5.downpass, ap5;
                                               seedval = 500, n_maps = 4)
    sparse_parallel, sparse_parallel_rng = run_bsm_parallel(tr, ss5, q5, w5,
        ap5.downpass, ap5; seedval = 500, n_maps = 4)
    @test all(((a, b),) -> _same_map(a, b), zip(sparse_parallel, sparse_serial))
    @test sparse_parallel_rng == sparse_serial_rng
end
