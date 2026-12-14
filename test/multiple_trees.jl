using BioGeoBEARS, Test

@testset "Multiple-tree fitting and ancestral summaries" begin
    master = read_tree("((a:1,b:1):1,(c:1,d:1):1);")
    same = read_tree("((b:1,a:1):1,(d:1,c:1):1);")
    alternate = read_tree("((a:1,c:1):1,(b:1,d:1):1);")
    fossil = read_tree("(((a:0.5,x:0.5):0.5,b:1):1,(c:1,d:1):1);")
    ss = StateSpace(["A", "B"]; max_range_size = 2)
    model = Model(:DEC)
    tipdata(tr) = [i == 2 ? 1.0 : 0.0 for _ in 1:ntips(tr), i in 1:nstates(ss)]
    trees = [master, same, alternate, fossil]
    fits = fit_multiple_trees(trees, ss, [tipdata(tr) for tr in trees], model;
                              algorithms = (:LN_BOBYQA,), maxeval = 30, calc_ancprobs = true)
    @test length(fits) == 4
    @test all(isfinite(f.loglik) for f in fits)
    summary = summarize_tree_ancestry(master, trees, fits)
    @test summary.matches == [4, 4, 4, 4, 4, 3, 3]
    @test all(isapprox(sum(summary.branch_top[n, :]), 1; atol = 1e-8) for n in 1:nnodes(master))
    @test summary.branch_top[6, :] ≈ (fits[1].ancprobs.branch_top[6, :] +
        fits[2].ancprobs.branch_top[6, :] + fits[4].ancprobs.branch_top[7, :]) / 3
    only_alt = summarize_tree_ancestry(master, [alternate], [fits[3]])
    @test only_alt.matches[6:7] == [0, 0]
    @test all(isnan, only_alt.branch_top[6:7, :])
    @test all(isnan, only_alt.branch_bottom[6:7, :])
    @test only_alt.bottom_matches[6:7] == [0, 0]
    @test_throws ArgumentError fit_multiple_trees(BGTree[], ss, [], model)
    @test_throws ArgumentError fit_multiple_trees(trees, ss, [tipdata(master)], model)
    @test_throws ArgumentError summarize_tree_ancestry(master, [read_tree("((a:1,b:1):1,(c:1,x:1):1);")], [fits[1]])
    @test_throws ArgumentError summarize_tree_ancestry(master, [master], [BGBFit(model, -1, 4)])
    strat = Stratification([3.0])
    sfits = fit_multiple_trees([master, same], ss, [tipdata(master), tipdata(same)], model;
                               stratifications = [strat, nothing], algorithms = (:LN_BOBYQA,),
                               maxeval = 30, calc_ancprobs = true)
    @test all(isfinite(f.loglik) for f in sfits)
    @test summarize_tree_ancestry(master, [master, same], sfits).matches == fill(2, nnodes(master))
    @test_throws ArgumentError fit_multiple_trees([master], ss, [tipdata(master)], model; stratifications = [strat, strat])
    # Synthetic probabilities exercise cross-tree ancestry matching.
    synthetic = BGBFit[]
    for (i, fit) in enumerate(fits)
        ap = fit.ancprobs
        p = [(n + i) / 30 for n in 1:nnodes(trees[i])]
        top = hcat(p, 1 .- p)
        reference_ap = AncestralProbs(top, top, top, top, ap.downpass)
        push!(synthetic, BGBFit(model, fit.loglik, ntips(trees[i]); ancprobs = reference_ap))
    end
    result = summarize_tree_ancestry(master, trees, synthetic; matching = :r)
    @test all(isfinite, result.branch_top)
    @test all(abs.(sum(result.branch_top, dims = 2) .- 1) .< 1e-12)
    @test_throws ArgumentError summarize_tree_ancestry(master, trees, synthetic; matching = :unknown)
    @test all(isnan, result.branch_bottom[root_node(master), :])
    @test result.bottom_matches[root_node(master)] == 0
end
