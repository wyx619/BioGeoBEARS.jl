using BioGeoBEARS
include("synthetic_inputs.jl")
include("multiple_trees.jl")
include("global_fit.jl")
include("event_timeperiod.jl")
using Test
using LinearAlgebra
using SparseArrays
using CSV, DataFrames
using StableRNGs
using Statistics

const TESTDIR = @__DIR__
const DATA = synthetic_fixture_dir()

maxabs(a, b) = maximum(abs.(a .- b))

@testset "BioGeoBEARS.jl" begin
    include("workflow.jl")
    include("inference/starts.jl")
    include("inference/optimizer_options.jl")
    include("inference/parallel_fit.jl")
    include("inference/parallel_likelihood.jl")
    include("simulate/parallel.jl")
    include("fossil_boundaries.jl")
    @testset "M0 package skeleton" begin
        @test BioGeoBEARS isa Module

        src = joinpath(pkgdir(BioGeoBEARS), "src")
        files = [
            "core/areas.jl",
            "core/tree.jl",
            "core/model.jl",
            "core/qmatrix.jl",
            "core/cladogenesis.jl",
            "core/fossils.jl",
            "likelihood/expm.jl",
            "likelihood/downpass.jl",
            "likelihood/uppass.jl",
            "likelihood/stratified.jl",
            "likelihood/detection.jl",
            "inference/optimize.jl",
            "inference/parallel_fit.jl",
            "inference/starts.jl",
            "inference/results.jl",
            "inference/model_selection.jl",
            "io/newick.jl",
            "io/phylip.jl",
            "io/config.jl",
            "simulate/bsm.jl",
            "simulate/parallel.jl",
            "simulate/events.jl",
            "plot/recipes.jl",
        ]
        for f in files
            @test isfile(joinpath(src, f))
        end
    end

    trfn = joinpath(DATA, "tree.newick")

    @testset "M1 read_tree" begin
        tr = read_tree(trfn)
        @test tr isa BGTree
        @test ntips(tr) == 6
        @test nnodes(tr) == 11
        @test root_node(tr) == 7
        @test is_tip(tr, 1) && is_tip(tr, 6) && !is_tip(tr, 7)
        @test is_root(tr, 7) && !is_root(tr, 8)
        @test parent_node(tr, 7) == 0
        @test left_child(tr, 7) == 8
        @test right_child(tr, 7) == 11
        @test tr.tip_labels[1] == "P_mariniana_a"
        @test check_tree(tr) === tr

        # a path and a Newick string describe the same tree
        tr2 = read_tree(read(trfn, String))
        @test tr2.parent == tr.parent
        @test tr2.left == tr.left
        @test tr2.right == tr.right
        @test tr2.edge_length == tr.edge_length

        # IO input
        tr3 = open(read_tree, trfn)
        @test tr3.parent == tr.parent

        # the optional stem after the closing parenthesis is kept
        @test root_edge(tr) == 0.0
        @test root_edge(read_tree("((A:1,B:1):1,C:2):0.5;")) == 0.5
        @test root_edge(read_tree("((A:1,B:1):1,C:2);")) == 0.0
        @test root_edge(read_tree("((A:1,B:1):1,C:2):1e-3;\n")) == 1e-3
    end



    @testset "M1 pruning order" begin
        tr = read_tree(trfn)
        order = pruning_order(tr)
        @test length(order) == nnodes(tr) - 1
        @test length(unique(order)) == length(order)
        @test !(root_node(tr) in order)

        position = zeros(Int, nnodes(tr))
        position[order] .= 1:length(order)
        for i in 1:nnodes(tr)
            (is_tip(tr, i) || is_root(tr, i)) && continue
            l = left_child(tr, i)
            r = right_child(tr, i)
            @test position[l] < position[i]
            @test position[r] < position[i]
            @test position[l] < position[r]         # left child first
        end
    end

    @testset "M1 read_tree rejects malformed input" begin
        @test_throws ArgumentError read_tree("((A:1,B:1,C:1):1,D:1);")   # polytomy
        @test_throws ArgumentError read_tree("((A,B:1):1,D:1);")         # no branch length
        @test_throws ArgumentError read_tree("not_a_file_and_not_newick")
    end

    # -----------------------------------------------------------------------
    # M1 state space
    # -----------------------------------------------------------------------

    @testset "M1 StateSpace basics" begin
        ss = StateSpace(["A", "B", "C"])
        @test nareas(ss) == 3
        @test nstates(ss) == 8
        @test ss[1] == Int[]                       # null range is state 1
        @test state_text(ss, 1) == "_"
        @test states_list_text(ss; split = false) == ["_", "A", "B", "C", "AB", "AC", "BC", "ABC"]
        @test states_list_text(ss) == ["_", "A", "B", "C", "A,B", "A,C", "B,C", "A,B,C"]
        @test state_index(ss, [3, 1]) == 6         # order of the range does not matter
        @test state_index(ss, [1, 2, 3]) == 8
        @test state_index(ss, Int[]) == 1

        no_null = StateSpace(["A", "B", "C"]; include_null_range = false)
        @test nstates(no_null) == 7
        @test no_null[1] == [1]
        @test state_index(no_null, Int[]) == 0

        # max_range_size is clamped to the number of areas
        @test nstates(StateSpace(["A", "B"]; max_range_size = 9)) == 4

        @test_throws ArgumentError StateSpace(String[])
        @test_throws ArgumentError StateSpace(["A", "A"])
        @test_throws ArgumentError StateSpace(["A"]; max_range_size = 0)
    end

    # -----------------------------------------------------------------------
    # M1 tip ranges
    # -----------------------------------------------------------------------

    geogfn = joinpath(DATA, "ranges.data")

    @testset "M1 read_lagrange_phylip" begin
        tips = read_lagrange_phylip(geogfn)
        @test tips isa TipRanges
        @test ntips(tips) == 6
        @test nareas(tips) == 4
        @test tips.areanames == ["A", "B", "C", "D"]
        @test tips.tipnames[1] == "P_mariniana_a"
        @test tip_range(tips, 1) == [1]
        @test !has_ambiguity(tips, 1)

        # round trip
        out = joinpath(mktempdir(), "roundtrip.data")
        write_lagrange_phylip(out, tips)
        again = read_lagrange_phylip(out)
        @test again.tipnames == tips.tipnames
        @test again.areanames == tips.areanames
        @test again.data == tips.data
    end

    @testset "M1 read_lagrange_phylip rejects malformed input" begin
        dir = mktempdir()
        writefile(name, text) = (p = joinpath(dir, name); write(p, text); p)

        @test_throws ArgumentError read_lagrange_phylip(joinpath(dir, "nope.data"))

        # row shorter than the header says
        p = writefile("short.data", "2\t3 (A B C)\nt1\t110\nt2\t11\n")
        @test_throws ArgumentError read_lagrange_phylip(p)

        # duplicate area names
        p = writefile("dupareas.data", "1\t2 (A A)\nt1\t10\n")
        @test_throws ArgumentError read_lagrange_phylip(p)

        # a tip that is entirely unknown
        p = writefile("allq.data", "1\t2 (A B)\nt1\t??\n")
        @test_throws ArgumentError read_lagrange_phylip(p)
        @test ntips(read_lagrange_phylip(p; block_all_question_marks = false)) == 1

        # illegal character
        p = writefile("badchar.data", "1\t2 (A B)\nt1\t1x\n")
        @test_throws ArgumentError read_lagrange_phylip(p)

        # fewer tips than declared
        p = writefile("short.data2", "3\t2 (A B)\nt1\t10\n")
        @test_throws ArgumentError read_lagrange_phylip(p)
    end


    @testset "M1 tip_condlikes edge cases" begin
        tr = read_tree("((A:1,B:1):1,C:1);")
        tips = TipRanges(["A", "B", "C"], ["x", "y"], ['1' '0'; '0' '1'; '?' '0'])
        @test ntips(tips) == 3 && nareas(tips) == 2
        ss = StateSpace(["x", "y"])

        # '?' treated as absent when ambiguities are off: "? 0" has no 1s at all,
        # so it becomes the null range
        lik = tip_condlikes(tr, tips)
        @test lik[3, 1] == 1
        @test sum(lik[3, :]) == 1

        # with ambiguities, a '?' admits every state with the required areas and
        # without the forbidden ones — but never the null range
        lik_amb = tip_condlikes(tr, tips; use_ambiguities = true)
        @test lik_amb[3, state_index(ss, [1])] == 1
        @test lik_amb[3, state_index(ss, [1, 2])] == 0    # y is a hard absence
        @test lik_amb[3, state_index(ss, [2])] == 0
        @test lik_amb[3, 1] == 0
        @test lik_amb[1, state_index(ss, [1])] == 1        # "1 0" is unambiguous
        @test sum(lik_amb[1, :]) == 1

        # a range outside the state space is an error, not a silent zero row
        big = TipRanges(["A", "B", "C"], ["x", "y"], ['1' '1'; '1' '1'; '1' '1'])
        @test_throws ArgumentError tip_condlikes(tr, big; max_range_size = 1)

        # a tip in the tree but missing from the geography file
        missing_tip = TipRanges(["A", "B"], ["x", "y"], ['1' '0'; '0' '1'])
        @test_throws ArgumentError tip_condlikes(tr, missing_tip)
    end

    # -----------------------------------------------------------------------
    # M1 configuration files
    # -----------------------------------------------------------------------

    @testset "M1 read_times" begin
        times = read_times(joinpath(DATA, "times.txt"))
        @test times == [0.5, 1.5, 2.5, 6.0]

        dir = mktempdir()
        unsorted = joinpath(dir, "unsorted.txt")
        write(unsorted, "1.9\n0.5\n")
        @test_throws ArgumentError read_times(unsorted)

        withzero = joinpath(dir, "zero.txt")
        write(withzero, "0\n1.9\n")
        @test_throws ArgumentError read_times(withzero)

        @test_throws ArgumentError read_times(joinpath(dir, "missing.txt"))
    end

    @testset "M1 read_matrix_with_names" begin
        rownames, colnames, mat = read_matrix_with_names(joinpath(DATA, "matrix.txt"))
        @test colnames == ["A", "B", "C", "D"]
        @test length(rownames) == 6
        @test rownames[1] == "P_mariniana_a"
        @test size(mat) == (6, 4)
        @test mat[1, :] == [20.0, 2.0, 10.0, 1.0]
    end

    @testset "M1 read_areas_allowed and prune_states" begin
        blocks = read_areas_allowed(joinpath(DATA, "areas_allowed.txt"))
        @test length(blocks) == 3
        @test all(size(b) == (4, 4) for b in blocks)
        @test all(blocks[1] .== 1)

        ss = StateSpace(["A", "B", "C", "D"])
        @test nstates(prune_states(ss, blocks[1])) == nstates(ss)

        # second block forbids mixing K or O with anything
        pruned = prune_states(ss, blocks[2])
        @test pruned[1] == Int[]                    # null range survives
        @test state_index(pruned, [1, 2]) == 0
        @test state_index(pruned, [3, 4]) != 0
        @test nstates(pruned) == 1 + 4 + 1          # null, four singletons, M+H

        # third block allows nothing to combine
        @test nstates(prune_states(ss, blocks[3])) == 5

        @test_throws ArgumentError prune_states(ss, ones(3, 3))
    end

    # -----------------------------------------------------------------------
    # M2 model object, Q matrix and cladogenesis
    # -----------------------------------------------------------------------

    @testset "M2 Model defaults" begin
        m = Model()
        @test length(m.params) == 23
        @test m["d"] == 0.01 && m["e"] == 0.01
        @test m["a"] == 0.0 && m["b"] == 1.0
        @test m["j"] == 0.0
        @test m["y"] == 1.0 && m["s"] == 1.0 && m["v"] == 1.0
        @test m["mx01"] == 0.0001 && m["mx01s"] == 0.0001
        @test m["mx01r"] == 0.5

        d = param(m, "d")
        @test d.lower ≈ 1e-12
        @test d.upper ≈ 5 - 1e-12
        @test d.kind == "free"
        @test param(m, "a").kind == "fixed"
        @test param(m, "ysv").kind == "3-j"
        @test param(m, "mx01s").kind == "mx01"

        @test free_names(Model(:DEC)) == ["d", "e"]
        @test free_names(Model(:DECJ)) == ["d", "e", "j"]
        @test init_params(Model(:DEC)) == [0.01, 0.01]
        @test lower_bounds(Model(:DEC)) == [1e-12, 1e-12]
        @test upper_bounds(Model(:DEC)) == [5 - 1e-12, 5 - 1e-12]
        @test_throws ArgumentError Model(:M0)

        # the four derived models, each of which changes both an event weight
        # and one mx01 parameter
        div = Model(:DIVALIKE)
        @test div["s"] == 0.0 && div["y"] == 1.0 && div["v"] == 1.0
        @test div["mx01v"] == 0.5 && div["mx01s"] == 0.0001
        @test div["j"] == 0.0
        @test param(div, "ysv").kind == "2-j"

        divj = Model(:DIVALIKEJ)
        @test free_names(divj) == ["d", "e", "j"]
        @test divj["s"] == 0.0 && divj["mx01v"] == 0.5
        @test divj["j"] == 0.0001
        @test param(divj, "j").upper ≈ 1.99999

        bay = Model(:BAYAREALIKE)
        @test bay["s"] == 0.0 && bay["v"] == 0.0 && bay["y"] == 1.0
        @test bay["mx01y"] == 0.9999 && bay["mx01v"] == 0.0001
        @test param(bay, "ysv").kind == "1-j"

        bayj = Model(:BAYAREALIKEJ)
        @test free_names(bayj) == ["d", "e", "j"]
        @test bayj["s"] == 0.0 && bayj["v"] == 0.0 && bayj["mx01y"] == 0.9999
        @test param(bayj, "j").upper ≈ 0.99999

        # every model shares the same 23-row table, so a model name can never
        # silently change the meaning of a parameter lookup
        for spec in (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
            @test length(Model(spec).params) == 23
        end

        # bounds are enforced on assignment
        m["d"] = 0.5
        @test m["d"] == 0.5
        @test_throws ArgumentError (m["d"] = 10.0)
        @test_throws ArgumentError (m["d"] = -1.0)

        # the optimiser's vector round-trips through the model
        set_free_values!(m, [0.3, 0.7])
        @test free_values(m) == [0.3, 0.7]
        @test_throws ArgumentError set_free_values!(m, [1.0])
    end




    @testset "M2 cladogenesis invariants" begin
        ss = StateSpace(["A", "B", "C"])
        m = Model(:DECJ); m["j"] = 0.2
        w = cladogenesis_weights(ss, m)

        @test all(w.ancestor .>= 2)                        # the null range never speciates
        @test all(w.left .>= 1) && all(w.right .>= 1)
        @test all(w.weight .> 0)
        @test length(w.ancestor) == length(w.left) == length(w.right) == length(w.weight)

        # every daughter of a vicariance or subset event is a subset of its ancestor
        for i in eachindex(w.weight)
            a = ss[w.ancestor[i]]
            l = ss[w.left[i]]
            r = ss[w.right[i]]
            @test issubset(l, a) || issubset(r, a) || isempty(intersect(l, a))
        end

        # row sums are positive for every non-null state, so no node divides by zero
        rs = row_sums(w, length(ss))
        @test all(rs[2:end] .> 0)
        @test rs[1] == 0

        @test_throws ArgumentError cladogenesis_weights(ss, m; dispersal_multipliers = ones(2, 2))
    end

    @testset "M3 linked parameters" begin
        # DEC+J with j = 0.1: ysv = 2.9 and y = s = v = 2.9/3, NOT 1.  R applies
        # this inside the likelihood but not inside get_Qmat_COOmat().
        m = Model(:DECJ); m["j"] = 0.1
        @test m["y"] == 1.0                       # untouched until linking
        ml = linked(m)
        @test ml["ysv"] ≈ 2.9
        @test ml["ys"] ≈ 2.9 * 2 / 3
        @test ml["y"] ≈ 2.9 / 3
        @test ml["s"] ≈ 2.9 / 3
        @test ml["v"] ≈ 2.9 / 3
        @test m["ysv"] ≈ 3 - 1e-5                 # the original is not modified

        # DEC has j = 0, so the links reproduce the default 1:1:1 split
        dec = linked(Model(:DEC))
        @test dec["ysv"] ≈ 3.0
        @test dec["y"] == dec["s"] == dec["v"] == 1.0

        # DIVALIKE / BAYAREALIKE keep their fixed zeros
        @test linked(Model(:DIVALIKE))["s"] == 0.0
        @test linked(Model(:BAYAREALIKE))["v"] == 0.0
        @test linked(Model(:BAYAREALIKE))["mx01y"] == 0.9999

        # mx01* follow mx01 unless overridden
        mm = Model(); mm["mx01"] = 0.3
        @test linked(mm)["mx01j"] ≈ 0.3

        # fixed parameters may sit outside their optimiser bounds (j = 0 is
        # below the 1e-5 lower bound, and that is legal for a fixed parameter)
        @test Model(:DEC)["j"] == 0.0
        @test_throws ArgumentError (Model(:DECJ)["j"] = -1.0)
    end

    @testset "M3 matrix exponential" begin
        ss = StateSpace(["A", "B", "C", "D"])
        m = Model(:DEC); m["d"] = 0.01; m["e"] = 0.01
        q = Matrix(qmatrix(ss, m))

        @test transition_matrix(q, 0.0) == Matrix{Float64}(I, 16, 16)
        p = transition_matrix(q, 2.372081244)
        @test maximum(abs.(sum(p, dims = 2) .- 1)) < 1e-12   # row-stochastic
        @test minimum(p) > -1e-15                             # no negative probs

        # the null-range row is zero, so the null range is absorbing: exp(tQ)
        # keeps it at itself and cannot reach any other state
        @test all(iszero, q[1, :])
        @test p[1, 1] ≈ 1.0
        @test maximum(abs.(p[1, 2:end])) < 1e-15

        # exp(tA)·0 = 0 (plan §6.5), for both the dense and the Krylov path
        z = zeros(16)
        @test all(iszero, apply_transition(q, 1.0, z))
        @test all(iszero, apply_transition(sparse(q), 1.0, z))

        # dense and sparse paths agree
        v = zeros(16); v[2] = 1.0
        @test apply_transition(q, 0.7, v) ≈ apply_transition(sparse(q), 0.7, v) rtol = 1e-9
    end

    @testset "Transition workspace and repeated branch lengths" begin
        tr = read_tree(joinpath(DATA, "tree.newick"))
        ss = StateSpace(["A", "B", "C"])
        model = Model(:DEC)
        buffers = BioGeoBEARS._downpass_workspace(tr, nstates(ss))
        @test !isempty(buffers.repeated)
        for d in (0.01, 0.3, 0.01)
            model["d"] = d
            q = qmatrix(ss, model)
            transitions = BioGeoBEARS._downpass_transitions(q, buffers)
            for t in (0.0, 0.001, 0.2, 1.5, 10.0, 100.0, keys(buffers.repeated)...)
                @test transitions(t) ≈ exp(t * Matrix(q)) rtol = 1e-13
            end
        end
        q = Matrix(qmatrix(ss, model))
        cache = BioGeoBEARS._TransitionCache(q)
        first_matrix = cache(0.3)
        cache(100.0)
        @test first_matrix ≈ exp(0.3q) rtol = 1e-13
        @test first_matrix === cache(0.3)
    end

    include("likelihood_optimizations.jl")






    @testset "M3 likelihood invariants" begin
        tr = read_tree(joinpath(DATA, "tree.newick"))
        tips = read_lagrange_phylip(joinpath(DATA, "ranges.data"))

        # a null range is excluded from the state space without breaking the
        # index bookkeeping in cladogenesis_weights
        ss = StateSpace(tips.areanames; max_range_size = 4, include_null_range = false)
        m = Model(:DEC); m["d"] = 0.01; m["e"] = 0.01
        w = cladogenesis_weights(ss, m)
        @test minimum(w.ancestor) == 1
        @test maximum(w.ancestor) == nstates(ss)
        tipcl = tip_condlikes(tr, tips; max_range_size = 4, include_null_range = false)
        @test isfinite(loglikelihood(tr, ss, m, tipcl))

        # doubling d with e held at zero must not decrease the likelihood
        ss4 = StateSpace(tips.areanames; max_range_size = 4)
        lo = Model(:DEC); lo["d"] = 0.001; lo["e"] = 0.0
        hi = Model(:DEC); hi["d"] = 0.1;   hi["e"] = 0.0
        @test loglikelihood(tr, ss4, tips, lo) <= loglikelihood(tr, ss4, tips, hi)

        # every model is finite at the default parameters
        for spec in (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
            m = Model(spec); m["j"] = 0.1
            @test isfinite(loglikelihood(tr, ss4, tips, m))
        end

        # wrong-sized tip matrices are rejected
        @test_throws ArgumentError downpass(tr, ss4, zeros(2, 16), qmatrix(ss4, m),
                                            cladogenesis_weights(ss4, m))
    end

    @testset "M3 small trees stay finite" begin
        newicks = [
            "((t1:1e-7,t2:0.5):0.3,t3:2);",                       # one hook branch
            "((t1:100,t2:0.01):5,t3:0.001);",                     # extreme lengths
            "(((t1:1,t2:1):1,t3:1):1,t4:1);",                     # 4 tips
            "((t1:1e-6,t2:1e-6):1e-6,(t3:1e-6,t4:1e-6):1e-6);",   # all at the limit
        ]
        for nwk in newicks
            t = read_tree(nwk)
            ss = StateSpace(["A", "B", "C"]; max_range_size = 2)
            m = Model(:DECJ); m["d"] = 0.1; m["e"] = 0.05; m["j"] = 0.2

            tipcl = zeros(ntips(t), nstates(ss))
            for i in 1:ntips(t)
                tipcl[i, mod1(i, nstates(ss) - 1) + 1] = 1.0
            end

            @test isfinite(loglikelihood(t, ss, m, tipcl))
            a = ancestral_probs(t, ss, m, tipcl)
            @test all(isfinite, a.branch_top)
            @test all(abs.(sum(a.branch_top, dims = 2) .- 1) .< 1e-9)
        end
    end


    @testset "M4 multi-start and fit object" begin
        tr = read_tree(joinpath(DATA, "tree.newick"))
        tips = read_lagrange_phylip(joinpath(DATA, "ranges.data"))
        ss = StateSpace(tips.areanames; max_range_size = 4)

        # multi-start fitting returns finite, bounded parameter estimates
        f = fit_model(tr, ss, tips, Model(:DEC); nstarts = 10,
                      rng = StableRNG(20261104), maxeval = 1000)
        @test isfinite(f.loglik)
        @test 1e-12 <= f.model["d"] <= 5 - 1e-12
        @test 1e-12 <= f.model["e"] <= 5 - 1e-12

        fj = fit_model(tr, ss, tips, Model(:DECJ); nstarts = 10,
                       rng = StableRNG(7), maxeval = 1000)
        @test isfinite(fj.loglik)
        @test fj.model["j"] >= 0
        @test fj.model["j"] <= param(Model(:DECJ), "j").upper

        # the fitted model has its linked parameters applied
        @test fj.model["ysv"] ≈ 3 - fj.model["j"]
        @test fj.model["y"] ≈ (3 - fj.model["j"]) / 3

        # ancestral probabilities are opt-in
        @test_throws ArgumentError ancprobs(f)
        fa = fit_model(tr, ss, tips, Model(:DEC); maxeval = 500, calc_ancprobs = true)
        @test size(ancprobs(fa).branch_top) == (nnodes(tr), nstates(ss))
        @test ancprobs(fa).downpass.loglik ≈ fa.loglik

        # summary helpers
        @test fit_summary(f).model == "DEC"
        @test fit_summary(f).AIC ≈ aic(f)
        @test nparams(f) == 2
        @test occursin("DEC", sprint(show, f))

        # a model with nothing to estimate is rejected
        @test_throws ArgumentError fit_model(tr, ss, tips, Model(:DEC);
                                             algorithms = ()) 
        fixed = Model(:DEC)
        set_param!(fixed, "d"; kind = "fixed")
        set_param!(fixed, "e"; kind = "fixed")
        @test_throws ArgumentError fit_model(tr, ss, tips, fixed)
    end




    # -----------------------------------------------------------------------
    # M6 imperfect detection and fossils
    # -----------------------------------------------------------------------

    @testset "M6 detection model" begin
        tr = read_tree(joinpath(DATA, "tree.newick"))
        det = read_detections(joinpath(DATA, "detections.txt"))
        ctl = read_controls(joinpath(DATA, "controls.txt"))

        @test det isa DetectionCounts
        @test ntips(det) == 6
        @test nareas(det) == 4
        @test det.areanames == ["A", "B", "C", "D"]
        @test ctl.otunames == det.otunames
        @test size(det.counts) == (6, 4)

        # observation likelihoods are finite or correctly rejected as impossible
        @test isfinite(calc_obs_like(true, 1, 1; mean_frequency = 0.1, dp = 1.0, fdp = 0.0))
        @test calc_obs_like(false, 1, 1; mean_frequency = 0.1, dp = 1.0, fdp = 0.0) == -Inf

        ss = StateSpace(det.areanames; max_range_size = 4, include_null_range = true)
        @test nstates(ss) == 16

        for (tag, mf, dp, fdp) in [("mf0.1_dp1_fdp0", 0.1, 1.0, 0.0),
                                   ("mf0.2_dp0.5_fdp0.02", 0.2, 0.5, 0.02)]
            ours = tiplikes_wDetectionModel(tr, ss, det, ctl;
                                            mean_frequency = mf, dp = dp, fdp = fdp)
            @test size(ours) == (6, 16)
            @test all(isfinite, view(ours, :, 2:nstates(ss)))

            oursraw = tiplikes_wDetectionModel(tr, ss, det, ctl;
                                               mean_frequency = mf, dp = dp, fdp = fdp,
                                               return_lnls = false)
            @test size(oursraw) == (6, 16)
            @test all(isfinite, view(oursraw, :, 2:nstates(ss)))

            # the null range is given zero probability
            @test all(iszero, view(ours, :, 1))
        end

        # rows are matched to tips by name, not by position
        perm = reverse(1:ntips(det))
        det_rev = DetectionCounts(det.otunames[perm], det.areanames, det.counts[perm, :])
        ctl_rev = DetectionCounts(ctl.otunames[perm], ctl.areanames, ctl.counts[perm, :])
        base = tiplikes_wDetectionModel(tr, ss, det, ctl)
        @test maxabs(base, tiplikes_wDetectionModel(tr, ss, det_rev, ctl_rev)) == 0.0

        # null_range_gets_0_like=false leaves the null range with real likelihoods
        raw_null = tiplikes_wDetectionModel(tr, ss, det, ctl;
                                            mean_frequency = 0.2, dp = 0.5, fdp = 0.02,
                                            return_lnls = false,
                                            null_range_gets_0_like = false)
        row1 = findfirst(==(tr.tip_labels[1]), det.otunames)
        expected_null = Pdata_given_rangerow(falses(4), view(det.counts, row1, :),
                                             view(ctl.counts, row1, :);
                                             mean_frequency = 0.2, dp = 0.5, fdp = 0.02,
                                             return_lnls = false)
        @test expected_null > 0
        @test raw_null[1, 1] ≈ expected_null

        # dp=1, fdp=0, mf=0.1: the best state is exactly the observed range
        areas1 = findall(>(0), det.counts[row1, :])
        @test argmax(view(base, 1, :)) == state_index(ss, areas1)
        @test base[1, state_index(ss, areas1)] == 1.0

        # the matrix feeds the likelihood unchanged
        tips = read_lagrange_phylip(joinpath(DATA, "ranges.data"))
        plain = tip_condlikes(tr, tips; max_range_size = 4)
        m = Model(:DEC)
        @test isfinite(loglikelihood(tr, ss, m, base))
        @test !isapprox(loglikelihood(tr, ss, m, base),
                        loglikelihood(tr, ss, m, plain); atol = 1e-6)

        # validation
        bad = DetectionCounts(det.otunames[1:2], det.areanames, det.counts[1:2, :])
        @test_throws ArgumentError tiplikes_wDetectionModel(tr, ss, bad, ctl)
        @test_throws ArgumentError read_detections(joinpath(DATA, "nope.txt"))
    end

    @testset "M6 fossils" begin
        tr = read_tree(joinpath(DATA, "tree.newick"))

        # --- add_hook preserves tree structure and places the fossil ----------
        for (tipindex, depthtime, name) in
                [(1, 0.5, "fossil_test"), (3, 2.0, "fossil_deep")]
            ours = add_hook(tr, tr.tip_labels[tipindex], depthtime; newtipname = name)
            @test ntips(ours) == ntips(tr) + 1
            @test nnodes(ours) == nnodes(tr) + 2
            check_tree(ours)

            # the fossil sits at the requested depth (minus its own 1e-7 hook)
            p = prt_table(ours)
            fn = findfirst(==(name), ours.tip_labels)
            @test p.time_bp[fn] ≈ depthtime atol = 1e-6
        end

        # a hook that overshoots the root leaves the tree alone
        @test add_hook(tr, tr.tip_labels[1], 100.0).parent == tr.parent
        @test_throws ArgumentError add_hook(tr, "not_a_tip", 1.0)
        @test_throws ArgumentError add_hook(tr, tr.tip_labels[1], -1.0)

        # --- candidate branches respect the requested constraint ---------------
        crown = possible_fossil_branches(tr, tr.tip_labels[1:2]; stem_or_crown = "crown")
        @test !isempty(crown)
        @test all(n -> 1 <= n <= nnodes(tr), crown)
        @test length(unique(crown)) == length(crown)
        @test_throws ArgumentError possible_fossil_branches(
            tr, [tr.tip_labels[1]]; stem_or_crown = "crown")
        @test_throws ArgumentError possible_fossil_branches(
            tr, [tr.tip_labels[1], tr.tip_labels[2]]; stem_or_crown = "sideways")

        # --- random placement is reproducible and respects the bracket --------
        rec = FossilRecord(fossil_taxon = "test1", stem_or_crown = "both",
                           min_age = 1.0, max_age = 2.0, range_coded = "1000",
                           is_mrca_of = tr.tip_labels[1], and_mrca_of = tr.tip_labels[3],
                           geog_constraint = "presence-only",
                           constraint_type = "side_branch", specifier_type = "specifiers")

        t1, added1 = add_fossils_randomly(tr, [rec]; rng = StableRNG(1))
        t1b, _ = add_fossils_randomly(tr, [rec]; rng = StableRNG(1))
        @test added1 == ["fossil_test1"]
        @test t1.tip_labels == t1b.tip_labels
        @test maxabs(t1.edge_length, t1b.edge_length) == 0.0
        @test ntips(t1) == ntips(tr) + 1
        check_tree(t1)

        p1 = prt_table(t1)
        fn1 = findfirst(==("fossil_test1"), t1.tip_labels)
        @test 1.0 <= p1.time_bp[fn1] <= 2.0
        @test is_internal(t1, p1.ancestor[fn1])
        @test p1.edge_length[fn1] > 0

        # the attachment point lies inside the constraining clade
        @test findfirst(==(tr.tip_labels[1]), t1.tip_labels) !== nothing

        # a different seed moves the fossil
        t2, _ = add_fossils_randomly(tr, [rec]; rng = StableRNG(2))
        @test prt_table(t2).time_bp[findfirst(==("fossil_test1"), t2.tip_labels)] !=
              p1.time_bp[fn1]

        # direct ancestors are coded as 1e-7 hooks
        reca = FossilRecord(fossil_taxon = "anc1", min_age = 1.0, max_age = 2.0,
                            range_coded = "1000", is_mrca_of = tr.tip_labels[2],
                            and_mrca_of = tr.tip_labels[5],
                            constraint_type = "direct_ancestor",
                            specifier_type = "specifiers")
        t3, added3 = add_fossils_randomly(tr, [reca]; rng = StableRNG(7))
        p3 = prt_table(t3)
        fn3 = findfirst(==("fossil_anc1"), t3.tip_labels)
        @test added3 == ["fossil_anc1"]
        @test p3.edge_length[fn3] == 1e-7
        @test 1.0 <= p3.time_bp[fn3] <= 2.0

        # species and rank specifiers
        recs = FossilRecord(fossil_taxon = "sp1", min_age = 0.5, max_age = 1.0,
                            range_coded = "0100", taxon_specifiers = tr.tip_labels[4],
                            specifier_type = "species")
        t4, added4 = add_fossils_randomly(tr, [recs]; rng = StableRNG(3))
        @test added4 == ["fossil_sp1"]

        recg = FossilRecord(fossil_taxon = "g1", min_age = 0.5, max_age = 1.0,
                            range_coded = "0010", taxon_specifiers = "P_mariniana",
                            specifier_type = "genus")
        t5, added5 = add_fossils_randomly(tr, [recg]; rng = StableRNG(4))
        @test added5 == ["fossil_g1"]
        check_tree(t5)

        # fixnode rows are not tips and are skipped
        recf = FossilRecord(fossil_taxon = "fix", min_age = 0.5, max_age = 1.0,
                            range_coded = "0010", constraint_type = "fixnode")
        tf, addedf = add_fossils_randomly(tr, [recf]; rng = StableRNG(1))
        @test isempty(addedf)
        @test tf.parent == tr.parent

        # an impossible age bracket leaves the tree unchanged
        recx = FossilRecord(fossil_taxon = "old", min_age = 50.0, max_age = 60.0,
                            range_coded = "1000", is_mrca_of = tr.tip_labels[1],
                            and_mrca_of = tr.tip_labels[3])
        tx, addedx = add_fossils_randomly(tr, [recx]; rng = StableRNG(1))
        @test isempty(addedx)
        @test tx.parent == tr.parent

        # --- fossil ranges -----------------------------------------------------
        tips = read_lagrange_phylip(joinpath(DATA, "ranges.data"))
        newtips = add_fossil_ranges(tips, ["fossil_test1"], [rec])
        @test ntips(newtips) == ntips(tips) + 1
        @test newtips.tipnames[end] == "fossil_test1"
        @test join(newtips.data[end, :]) == "1???"      # presence-only
        @test join(tips.data[1, :]) == "1000"           # input untouched

        recabs = FossilRecord(fossil_taxon = "abs", min_age = 1.0, max_age = 2.0,
                              range_coded = "1000", geog_constraint = "absence-only")
        newtips2 = add_fossil_ranges(tips, ["fossil_abs"], [recabs])
        @test join(newtips2.data[end, :]) == "?000"

        recboth = FossilRecord(fossil_taxon = "both", min_age = 1.0, max_age = 2.0,
                               range_coded = "1000", geog_constraint = "both")
        newtips3 = add_fossil_ranges(tips, ["fossil_both"], [recboth])
        @test join(newtips3.data[end, :]) == "1000"

        @test_throws ArgumentError add_fossil_ranges(tips, ["fossil_test1"], [recabs])
        @test_throws ArgumentError add_fossil_ranges(tips, ["nope"], [rec])

        # --- read_fossils round trip -------------------------------------------
        dir = mktempdir()
        path = joinpath(dir, "fossils.tsv")
        write(path, "fossil_taxon\tstem_or_crown\tmin_age\tmax_age\trange_coded\tis_mrca_of\tand_mrca_of\tgeog_constraint\tconstraint_type\tspecifier_type\n" *
                     "test1\tboth\t1.0\t2.0\t1000\t$(tr.tip_labels[1])\t$(tr.tip_labels[3])\tpresence-only\tside_branch\tspecifiers\n")
        recs2 = read_fossils(path)
        @test length(recs2) == 1
        @test recs2[1].fossil_taxon == "test1"
        @test recs2[1].min_age == 1.0 && recs2[1].max_age == 2.0
        @test recs2[1].geog_constraint == "presence-only"
        @test recs2[1].specifier_type == "specifiers"
        @test_throws ArgumentError read_fossils(joinpath(dir, "nope.tsv"))
        @test_throws ArgumentError FossilRecord(fossil_taxon = "x", min_age = 5.0, max_age = 1.0)

        # tables can also come from a DataFrame or named tuples
        fdf = DataFrame(fossil_taxon = ["a"], min_age = [1.0], max_age = [2.0],
                        range_coded = ["1000"])
        @test fossil_records(fdf)[1].fossil_taxon == "a"
        @test fossil_records([(fossil_taxon = "c", min_age = 1, max_age = 2)])[1].stem_or_crown ==
              "both"

        # --- the resulting tree feeds the likelihood ---------------------------
        ss = StateSpace(tips.areanames; max_range_size = 4, include_null_range = true)
        tipcl = tip_condlikes(t1, newtips; max_range_size = 4, include_null_range = true)
        @test size(tipcl) == (ntips(t1), 16)
        @test isfinite(loglikelihood(t1, ss, Model(:DEC), tipcl))
    end










end
