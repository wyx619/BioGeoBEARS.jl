using BioGeoBEARS, LinearAlgebra, SparseArrays, Test, Random

@testset "Stratified fits reuse only parameter-independent inputs" begin
    B = BioGeoBEARS
    tips = synthetic_tips()
    ss = StateSpace(tips.areanames; max_range_size = 2)
    strat = synthetic_stratification()
    trees = [
        read_tree("(((P_mariniana_a:0.5001,P_mariniana_b:1):1,(P_mariniana_c:1,P_mariniana_d:1):1):1,(P_mariniana_e:2,P_mariniana_f:2):1);"),
        read_tree("(((P_mariniana_a:0.4999,P_mariniana_b:1):1,(P_mariniana_c:1,P_mariniana_d:1):1):1,(P_mariniana_e:2,P_mariniana_f:2):1);"),
    ]
    for tr in trees
        tc = tip_condlikes(tr, tips; max_range_size = 2)
        geometry = B._stratified_geometry(tr, ss, strat)
        fixed = collect(range(0.1, 1.0; length = length(ss)))
        for spec in (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
            m = Model(spec)
            buf = B._stratified_fit_workspace(tr, ss, tc, m, strat, geometry, root_node(tr), fixed)
            for d in (0.12, 0.22, 0.12)
                m["d"] = d
                is_free(m, "j") && (m["j"] = 0.5d)
                update_linked!(m)
                ref = stratified_loglikelihood(tr, ss, tc, m, strat;
                                              fixnode = root_node(tr), fixlikes = fixed)
                @test isfinite(ref)
                @test B._stratified_fit_loglikelihood!(buf, tr, m, geometry) ≈ ref atol = 1e-12
            end
        end
    end
    large = StateSpace(string.(1:7))
    dm = [(i + 2j) % 4 / 7 for i in 1:7, j in 1:7]
    for switching in (true, false)
        m = Model(:DIVALIKEJ)
        switching && set_param!(m, "a"; kind = "free", est = 0.03)
        rates = B._fit_rates(large, m, dm)
        for d in (0.1, 1e-12, 0.1)
            m["d"] = d
            @test B._fit_qmatrix!(rates, large, m, dm) ==
                  qmatrix(large, m; dispersal_multipliers = dm)
        end
    end
end

@testset "Plus-J boundary grid start" begin
    for spec in (:DIVALIKEJ, :BAYAREALIKEJ)
        model = Model(spec)
        objective = (x, _) -> -(x[1] - 0.02)^2
        started, evaluations = BioGeoBEARS._plusj_boundary_start(objective, model)
        @test evaluations == 9
        @test free_names(started) == ["d", "e", "j"]
        @test started["j"] ≈ 0.02 atol = 0.01
        @test param(started, "j").init == started["j"]
    end
end

@testset "Founder split weights across evaluations" begin
    B = BioGeoBEARS
    ss = StateSpace(string.(1:5))
    mult = [i == j ? 0.0 : (i + j) / 11 for i in 1:5, j in 1:5]
    mult[2, 3] = 0.0
    for spec in (:DECJ, :DIVALIKEJ, :BAYAREALIKEJ), dm in (nothing, mult)
        m = Model(spec)
        cache = B._fit_splits(ss, m, dm)
        @test cache isa B._SplitTemplate
        for j in (0.3, 0.0, 1e-31, param(m, "j").upper, 0.3)
            set_param!(m, "j"; est = j)
            update_linked!(m)
            w = B._fit_weights!(cache, ss, m, dm)
            ref = cladogenesis_weights(ss, m; dispersal_multipliers = dm)
            @test w.weight == ref.weight
            @test (w.ancestor, w.left, w.right) == (ref.ancestor, ref.left, ref.right)
        end
        set_param!(m, "mx01j"; kind = "free")
        @test B._fit_splits(ss, m, dm) === nothing
    end
    m = Model(:DIVALIKEJ)
    set_param!(m, "mx01j"; kind = "fixed", est = 0.5)
    @test B._fit_splits(ss, m, mult) === nothing
end

@testset "Reused rate matrix and fit messages" begin
    B = BioGeoBEARS
    tr = read_tree("((A:0,B:0.1):0.6,(C:0.1,D:0.1):0.2);")
    for n in (3, 5, 7), null in (false, true)
        ss = StateSpace(string.(1:n); include_null_range = null)
        tc = zeros(4, length(ss))
        tc[1, 2] = tc[2, 2] = tc[3, 3] = tc[4, 4] = 1.0
        m = Model(:DIVALIKEJ)
        buffers = B._fit_workspace(tr, ss, m, tc)
        for (d, e) in ((0.01, 0.13), (0.0, 0.0), (1e-17, 1e-15), (0.01, 0.13))
            set_param!(m, "d"; est = d)
            set_param!(m, "e"; est = e)
            update_linked!(m)
            q = B._fit_qmatrix!(buffers.rates, ss, m)
            @test q == qmatrix(ss, m)
            transitions = B._downpass_transitions(q, buffers.transitions)
            w = cladogenesis_weights(ss, m)
            @test B._fit_loglikelihood!(buffers, tr, ss, w, transitions) ==
                  loglikelihood(tr, ss, m, tc)
        end
        set_param!(m, "a"; kind = "free", est = 0.005)
        @test B._fit_workspace(tr, ss, m, tc).rates === nothing
    end
end

@testset "Transition cache sizing" begin
    q = spzeros(128, 128)
    cache = BioGeoBEARS._TransitionCache(q; batch_lengths = repeat(1:78, 2))
    @test cache.capacity == 78
    @test cache(0.0) === cache(0.0)
    capped = BioGeoBEARS._TransitionCache(q; batch_lengths = 1:1000)
    @test capped.capacity * length(q) * sizeof(Float64) <= 16 << 20
end

@testset "Sparse likelihood transitions" begin
    action = BioGeoBEARS._apply_transition
    build = BioGeoBEARS._sparse_transitions
    v = zeros(32)
    v[end] = 1.0
    @test action(build(spzeros(32, 32)), 2.0, v) == v
    ss = StateSpace(string.(1:5))
    m = Model(:DEC)
    for (d, e) in ((0.0, 0.01), (0.01, 0.0), (0.2, 0.3), (1e-12, 0.5))
        m["d"], m["e"] = d, e
        q = qmatrix(ss, m)
        transitions = build(q)
        for t in (0.0, 1e-10, 0.7, 32 / transitions.rate, 40 / transitions.rate)
            expected = exp(t * Matrix(q)) * v
            got = action(transitions, t, v)
            @test got ≈ expected rtol = 2e-13
            @test got[1] == 0.0
            @test action(transitions, t, zeros(32)) == zeros(32)
        end
        @test action(transitions, 0.5, -v) ≈ exp(0.5 * Matrix(q)) * (-v)
    end
    # A chain of rare transitions has a tiny, nonzero probability at its start.
    q = spdiagm(0 => -ones(32), 1 => ones(31))
    q[end, end] = 0.0
    t = 0.001
    got = action(build(q), t, v)
    expected = sum(exp(-t) * t^k / Float64(factorial(big(k))) for k in 31:40)
    @test got[1] ≈ expected rtol = 1e-13
end

@testset "Packed sparse fit actions agree with CSC" begin
    B = BioGeoBEARS
    ss = StateSpace(string.(1:10))
    m = Model(:DEC)
    rates = B._fit_rates(ss, m)
    q = B._fit_qmatrix!(rates, ss, m)
    packed = B._fit_sparse_transitions(q, ss, rates)
    csc = B._sparse_transitions(q)
    @test csc.packed === nothing
    v = rand(Xoshiro(45), nstates(ss))
    tip = zeros(nstates(ss))
    tip[2] = 1.0
    for (d, e) in ((0.02, 0.01), (0.0, 0.0), (0.0, 0.2), (0.03, 1e-12))
        m["d"], m["e"] = d, e
        q = B._fit_qmatrix!(rates, ss, m)
        B._reuse_sparse_transitions!(packed, q)
        B._reuse_sparse_transitions!(csc, q)
        @test packed.packed isa B._UniformizationRows{11}
        for (t, x) in ((0.0, v), (1e-4, tip), (4.0, v), (550.0, tip), (2.0, v .- 0.5))
            @test B._apply_transition(packed, t, x) ≈ B._apply_transition(csc, t, x) rtol = 2e-13
        end
        @test B._apply_transition_transpose(packed, 1.0, v) ==
              B._apply_transition_transpose(csc, 1.0, v)
        left, right = similar(v), similar(v)
        for (tl, tr, input) in ((0.0, 1.0, tip), (1e-5, 23.0, tip), (31.0, 0.01, tip),
                                (5.0, 5.0, tip), (550.0, 1.0, tip), (2.0, 1.0, v .- 0.5))
            B._apply_daughters!(left, right, packed, tl, tr, input, v)
            @test left == B._apply_transition(packed, tl, input)
            @test right == B._apply_transition(packed, tr, v)
        end
    end
    # Switching adds columns to singleton rows. Never truncate those rows.
    m["a"] = 0.04
    q = qmatrix(ss, m)
    B._reuse_sparse_transitions!(packed, q)
    @test packed.packed === nothing
    @test B._apply_transition(packed, 1.0, v) == apply_transition(q, 1.0, v)
    left, right = similar(v), similar(v)
    B._apply_daughters!(left, right, packed, 1.0, 0.3, v, tip)
    @test left == apply_transition(q, 1.0, v)
    @test right == apply_transition(q, 0.3, tip)
end

@testset "Sparse ancestral transitions" begin
    B = BioGeoBEARS
    tr = read_tree("((A:0.2,B:1.3):0.7,(C:2.1,D:0.4):1.1);")
    ss = StateSpace(string.(1:4))
    tc = zeros(ntips(tr), nstates(ss))
    tc[1, 2] = tc[2, 3] = tc[3, 5] = tc[4, 9] = 1.0
    lengths = (branch_length(tr, n) for n in pruning_order(tr))
    for spec in (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
        m = Model(spec)
        m["j"] = 0.1
        q = qmatrix(ss, m)
        w = cladogenesis_weights(ss, m)
        @test B._ancestral_transitions(q, lengths) isa B._Uniformization
        got = ancestral_probs(tr, ss, tc, q, w)
        ref = ancestral_probs(tr, ss, tc, Matrix(q), w)
        @test got.downpass.loglik ≈ ref.downpass.loglik atol = 1e-12
        @test got.branch_top ≈ ref.branch_top atol = 1e-12
        @test got.branch_bottom ≈ ref.branch_bottom atol = 1e-12
        @test got.uppass_top ≈ ref.uppass_top atol = 1e-12
        @test got.uppass_bottom ≈ ref.uppass_bottom atol = 1e-12
    end
end

@testset "Adaptive public transition actions" begin
    ss = StateSpace(string.(1:5); max_range_size = 3)
    m = Model(:DECJ)
    m["d"], m["e"], m["j"] = 0.03, 0.02, 0.1
    q = qmatrix(ss, m)
    qd = Matrix(q)
    v = [sin(i) + 1.01 for i in 1:nstates(ss)]
    rate = maximum(abs, nonzeros(q))
    for t in (0.0, 1e-10, 0.7, 32 / rate, 40 / rate, 256 / rate, 300 / rate)
        @test apply_transition(q, t, v) ≈ exp(t * qd) * v rtol = 2e-13
        @test apply_transition_transpose(q, t, v) ≈ exp(t * qd)' * v rtol = 2e-13
        @test apply_transition(q, t, -v) ≈ exp(t * qd) * (-v) rtol = 2e-13
        @test eltype(apply_transition(q, t, v)) == Float64
    end
end

@testset "Sparse transition reuse invalidates derived caches" begin
    B = BioGeoBEARS
    ss = StateSpace(string.(1:5); max_range_size = 3)
    m1 = Model(:DEC); m1["d"], m1["e"] = 0.01, 0.02
    q1 = qmatrix(ss, m1)
    action = B._sparse_transitions(q1)
    v = [cos(i) + 1.01 for i in 1:nstates(ss)]

    # Branches beyond the uniformization cutoff are split into multiple sparse
    # steps. They must not retain stale reused scratch when Q changes.
    t1 = 300 / action.rate
    @test B._apply_transition(action, t1, v) ≈ exp(t1 * Matrix(q1)) * v rtol = 2e-13
    row = B._transition_row(action, 0.5, 2)
    expected_row = copy(row)
    row[1] = -1.0
    @test B._transition_row(action, 0.5, 2) == expected_row
    @test !isempty(action.rows)

    m2 = Model(:DEC); m2["d"], m2["e"] = 0.2, 0.03
    q2 = qmatrix(ss, m2)
    @test B._reuse_sparse_transitions!(action, q2) === action
    @test isempty(action.rows)
    t2 = 300 / action.rate
    @test B._apply_transition(action, t2, v) ≈ exp(t2 * Matrix(q2)) * v rtol = 2e-13

    # A pattern change (range switching) and a zero row without a stored
    # diagonal both exercise the sparse-structure rebuild path.
    m3 = Model(:DEC); m3["d"], m3["e"] = 0.04, 0.01
    set_param!(m3, "a"; kind = "free", est = 0.02)
    q3 = qmatrix(ss, m3)
    B._reuse_sparse_transitions!(action, q3)
    @test B._apply_transition(action, 0.8, v) ≈ exp(0.8 * Matrix(q3)) * v rtol = 2e-13

    n = nstates(ss)
    diagonal = -ones(n); diagonal[end] = 0.0
    keep = diagonal .!= 0.0
    q4 = sparse(vcat(findall(keep), 1:(n - 1)),
                vcat(findall(keep), 2:n),
                vcat(diagonal[keep], ones(n - 1)), n, n)
    B._reuse_sparse_transitions!(action, q4)
    @test B._apply_transition(action, 0.001, v) ≈ exp(0.001 * Matrix(q4)) * v rtol = 2e-13
end

@testset "Large sparse downpass, fit reuse, and endpoint simulation" begin
    B = BioGeoBEARS
    tr = read_tree("((A:0.2,B:1.3):0.7,(C:2.1,D:0.4):1.1);")
    ss = StateSpace(string.(1:5); max_range_size = 3)
    tc = zeros(ntips(tr), nstates(ss))
    tc[1, 2] = tc[2, 3] = tc[3, 4] = tc[4, 5] = 1.0
    m = Model(:DECJ)
    m["d"], m["e"], m["j"] = 0.03, 0.02, 0.1
    q = qmatrix(ss, m)
    w = cladogenesis_weights(ss, m)
    sparse_dp = downpass(tr, ss, tc, q, w)
    dense_dp = downpass(tr, ss, tc, Matrix(q), w)
    @test sparse_dp.loglik ≈ dense_dp.loglik atol = 1e-12
    @test sparse_dp.node_relprobs ≈ dense_dp.node_relprobs atol = 1e-12
    @test sparse_dp.branch_bottom ≈ dense_dp.branch_bottom atol = 1e-12

    buffers = B._fit_workspace(tr, ss, m, tc)
    @test buffers.transitions isa B._Uniformization
    for (d, e) in ((0.04, 0.01), (0.0, 0.0), (1e-14, 0.02), (0.03, 0.02))
        m["d"], m["e"] = d, e
        update_linked!(m)
        q = B._fit_qmatrix!(buffers.rates, ss, m)
        transitions = B._downpass_transitions(q, buffers.transitions)
        @test transitions === buffers.transitions
        w = cladogenesis_weights(ss, m)
        got = B._fit_loglikelihood!(buffers, tr, ss, w, transitions)
        ref = downpass(tr, ss, tc, Matrix(q), w).loglik
        @test got ≈ ref atol = 1e-12
    end

    m["d"], m["e"] = 0.03, 0.02
    q = qmatrix(ss, m)
    w = cladogenesis_weights(ss, m)
    sparse_sim = simulate_biogeog_history(tr, ss, q, w, 2; rng = Xoshiro(91))
    dense_sim = simulate_biogeog_history(tr, ss, Matrix(q), w, 2; rng = Xoshiro(91))
    @test sparse_sim.node_states == dense_sim.node_states
    @test sparse_sim.left_corner == dense_sim.left_corner
    @test sparse_sim.right_corner == dense_sim.right_corner
end

@testset "Cached fit topology and grouped cladogenesis" begin
    B = BioGeoBEARS
    tr = read_tree("((A:0,B:0.1):0.6,(C:0.1,D:1e-7):0.2);")
    ss = StateSpace(string.(1:4))
    tc = zeros(4, nstates(ss))
    tc[1, 2] = tc[2, 3] = tc[3, 5] = tc[4, 9] = 1.0
    model = Model(:DIVALIKEJ)
    buffers = B._fit_workspace(tr, ss, model, tc)
    topology = buffers.topology
    @test topology.ancestors == buffers.internals
    for (i, anc) in enumerate(topology.ancestors)
        l, r = left_child(tr, anc), right_child(tr, anc)
        @test (topology.left[i], topology.right[i]) == (l, r)
        @test (topology.left_length[i], topology.right_length[i]) ==
              (branch_length(tr, l), branch_length(tr, r))
        @test topology.hook[i] ==
              (branch_length(tr, l) < 1e-6 || branch_length(tr, r) < 1e-6)
    end

    # Interleaved ancestors make this sensitive to grouping order. Stable
    # grouping must retain the original per-ancestor addition order exactly.
    w = CladogenesisWeights([2, 4, 2, 4, 2, 1], [1, 2, 3, 4, 5, 1],
                            [2, 3, 4, 5, 1, 1], [0.2, 0.3, 0.5, 0.7, 0.11, 1.0])
    groups = B._EventGroups(nstates(ss))
    B._event_groups!(groups, w, nstates(ss))
    @test eltype(groups.daughters) == Tuple{UInt16,UInt16}
    wide = B._EventGroups(65536)
    B._event_groups!(wide, CladogenesisWeights([2], [65536], [3], [0.5]), 65536)
    @test only(wide.daughters) == (65536, 3)
    Ll = collect(0.1:0.1:1.6)
    Lr = reverse(Ll)
    for include_null in (false, true)
        rs = row_sums(w, nstates(ss))
        expected = B._combine_split(Ll, Lr, w, rs, include_null)
        got = B._combine_split_grouped!(similar(Ll), Ll, Lr, w, rs,
                                        include_null, groups)
        @test got == expected
    end
    w.weight .*= 2.0
    @test B._event_groups!(groups, w, nstates(ss)) === groups
    rs = row_sums(w, nstates(ss))
    @test B._combine_split_grouped!(similar(Ll), Ll, Lr, w, rs, true, groups) ==
          B._combine_split(Ll, Lr, w, rs, true)
end

@testset "Sparse fit transitions reuse the shifted generator" begin
    B = BioGeoBEARS
    tr = read_tree("((A:0.2,B:1.3):0.7,(C:2.1,D:0.4):1.1);")
    ss = StateSpace(string.(1:5))
    tc = zeros(ntips(tr), nstates(ss))
    tc[1, 2] = tc[2, 3] = tc[3, 5] = tc[4, 9] = 1.0
    model = Model(:DEC)
    buffers = B._fit_workspace(tr, ss, model, tc)
    @test buffers.transitions isa B._Uniformization
    for d in (0.01, 0.2, 0.01)
        model["d"] = d
        update_linked!(model)
        q = B._fit_qmatrix!(buffers.rates, ss, model)
        transitions = B._downpass_transitions(q, buffers.transitions)
        @test transitions === buffers.transitions
        @test B._fit_loglikelihood!(buffers, tr, ss, cladogenesis_weights(ss, model),
                                    transitions) == loglikelihood(tr, ss, model, tc)
    end
end

@testset "Linked weights and sparse stratified fits" begin
    tr = read_tree("((A:1,B:1):1,C:2);")
    ss = StateSpace(string.(1:5))
    tc = zeros(3, nstates(ss))
    tc[1, 2] = tc[2, 3] = tc[3, 2] = 1.0
    strat = Stratification([0.5, 3.0]; dispersal_multipliers = [ones(5, 5), fill(0.4, 5, 5)])
    for spec in (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
        m = Model(spec)
        @test BioGeoBEARS._fixed_splits(m) == !is_free(m, "j")
        is_free(m, "j") && (m["j"] = 0.1)
        model = linked(m)
        dp = downpass(tr, ss, tc, qmatrix(ss, model), cladogenesis_weights(ss, model))
        @test loglikelihood(tr, ss, m, tc) ≈ dp.loglik atol = 1e-12
        sparse_ll = stratified_loglikelihood(tr, ss, tc, m, strat)
        dense_ll = stratified_loglikelihood(tr, ss, tc, m, strat; dense = true)
        @test sparse_ll ≈ dense_ll atol = 1e-12
    end
    m = Model(:DECJ)
    set_param!(m, "j"; kind = "fixed", est = 0.1)
    @test BioGeoBEARS._fixed_splits(m)
    fit = fit_model(tr, ss, tc, m, strat; algorithms = (:LN_BOBYQA,), maxeval = 20)
    @test fit.loglik ≈ stratified_loglikelihood(tr, ss, tc, fit.model, strat; dense = true) atol = 1e-11
end
