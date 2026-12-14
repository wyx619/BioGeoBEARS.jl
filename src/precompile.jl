# Exercise the dense and sparse likelihood paths on a small, in-memory tree.
@compile_workload begin
    tr = read_tree("((A:1,B:1):1,C:2);")
    model = Model(:DEC)
    for n in (2, 5)
        ss = StateSpace(string.(1:n))
        ranges = fill('0', 3, n)
        ranges[1, 1] = ranges[2, 2] = ranges[3, 1] = '1'
        tips = TipRanges(["A", "B", "C"], ss.areanames, ranges)
        tc = tip_condlikes(tr, tips; max_range_size = n)
        loglikelihood(tr, ss, model, tc)
        fit_model(tr, ss, tc, model; algorithms = (:LN_BOBYQA,), maxeval = 5,
                  ftol_rel = 1e-8, xtol_rel = 1e-5)
        n == 2 || continue
        for compatible in (false, true)
            q = qmatrix(ss, model; r_float32 = compatible)
            w = cladogenesis_weights(ss, model; r_float32 = compatible)
            ap = ancestral_probs(tr, ss, tc, q, w; r_float32 = compatible)
            run_bsm(tr, ss, q, w, ap.downpass, ap; seedval = 0, n_maps = 2,
                    r_float32 = compatible)
        end
    end
end
