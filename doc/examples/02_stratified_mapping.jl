using BioGeoBEARS

data = joinpath(@__DIR__, "..", "..", "test", "data")
tree = read_tree(joinpath(data, "bsm_balanced.newick"))
tips = read_lagrange_phylip(joinpath(data, "bsm_small.data"))
states = StateSpace(tips.areanames; max_range_size = 3)
tiplikes = tip_condlikes(tree, tips;
    max_range_size = states.max_range_size,
    include_null_range = states.include_null_range)

strata = Stratification(
    timesfn = joinpath(data, "bsm_small_times.txt"),
    areas_allowed_fn = joinpath(data, "bsm_small_areas.txt"),
)
fit = fit_model(tree, states, tiplikes, Model(:DEC), strata)
maps, rng = run_bsm(tree, states, fit.model, strata, tiplikes;
    seedval = 0, n_maps = 2, return_rng = true)
tables = [bsm_tables(map, tree) for map in maps]
simulate_source_areas!(tables, states, rng)
counts = count_ana_clado_events(tables, states; timeperiod = (1.0, 2.0))
display(fit_summary(fit))
display(counts.summary_counts_BSMs)
