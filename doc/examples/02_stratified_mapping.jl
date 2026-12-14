using BioGeoBEARS

tree = read_tree("((a:1,b:1):1,(c:1,d:1):1);")
tips = TipRanges(
    ["a", "b", "c", "d"],
    ["A", "B", "C"],
    ['1' '0' '0'; '0' '1' '0'; '0' '0' '1'; '1' '1' '0'],
)
states = StateSpace(tips.areanames; max_range_size = 2)
tiplikes = tip_condlikes(tree, tips; max_range_size = 2)

strata = Stratification(
    [0.5, 1.5, 3.0];
    areas_allowed = [trues(3, 3), trues(3, 3), trues(3, 3)],
)
fit = fit_model(tree, states, tiplikes, Model(:DEC), strata)
maps, rng = run_bsm(tree, states, fit.model, strata, tiplikes;
    seedval = 0, n_maps = 2, return_rng = true)
tables = [bsm_tables(map, tree) for map in maps]
simulate_source_areas!(tables, states, rng)
counts = count_ana_clado_events(tables, states; timeperiod = (1.0, 2.0))
display(fit_summary(fit))
display(counts.summary_counts_BSMs)
