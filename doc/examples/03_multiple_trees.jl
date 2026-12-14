using BioGeoBEARS

data = joinpath(@__DIR__, "..", "..", "test", "data")
master = read_tree(joinpath(data, "bsm_balanced.newick"))
trees = [read_tree(joinpath(data, "multitree_fossil$(i).newick")) for i in 1:2]
tips = read_lagrange_phylip(joinpath(data, "multitree_fossil.data"))
states = StateSpace(tips.areanames; max_range_size = 3)
strata = Stratification(
    timesfn = joinpath(data, "bsm_small_times.txt"),
    areas_allowed_fn = joinpath(data, "bsm_small_areas.txt"),
)
fits = fit_multiple_trees(trees, states, tips, Model(:DEC);
    stratifications = strata, calc_ancprobs = true)
summary = summarize_tree_ancestry(master, trees, fits)
display(fit_summary.(fits))
display(summary.matches)
display(summary.bottom_matches)
display(collect(zip(states_list_text(states), summary.branch_top[root_node(master), :])))
