using BioGeoBEARS

data = joinpath(@__DIR__, "..", "..", "test", "data")
tree = read_tree(joinpath(data, "bsm_balanced.newick"))
tips = read_lagrange_phylip(joinpath(data, "bsm_small.data"))
states = StateSpace(tips.areanames; max_range_size = 3)

models = (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
fits = [fit_model(tree, states, tips, Model(spec); calc_ancprobs = true) for spec in models]
display(summary_table(fits; sort_by = :AICc))

root_probs = ancprobs(first(fits)).branch_top[root_node(tree), :]
println("DEC marginal root probabilities")
display(collect(zip(states_list_text(states), root_probs)))
