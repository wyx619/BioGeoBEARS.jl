using BioGeoBEARS

tree = read_tree("((a:1,b:1):1,(c:1,d:1):1);")
tips = TipRanges(
    ["a", "b", "c", "d"],
    ["A", "B", "C"],
    ['1' '0' '0'; '0' '1' '0'; '0' '0' '1'; '1' '1' '0'],
)
states = StateSpace(tips.areanames; max_range_size = 2)

models = (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
fits = [fit_model(tree, states, tips, Model(spec); calc_ancprobs = true) for spec in models]
display(summary_table(fits; sort_by = :AICc))

root_probs = ancprobs(first(fits)).branch_top[root_node(tree), :]
println("DEC marginal root probabilities")
display(collect(zip(states_list_text(states), root_probs)))
