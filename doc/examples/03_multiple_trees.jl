using BioGeoBEARS

master = read_tree("((a:1,b:1):1,(c:1,d:1):1);")
trees = [
    read_tree("((a:1,b:1):1,(c:1,d:1):1);"),
    read_tree("((b:1,a:1):1,(d:1,c:1):1);"),
]
tips = TipRanges(
    ["a", "b", "c", "d"],
    ["A", "B", "C"],
    ['1' '0' '0'; '0' '1' '0'; '0' '0' '1'; '1' '1' '0'],
)
states = StateSpace(tips.areanames; max_range_size = 2)
strata = Stratification(
    [0.5, 1.5, 3.0];
    areas_allowed = [trues(3, 3), trues(3, 3), trues(3, 3)],
)
fits = fit_multiple_trees(trees, states, tips, Model(:DEC);
    stratifications = strata, calc_ancprobs = true)
summary = summarize_tree_ancestry(master, trees, fits)
display(fit_summary.(fits))
display(summary.matches)
display(summary.bottom_matches)
display(collect(zip(states_list_text(states), summary.branch_top[root_node(master), :])))
