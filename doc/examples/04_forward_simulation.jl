using BioGeoBEARS
using Random

tree = read_tree("((a:1,b:1):1,(c:1,d:1):1);")
states = StateSpace(["A", "B", "C"]; max_range_size = 3)
model = Model(:DECJ)
model["d"] = 0.3
model["e"] = 0.1
model["j"] = 0.1
root_state = state_index(states, [1, 2])

history = simulate_biogeog_history(tree, states, model, root_state; rng = Random.Xoshiro(42))
tip_states = history.node_states[1:ntips(tree)]
display(collect(zip(tree.tip_labels, [state_text(states, i) for i in tip_states])))
