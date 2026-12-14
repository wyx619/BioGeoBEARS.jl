# Forward simulation

[中文](simulation_zh.md) · [Index](README.md) · [Project home](../README.md)

Forward simulation starts from a chosen nonempty root range and generates states along a fixed tree. The null range is excluded at the root, after each split and at branch tips, even when the state space includes it. Use it to explore model predictions or produce simulated observations. It returns node states and the two daughter states at each split. For individual events along branches conditioned on observed tips, see [stochastic mapping](stochastic_mapping.md).

~~~julia
using Random

root_state = state_index(states, [1])
history = simulate_biogeog_history(tree, states, Model(:DEC), root_state; rng = Random.Xoshiro(42))
tip_states = history.node_states[1:ntips(tree)]
display(collect(zip(tree.tip_labels, [state_text(states, i) for i in tip_states])))
~~~

Here `[1]` denotes the first area in `states.areanames`. The state index returned by `state_index` is the column position in `states_list_text(states)`. Save the tree, model parameters, root state, area order and seed with the simulation.
