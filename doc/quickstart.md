# Getting started

[中文](quickstart_zh.md) · [Index](README.md) · [Project home](../README.md)

Julia 1.10 or later is required. Install the package in an analysis environment.

~~~julia
using Pkg
Pkg.activate("biogeo-analysis")
Pkg.add(url = "https://github.com/wyx619/BioGeoBEARS.jl")
~~~

For a local checkout, use `Pkg.develop(path = "/path/to/BioGeoBEARS.jl")` in that environment.

## First analysis

Run this from the repository root to use the bundled six-tip data. Start Julia with `julia --project=.` after running `Pkg.instantiate()` in the checkout.

~~~julia
using BioGeoBEARS

data = joinpath("test", "data")
tree = read_tree(joinpath(data, "bsm_balanced.newick"))
tips = read_lagrange_phylip(joinpath(data, "bsm_small.data"))
states = StateSpace(tips.areanames; max_range_size = 3)

fit = fit_model(tree, states, tips, Model(:DEC); calc_ancprobs = true)
display(fit_summary(fit))

labels = states_list_text(states)
root_probs = ancprobs(fit).branch_top[root_node(tree), :]
display(collect(zip(labels, root_probs)))
~~~

Each pair in the last output gives a candidate geographic range and its marginal probability at the root. Replace the tree and geography file together when moving to your own data. See [input preparation](inputs.md) for range coding and [model fitting](fitting.md) for parameter diagnostics and AICc.
