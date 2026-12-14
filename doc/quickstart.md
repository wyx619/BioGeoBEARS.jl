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

Run this from the repository root with a small in-memory tree and range matrix. Start Julia with `julia --project=.` after running `Pkg.instantiate()` in the checkout.

~~~julia
using BioGeoBEARS

tree = read_tree("((a:1,b:1):1,(c:1,d:1):1);")
tips = TipRanges(
    ["a", "b", "c", "d"],
    ["A", "B", "C"],
    ['1' '0' '0'; '0' '1' '0'; '0' '0' '1'; '1' '1' '0'],
)
states = StateSpace(tips.areanames; max_range_size = 2)

fit = fit_model(tree, states, tips, Model(:DEC); calc_ancprobs = true)
display(fit_summary(fit))

labels = states_list_text(states)
root_probs = ancprobs(fit).branch_top[root_node(tree), :]
display(collect(zip(labels, root_probs)))
~~~

Each pair in the last output gives a candidate geographic range and its marginal probability at the root. Replace the tree and geography file together when moving to your own data. See [input preparation](inputs.md) for range coding and [model fitting](fitting.md) for parameter diagnostics and AICc.
