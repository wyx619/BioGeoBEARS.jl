# Runnable examples

[中文](README_zh.md) · [Documentation index](../README.md)

Run these commands from the checkout root after calling `Pkg.instantiate()` in the repository environment. Each script uses in-memory synthetic inputs, runs independently and prints its results to the terminal.

~~~text
julia --project=. doc/examples/01_model_fitting.jl
julia --project=. doc/examples/02_stratified_mapping.jl
julia --project=. doc/examples/03_multiple_trees.jl
julia --project=. doc/examples/04_forward_simulation.jl
~~~

| Script | Demonstrates |
| --- | --- |
| [01_model_fitting.jl](01_model_fitting.jl) | Six-model comparison and root range probabilities |
| [02_stratified_mapping.jl](02_stratified_mapping.jl) | Time strata, stochastic maps and event counts by age |
| [03_multiple_trees.jl](03_multiple_trees.jl) | Summarize ancestral ranges across stratified trees |
| [04_forward_simulation.jl](04_forward_simulation.jl) | Simulate tip ranges from a specified root range |
