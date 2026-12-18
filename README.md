# BioGeoBEARS.jl

BioGeoBEARS.jl implements model-based historical biogeography in Julia. Given a
phylogenetic tree and geographic ranges at its tips, it estimates model
parameters, reconstructs ancestral ranges, and samples biogeographic histories.
The implementation is based on BioGeoBEARS 1.1.4 for R.

[中文首页](README_zh.md) · [Documentation](doc/README.md) · [中文文档](doc/README_zh.md)

## Features

- DEC, DIVALIKE, and BAYAREALIKE models, with or without founder-event speciation.
- Maximum-likelihood fitting, ancestral-state probabilities, AIC and AICc.
- Time-stratified dispersal and geographic constraints, including fossil tips.
- Biogeographic stochastic mapping, source-area sampling, and event summaries.
- Parallel batch stochastic mapping with shared preparation.
- Automatic subtree parallelism for large non-stratified fits and parallel fitting across starting points.
- Automatic starting-value screening, warm starts, and tolerant early stopping.
- Sparse transition actions for large state spaces, including split steps for long branches.
- Multi-tree fitting and ancestral-probability summaries.
- Forward simulation of node states on a fixed tree.
- Optional global search followed by local optimization.

Selected likelihoods, ancestral probabilities, fitted models, and stochastic
maps have been validated against the R implementation. Results can differ with
input data, optimization settings, and numerical precision.

## Requirements

BioGeoBEARS.jl requires Julia 1.10 or later. Install it in the Julia environment
you use for analysis.

```julia
using Pkg
Pkg.add(url = "https://github.com/wyx619/BioGeoBEARS.jl")
```

## Quick Start

The following example uses a small in-memory tree and geographic ranges:

```julia
using BioGeoBEARS
using Random

tree = read_tree("((a:1,b:1):1,(c:1,d:1):1);")
tips = TipRanges(
    ["a", "b", "c", "d"],
    ["A", "B", "C"],
    ['1' '0' '0'; '0' '1' '0'; '0' '0' '1'; '1' '1' '0'],
)
states = StateSpace(tips.areanames; max_range_size = 2)
tiplikes = tip_condlikes(tree, tips; max_range_size = 2)

models = (:DEC, :DECJ, :DIVALIKE, :DIVALIKEJ, :BAYAREALIKE, :BAYAREALIKEJ)
fits = [fit_model(tree, states, tiplikes, Model(model); calc_ancprobs = true)
        for model in models]
comparison = summary_table(fits; sort_by = :AIC)
```

## Fitting large trees

Start Julia with `julia --threads=4` to make four threads available.
`fit_model` can distribute a single likelihood evaluation across subtrees.
For large, regular state spaces, both daughter branches can share a sparse
matrix traversal while converging independently. For multiple independent
starts, use `fit_model_parallel(...; nstarts = 4)` to distribute starts across
threads. See [Model fitting and comparison](doc/fitting.md) for the selection
rules and timing guidance.

## Time-Stratified Mapping

```julia
strata = Stratification(
    [0.5, 1.5, 3.0];
    areas_allowed = [trues(3, 3), trues(3, 3), trues(3, 3)],
)
fit = fit_model(tree, states, tiplikes, Model(:DEC), strata; calc_ancprobs = true)
maps, rng = run_bsm(tree, states, fit.model, strata, tiplikes;
                    seedval = 12344, n_maps = 2, return_rng = true)
tables = [bsm_tables(map, tree) for map in maps]
simulate_source_areas!(tables, states, rng)
counts = count_ana_clado_events(tables, states)
```

The returned RNG continues from the last map and can be used for source-area
sampling. To count events in an age interval, pass `timeperiod = (1.0, 2.0)` to
`count_ana_clado_events`; the interval includes its lower bound and excludes its
upper bound.

## Multiple Trees and Simulation

Use `fit_multiple_trees(trees, states, tips, model; calc_ancprobs = true)` to fit
the same model across trees. `summarize_tree_ancestry(master, trees, fits)`
summarizes branch-top and branch-bottom probabilities by descendant clade. Use
`matching = :r` to apply the R implementation's clade-matching rule. All fits
must use the same ordered state space.

`simulate_biogeog_history(tree, states, model, root_state; rng = Random.Xoshiro(1))`
simulates node and daughter states on a fixed tree. State indices are 1-based;
the result does not contain individual events along branches.

## License

GPL-3.0. See [LICENSE](LICENSE).
