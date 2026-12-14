# Time stratification

[中文](stratification_zh.md) · [Index](README.md) · [Project home](../README.md)

Use time strata when dispersal opportunities, available areas or geographic adjacency change through time. Boundaries are ages before present in the same units as the tree. List them from youngest to oldest, omit zero and include exactly one boundary older than the root. Nodes within `1e-5` of a boundary are rejected, including fossil tips.

~~~julia
strata = Stratification(
    timesfn = joinpath(data, "bsm_small_times.txt"),
    areas_allowed_fn = joinpath(data, "bsm_small_areas.txt"),
)
fit = fit_model(tree, states, tips, Model(:DEC), strata; calc_ancprobs = true)
~~~

Here `data` is the example data directory, and the tree and ranges are from [Getting started](quickstart.md). Optional file keywords are `dispersal_multipliers_fn` and `areas_adjacency_fn`.

For in-memory inputs, call `Stratification(times; dispersal_multipliers, areas_allowed, areas_adjacency)`. Each matrix argument accepts one matrix shared by all strata or a vector with one matrix per stratum, ordered from youngest to oldest. Rows and columns follow the area order in the state space. Dispersal multipliers modify movement rates. Allowed-area and adjacency matrices restrict which ranges can occur. If both restrictions are supplied, candidate ranges must satisfy both.

Retain the same stratification when fitting, reconstructing and [mapping histories](stochastic_mapping.md).
