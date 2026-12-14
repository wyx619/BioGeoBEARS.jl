# Time stratification

[中文](stratification_zh.md) · [Index](README.md) · [Project home](../README.md)

Use time strata when dispersal opportunities, available areas or geographic adjacency change through time. Use an ultrametric tree so node ages are comparable across tips. Boundaries are ages before present in the same units as the tree. List them from youngest to oldest, omit zero and include exactly one boundary older than the root. Nodes within `1e-5` of a boundary are rejected, including fossil tips.

~~~julia
strata = Stratification(
    [0.5, 1.5, 3.0];
    areas_allowed = [trues(3, 3), trues(3, 3), trues(3, 3)],
)
fit = fit_model(tree, states, tips, Model(:DEC), strata; calc_ancprobs = true)
~~~

This in-memory example matches the three-area tree in [Getting started](quickstart.md). Replace the boundaries and matrices with values appropriate for your tree. File-based keywords `timesfn`, `areas_allowed_fn`, `dispersal_multipliers_fn` and `areas_adjacency_fn` are also available.

For in-memory inputs, call `Stratification(times; dispersal_multipliers, areas_allowed, areas_adjacency)`. Each matrix argument accepts one matrix shared by all strata or a vector with one matrix per stratum, ordered from youngest to oldest. Rows and columns follow the area order in the state space. Dispersal multipliers modify movement rates.

`areas_allowed[a, b]` controls whether area `b` may be added when the first area of a candidate range is `a`; it is not a general pairwise constraint. `areas_adjacency[a, b]` must allow every ordered pair in a candidate range, including `a == b`, so its diagonal must be non-zero for usable areas. If both restrictions are supplied, candidate ranges must satisfy both.

Retain the same stratification when fitting, reconstructing and [mapping histories](stochastic_mapping.md).
