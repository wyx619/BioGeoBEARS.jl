# Biogeographic stochastic mapping

[中文](stochastic_mapping_zh.md) · [Index](README.md) · [Project home](../README.md)

Mapping samples histories conditional on the tree, tip data and fitted model. Each map contains sampled node states, events at splits and events along branches. The example continues from [time stratification](stratification.md).

~~~julia
tiplikes = tip_condlikes(tree, tips;
    max_range_size = states.max_range_size,
    include_null_range = states.include_null_range)
maps, rng = run_bsm(tree, states, fit.model, strata, tiplikes;
    seedval = 40, n_maps = 2, return_rng = true)
tables = [bsm_tables(map, tree) for map in maps]
simulate_source_areas!(tables, states, rng)
counts = count_ana_clado_events(tables, states; timeperiod = (1.0, 2.0))
display(counts.summary_counts_BSMs)
~~~

The two maps use seeds 41 and 42. Keep the returned random stream when sampling source areas. If source-area weights vary by age, pass the matrices and their time boundaries explicitly to `simulate_source_areas!` with `dmat` and `times`. An event on a boundary uses the older matrix.

Stratified mapping uses Float64 by default. For fixed-seed comparisons with R or maps generated with the former default, pass `r_float32 = true` to `run_bsm` or `stochastic_map_stratified`.

The counting interval includes its younger boundary and excludes its older boundary. Omit `timeperiod` to count across the tree. For non-stratified fits, use `ap = ancprobs(fit)` and call `run_bsm(tree, states, fit.model, ap.downpass, ap; seedval = 40, n_maps = 2)`, which returns the maps and random stream together.
