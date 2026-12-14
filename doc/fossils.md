# Fossils and imperfect detection

[中文](fossils_zh.md) · [Index](README.md) · [Project home](../README.md)

For fossils already present in the tree, include each fossil tip in the geography file and retain its branch length. If the fossil provides presence evidence only, code the other areas as `?` and enable `use_ambiguities = true`.

For uncertain placement, prepare a tab-delimited file for `read_fossils` or construct `FossilRecord` objects. A record holds an age interval, a clade or species constraint and a coded range. Use `geog_constraint = "presence-only"` to turn zero codes into unknowns when appending geographic data.

~~~julia
using Random

records = read_fossils("fossils.tsv")
tree_with_fossils, added = add_fossils_randomly(tree, records; rng = MersenneTwister(42))
tips_with_fossils = add_fossil_ranges(tips, added, records)
fit = fit_model(tree_with_fossils, states, tips_with_fossils, Model(:DEC);
    use_ambiguities = true, calc_ancprobs = true)
~~~

Inspect `added` to see which fossils were placed. For a time-stratified fit, check the new node ages against the same boundaries before fitting.

For count data, read detections and controls with `read_detections` and `read_controls`. Their taxa and area labels must agree, and area columns must follow the state space. Compute tip likelihoods with `tiplikes_wDetectionModel(tree, states, detections, controls; mean_frequency, dp, fdp)` and pass that matrix to `fit_model`. In this workflow the detection parameters are supplied when making the matrix.
