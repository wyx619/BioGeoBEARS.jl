# Fossils and imperfect detection

[中文](fossils_zh.md) · [Index](README.md) · [Project home](../README.md)

For fossils already present in the tree, include each fossil tip in the geography file and retain its branch length. If the fossil provides presence evidence only, code the other areas as `?` and enable `use_ambiguities = true`.

For uncertain placement, construct `FossilRecord` objects or read a tab-delimited file with `read_fossils`. The only required TSV columns are `fossil_taxon`, `min_age` and `max_age`; `min_age` is the younger bound and `max_age` the older bound. A record also needs a valid clade or species constraint and a coded range before it can be placed and appended.

~~~julia
using Random

records = [FossilRecord(
    fossil_taxon = "f1",
    min_age = 1.0,
    max_age = 2.0,
    range_coded = "100",
    is_mrca_of = tree.tip_labels[1],
    and_mrca_of = tree.tip_labels[2],
    geog_constraint = "presence-only",
)]
tree_with_fossils, added = add_fossils_randomly(tree, records; rng = Xoshiro(42))
tips_with_fossils = add_fossil_ranges(tips, added, records)
fit = fit_model(tree_with_fossils, states, tips_with_fossils, Model(:DEC);
    use_ambiguities = true, calc_ancprobs = true)
~~~

`geog_constraint = "presence-only"` turns zero codes into unknowns when appending geographic data. The default side-branch length is `1e-7`; because the likelihood treats branches shorter than `1e-6` as hooks, the example creates a short hook side branch. Set `brlen_of_side_branch` explicitly when an ordinary-length fossil branch is required.

Inspect `added` to see which fossils were placed. Records with missing or unmatched specifiers can be skipped silently, and `constraint_type == "fixnode"` rows are not added as tips. For a time-stratified fit, check the new node ages against the same boundaries before fitting.

For count data, read detections and controls with `read_detections` and `read_controls`. The OTU row order and area column order must match exactly between the two tables and the state space. Compute tip likelihoods with `tiplikes_wDetectionModel(tree, states, detections, controls; mean_frequency = 0.1, dp = 1.0, fdp = 0.0)` and pass that matrix to `fit_model`.
