# Trees and geographic inputs

[中文](inputs_zh.md) · [Index](README.md) · [Project home](../README.md)

Use a rooted, bifurcating Newick tree with branch lengths. Match tip names exactly to the geography file. The tree's branch lengths set the units for dispersal and local extinction. Age-based analyses, including stratification and fossils, should use an ultrametric tree: `node_times_bp` is computed as `tree_height(tree) .- node_depths(tree)`, so non-ultrametric trees can give tips positive ages. Use `tree.tip_labels` for tip order and `prt_table(tree)` or `node_times_bp(tree)` to inspect node numbering and ages.

The Lagrange PHYLIP header gives the number of taxa, the number of areas and optionally the area names. Each taxon has one code per area in header order.

~~~text
4 3 (A B C)
a 100
b 110
c 010
d 001
~~~

- `1` marks presence and `0` marks absence.
- `?` marks unknown occupancy when `use_ambiguities = true`. With the default setting it is treated as absent. The reader rejects rows made entirely of question marks by default.
- An all-zero row denotes the null range and requires a state space that includes it.

`read_lagrange_phylip` loads a `TipRanges` object. When given that object, `fit_model` matches rows by taxon name and accepts the `use_ambiguities` keyword. If you supply a likelihood matrix directly, its rows must follow `tree.tip_labels` and its columns must follow `states_list_text(states)`.

Set `max_range_size` at least as high as the largest observed range. When calling `tip_condlikes` yourself, pass both `max_range_size = states.max_range_size` and `include_null_range = states.include_null_range`. Use the same area order in all geographic inputs. Event labels concatenate area codes, and `simulate_source_areas!` parses those labels one character at a time; use single-character area names when sampling or summarising dispersal source areas.
