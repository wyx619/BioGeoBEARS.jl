# API conventions

[中文](api_zh.md) · [Index](README.md) · [Project home](../README.md)

| Task | Entry points | Result |
| --- | --- | --- |
| Read a tree | `read_tree` | `BGTree` |
| Read or write geographic observations | `read_lagrange_phylip`, `write_lagrange_phylip` | `TipRanges` or output path |
| Enumerate ranges and align observations | `StateSpace`, `tip_condlikes` | Ordered states and a tip-by-state likelihood matrix |
| Fit or evaluate a model | `fit_model`, `loglikelihood`, `stratified_loglikelihood` | `BGBFit` or scalar log likelihood |
| Summarize and reconstruct | `fit_summary`, `summary_table`, `ancprobs` | Fit row, model comparison table or `AncestralProbs` |
| Fit and summarize across trees | `fit_multiple_trees`, `summarize_tree_ancestry` | Fits in input order or matched probability matrices |
| Sample histories and summarize events | `run_bsm`, `bsm_tables`, `simulate_source_areas!`, `count_ana_clado_events` | Maps, event tables and counts |
| Simulate states from a known root | `simulate_biogeog_history` | Node and daughter state indices |

Tip indices run from `1` through `ntips(tree)`. The root is `root_node(tree)`. State indices follow `StateSpace`, with the null range first when included. Nonempty states are grouped by range size and ordered within each group by area index.

Call `methods(fit_model)` for positional signatures and `@doc Stratification` for constructor help. For a reproducible analysis, retain the input tree, geography, time boundaries, area order, model options, package version and any random seeds.
