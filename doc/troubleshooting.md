# Troubleshooting

[中文](troubleshooting_zh.md) · [Index](README.md) · [Project home](../README.md)

| Symptom | What to check |
| --- | --- |
| A tip is missing from the geography data | Match the exact Newick tip label, including capitalization and underscores. |
| A tip's observed range is disallowed | Check `max_range_size`, null-range inclusion and the restrictions that apply at the tip's age. |
| Unknown occupancy is treated as absence | Set `use_ambiguities = true` when creating tip likelihoods or fitting from `TipRanges`. |
| Stratification rejects a tree | Check time units, the last boundary and the distance between each node age and each boundary. |
| A fit has a finite likelihood and reports `MAXEVAL_REACHED` | Compare parameter values and log likelihoods after increasing the budget or starting from another point. |
| `fit_model_parallel` does not run starts concurrently | A finite `early_stop_tolerance` orders and refines starts sequentially so evaluation counts are deterministic. Leave it at `Inf` for concurrent starts. |
| A fit uses fewer workers than expected | Check `Threads.nthreads()` and `nstates(states)`. Small trees and time-stratified fits skip subtree parallelism. See the [fitting guide](fitting.md). |
| Timings vary across runs | Warm up the same model and compare medians over repeated calls with identical parameters and thread counts. For complete fits, compare `fit.nfevals` and `fit.loglik` as well. |
| AICc is undefined | Check the sample size and number of free parameters. AIC is available without the small-sample correction. |
| Event summaries have missing source areas | Call `simulate_source_areas!` on the event tables before tallying dispersal directions. |
| A master-tree clade has missing probabilities | Inspect `matches` and `bottom_matches`. The root lacks an incoming branch and some clades may be absent from the sampled trees. |

When investigating a discrepancy with R, compare fixed-parameter likelihoods and ancestral probabilities using the same tree, states, constraints and parameter values first. For mapping, also record the seed, number of maps and source-area sampling options.
