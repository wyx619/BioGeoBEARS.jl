# API reference

[中文](api_zh.md) · [Index](README.md) · [Project home](../README.md)

This page lists the public `BioGeoBEARS` API by workflow. Function docstrings in
the source contain the full signatures and keyword details.

## Trees and traversal

| API | Purpose |
| --- | --- |
| `BGTree`, `read_tree` | Rooted binary tree type and Newick reader |
| `ntips`, `nnodes`, `root_node` | Tree size and root index |
| `is_tip`, `is_internal`, `is_root` | Node predicates |
| `parent_node`, `left_child`, `right_child` | Topology access |
| `branch_length`, `root_edge` | Branch and root-stem lengths |
| `pruning_order` | Pruningwise non-root node order |
| `node_depths`, `tree_height`, `node_times_bp` | Node depths, height and ages |
| `prt_table` | R-style node table |
| `check_tree` | Validate tree structure |

## State spaces and tip ranges

| API | Purpose |
| --- | --- |
| `StateSpace` | Enumerated geographic range states |
| `TipRanges` | Tip-by-area geographic observations |
| `nareas`, `nstates` | Numbers of areas and states |
| `numstates_from_numareas` | State count without materialisation |
| `state_text`, `states_list_text`, `state_index` | State labels and lookup |
| `tip_range`, `has_ambiguity`, `tip_condlikes` | Tip range and likelihood helpers |
| `prune_states` | Restrict a state space with an allowed-area matrix |

## Input and configuration

| API | Purpose |
| --- | --- |
| `read_lagrange_phylip`, `write_lagrange_phylip` | Read/write PHYLIP range data |
| `read_area_matrix` | Read a named area matrix |
| `read_times` | Read stratification boundaries |
| `read_matrix_with_names` | Read a named numeric matrix |
| `read_areas_allowed`, `read_areas_adjacency` | Read per-stratum constraint blocks |

## Models and parameters

| API | Purpose |
| --- | --- |
| `Model`, `Param` | Model and parameter metadata |
| `param`, `params_table`, `set_param!` | Inspect and change parameters |
| `is_free`, `free_names`, `free_values` | Free-parameter inspection |
| `init_params`, `lower_bounds`, `upper_bounds` | Optimizer vectors |
| `set_free_values!`, `update_linked!`, `linked` | Apply and refresh model parameters |
| `model_name` | Human-readable model label |

## Rates, splits and transitions

| API | Purpose |
| --- | --- |
| `qmatrix`, `row_sums` | Anagenetic rate matrix and row sums |
| `CladogenesisWeights`, `cladogenesis_weights` | Cladogenesis event table |
| `relative_probabilities_of_subsets` | Subset maxent weights |
| `relative_probabilities_of_vicariants` | Vicariance maxent weights |
| `maxent_probs` | Maxent probability helper |
| `transition_matrix` | Dense `exp(tQ)` |
| `apply_transition`, `apply_transition_transpose` | Matrix-vector transition actions |

For a large sparse rate matrix and nonnegative `t`, `apply_transition` and
`apply_transition_transpose` use uniformization and never materialise a dense
`exp(tQ)`. Large rate-time products are split into several sparse steps, so
long branches and large trial rates stay on the sparse path. `transition_matrix`
always returns a dense matrix and is intended for small matrices or explicit
inspection.

## Likelihood and ancestral reconstruction

| API | Purpose |
| --- | --- |
| `DownpassResult`, `downpass` | Pruningwise likelihood pass |
| `loglikelihood` | Tree log-likelihood |
| `AncestralProbs`, `ancestral_probs` | Marginal ancestral probabilities |

## Time stratification

| API | Purpose |
| --- | --- |
| `Stratification` | Time boundaries and per-stratum constraints |
| `tree_pieces` | Stratified tree piece decomposition |
| `stratified_loglikelihood`, `stratified_condlikes` | Stratified likelihood passes |
| `stratified_ancestral_probs` | Stratified ancestral reconstruction |
| `StratifiedBSMInputs`, `stratified_bsm_inputs` | Prepared stratified mapping inputs |
| `stratified_branch_top_probs` | Subbranch top-state probabilities |

## Fitting and model selection

| API | Purpose |
| --- | --- |
| `fit_model` | Maximum likelihood with automatic subtree parallelism for eligible non-stratified fits |
| `fit_model_parallel` | Concurrent independent starts when `nstarts > 1` and `early_stop_tolerance = Inf` |
| `BGBFit` | Fitted model, log likelihood, evaluation count and convergence diagnostics |
| `nparams`, `paramvalue`, `ancprobs`, `fit_summary` | Fit result accessors |
| `fit_multiple_trees`, `summarize_tree_ancestry` | Multi-tree fitting and summaries |
| `aic`, `aicc`, `akaike_weights`, `summary_table` | Model comparison |

See [Model fitting and comparison](fitting.md) for worker selection and how screening affects `fit.nfevals`.

## Fossils and imperfect detection

| API | Purpose |
| --- | --- |
| `FossilRecord`, `read_fossils`, `fossil_records` | Fossil records and TSV input |
| `add_hook` | Add a direct fossil hook |
| `possible_fossil_branches` | Candidate placement branches |
| `add_fossil_randomly`, `add_fossils_randomly` | Random fossil placement |
| `add_fossil_ranges` | Append fossil range observations |
| `DetectionCounts`, `read_detections`, `read_controls` | Detection/control count tables |
| `calc_obs_like`, `Pdata_given_rangerow` | Observation likelihood helpers |
| `tiplikes_wDetectionModel` | Detection-model tip likelihoods |

## Stochastic mapping and simulation

| API | Purpose |
| --- | --- |
| `AnaEvent`, `BSMResult` | Along-branch event and map result types |
| `stochastic_map`, `stochastic_map_branch` | Conditional history sampling |
| `stochastic_map_stratified` | One stratified history |
| `run_bsm`, `run_bsm_parallel` | Serial or parallel map batches |
| `simulate_biogeog_history` | Forward node-state simulation |

## Event tables and summaries

| API | Purpose |
| --- | --- |
| `CladoEventRow`, `AnaEventRow`, `BSMTables` | Event table types |
| `bsm_tables` | Convert a map to event tables |
| `simulate_source_areas!` | Sample dispersal source areas |
| `uniquify_clado_events` | Canonicalise cladogenesis labels |
| `count_clado_dispersal_events` | Count cladogenetic dispersal events |
| `count_ana_dispersal_events` | Count anagenetic dispersal events |
| `count_ana_clado_events` | Summarise events by type and time period |
| `calc_bsm_mean_node_states` | Mean node states across maps |
| `print_counts_lists_to_file` | Write event-count tables |
