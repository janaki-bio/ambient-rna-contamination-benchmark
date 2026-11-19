# Checks

Scripts that tested a design choice, validated the simulation, guarded a run, or answered a question raised along the way. Most were run once, by hand. Each one's result, and the decision it supported, is recorded in [`docs/decision_log.md`](../../docs/decision_log.md); search the log for the script's name. Each script's header gives its exact question, inputs and outputs; where each check writes is listed in the decision log's ["Where results/ files come from"](../../docs/decision_log.md#where-results-files-come-from).

The number is the project phase and the letter is the order the check was written (`04a` … `04z`, then `04za` …). So `04b_…` here is the second Phase 4 check, not part of Phase 4b.

## Design choices (made before any method ran)

| Check | Question it answered |
| --- | --- |
| `02a_edger_legacy_check.R` | Why the Phase 2 DE counts differ from the OSCA book (edgeR's changed default) |
| `03a_soupx_profile_check.R` | Does the one-pass soup profile give the same results as stock SoupX? |
| `03b_soupx_hb_rho_check.R` | What drives the hemoglobin-guided SoupX contamination estimate in each sample? |
| `03c_soupx_soup_hb_spread_check.R` | Are low-RNA red blood cells counted as soup, lowering that estimate? |
| `04a_dataset_candidates_check.R` | Which candidate datasets have enough comparable samples and raw droplet data? |
| `04b_pooled_stages_check.R` | Can adjacent embryo stages be pooled, with stage in the model? |
| `04c_design_rank_check.R` | Design checks for the chosen dataset; writes the 36 balanced splits (`04c_splits_primary.csv`) |
| `04d_atlas_soup_hb_check.R` | Is erythroid a sensible broken-cell type for this dataset? |
| `04e_empty_droplet_rho_check.R` | What is a typical empty droplet's count, and what contamination does it imply? |
| `04f_class_sizes_check.R` | How many genes fall in each gene class per cell type? |
| `04g_tail_vs_peak_check.R` | Do low-count barcodes carry ambient RNA like true empty droplets? |
| `04h_pool24_peak_check.R` | Is pool 24's high empty-droplet peak ambient RNA or cell debris? |
| `04i_soup_range_check.R` | Can added soup push barcodes out of the tools' default soup ranges? |

## Simulation and data validation

| Check | What it validates |
| --- | --- |
| `04j_raw_vs_processed_check.R` | Raw droplet counts match the atlas's processed counts in all 11 samples |
| `04k_sim_checks.R` | The simulated data match the plan (amounts, composition, planted changes); exceptions in `04k_known_exceptions.csv` |
| `04z_eq_checks.R` | Same, for the equal-contamination data |
| `04zb_mm_checks.R` | Same, for the composition-mismatch data; exceptions in `04b_known_exceptions.csv` |
| `04zc_mm_comp_diag.R` | Diagnosis of the one mismatch file that narrowly failed `04zb` |
| `04x_datacl_checks.R` | The data-derived cluster mode works before its runs |
| `05b_step2_checks.R` | Phase 5 development inputs |
| `05c_eq_datacl_checks.R` | Phase 5 data-cluster runs on the equal-contamination data |

## Methods and tool behaviour

| Check | Question it answered |
| --- | --- |
| `04l_method_helpers_check.R` | Do the memory-saving method helpers give the same results as the stock functions? |
| `04m_osca_filter_check.R` | Why does the OSCA 10% filter remove planted class A genes? |
| `04n_decontx_timing.R` | How long does DecontX take per sample? |
| `04o_pool24_hb_soup_check.R` | Why does marker-guided SoupX overestimate contamination in pool 24? |
| `04r_soup_window_check.R` | Where is the empty-droplet peak on contaminated data, for the SoupX soup-range sets? |
| `04u_fastcar_feasibility.R`, `04v_fastcar_no_recommendation.R` | Can FastCAR run on these data, and why does its own cutoff recommendation sometimes fail? |
| `04ze_mm_fastcar_profile_identity.R` | Is FastCAR's gene set unchanged by composition mismatch, as predicted? |

## Feasibility checks before a design was frozen

| Check | For |
| --- | --- |
| `04s_mismatch_classes.R` | Phase 4b composition mismatch |
| `04t_cluster_feasibility.R` | Phase 4b data-derived clusters |
| `05a_inputs_check.R`, `05a_s1_posterior_check.R`, `05a_test_set_check.R`, `05a_tal1_inputs_check.R` | Phase 5 diagnostic |

## Run safeguards and regression checks

These guard against code changes altering earlier results; they have no scientific content of their own.

| Check | What it guards |
| --- | --- |
| `04p_method_file_guard_check.R` | Method files are read for the right group |
| `04q_method_results_complete.R` | Every method result exists before scoring |
| `04y_refactor_regression.R` | A code refactor left all outputs unchanged |
| `04zf_step8_de_completeness.py` | Stress-test DE outputs are complete before scoring |
| `04zg_step8_regression_compare.sh` | Re-run Phase 4 DE outputs are byte-identical to the stored ones |
| `04zh_step8_null_rownames_diag.R`, `04zi_step8_null_guard_controls.R` | Diagnosis and controls for a stop in the null re-run |
| `04zj_eqcp_regression_compare.py` | Regression check before the common-profile control |

## Run summaries (Python, standard library only)

| Script | Summarises |
| --- | --- |
| `04w_fastcar_step3_summary.py` | FastCAR runs |
| `04za_eq_step6cd_summary.py` | Equal-contamination runs |
| `04zd_mm_step7cd_summary.py` | Composition-mismatch runs |

## Post hoc analyses (decided after results were known; descriptive only)

| Check | Question it answered |
| --- | --- |
| `04zk_m2_direction_posthoc.R`, `04zk_m2_direction_combine.R` | Under mismatch, do the remaining false differences go up or down in group B? |
| `04zl_soupx_prior_check.R` | How sensitive is SoupX automatic's estimate to its prior? |
| `04zm_dilution_tmm_check.R` | How much does normalisation change the dilution effect? |
| `04zn_review_tables.py` | FastCAR at c = 1, and every method on the seeds where none failed |
| `04zo_var_z_maxsim.R` | How likely is the first known exception by chance? |
| `04zp_tal1_posterior_peaks.R` | What does SoupX's contamination estimate look like on the Phase 3 samples? |

## Reference inputs (tracked data)

| File | Contents |
| --- | --- |
| `04c_splits_primary.csv` | The 36 batch-balanced 5-vs-6 sample splits (output of `04c`) |
| `04k_known_exceptions.csv` | The two Phase 4 simulation checks that narrowly failed, with the policy that governs them |
| `04b_known_exceptions.csv` | The one Phase 4b exception (the policy allows two) |
