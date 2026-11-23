# Decision log

This is a dated record of the project's design decisions: the rules fixed before results were seen, what was run and checked, and what failed. It has two parts. The numbered decisions come first; these are the decisions in force, cited in code and documentation as "decision N". The dated entries follow in chronological order and are cited as "docs/decision_log.md, <date>". Throughout, "author" means the person who directed the work.

Commit identifiers refer to the development repository, which is archived privately and available on request.

**Contents.** On GitHub, the outline button at the top right of this file also lists every heading.

| Part | What it covers |
| --- | --- |
| [Summary](#summary) | Purpose of this log and how it is organised |
| [Where results/ files come from](#where-results-files-come-from) | Which script or step wrote each results folder |
| [Numbered decisions](#numbered-decisions) | The 46 decisions in force, cited elsewhere as "decision N" |
| [26](#2026-09-26)–[27 Sep](#2026-09-27) | Phases 1–3: environment and image, OSCA reproduction, first SoupX comparison |
| [28 Sep](#2026-09-28)–[3 Oct](#2026-10-03) | Phase 4 design: dataset checks 04a–04i and three design reviews |
| [4](#2026-10-04)–[7 Oct](#2026-10-07) | Phase 4 runs: simulation checks, full grid, sensitivity sets, report data pack |
| [10 Oct](#2026-10-10) | Phase 4 addendum: the model-change check |
| 10/11 Oct–[21 Oct](#2026-10-21) | Phase 4b: FastCAR, data-derived clusters, code refactor, equal contamination, composition mismatch, verdicts, matched-error recovery |
| [21 Oct](#2026-10-21) | Phase 5 redesign; follow-ups to the external review of the Phase 4 report |
| [23](#2026-10-23)–[24 Oct](#2026-10-24) | Phase 5: design, development runs and the stop |
| [14](#2026-11-14)–[23 Nov](#2026-11-23) | Repository clean-up for release; image 0.5 |

## Summary

**Purpose.** The project asks whether ambient-RNA correction tools protect differential expression (DE) results when contamination differs between the conditions being compared. This log records how that question was worked through: each decision with its reason, the rules fixed before results were read, what was run and checked, and what failed and how it was handled. It lets a reader trace any result in the reports back to the decision and the check behind it.

**Organisation.**
- *Numbered decisions (1-46)* are the decisions in force, grouped by phase. Code and documentation cite them as "decision N".
- *Dated entries* follow in chronological order, one `##` heading per date and one `###` heading per entry, titled as at the time of writing. They are cited as "docs/decision_log.md, <date>".
- Notes in square brackets, "[Later: ... (date)]", were added afterwards to point to a correction made in a later entry; the text around them is the entry as written.
- "Author" is the person who directed the work. "Pre-specified" means fixed before the relevant results were read; where a rule was fixed after some results were seen, the entry says so (e.g. decision 33).
- Files under `results/` are not in the public repository; the table "Where results/ files come from" below names the script that generates each.

**Timeline.**

| Dates | Phase | What happened |
|---|---|---|
| 2026-09-26 to 09-27 | 1. Environment | Container image `ambient-r` on a pinned Bioconductor release; environment check. |
| 2026-09-27 | 2. OSCA reproduction | Multi-sample DE workflow (OSCA Chapter 5) reproduced; edgeR `legacy = FALSE` chosen (decision 1). |
| 2026-09-27 | 3. SoupX on real data | SoupX vs the OSCA ambient approaches on the Tal1 chimera data; the automatic and Hb-guided estimates disagree on the direction of the contamination gap (decision 2). |
| 2026-09-28 to 10-03 | 4. Design | Dataset checks (04a-04i), base dataset and DE model (2026-09-29), design reviews, design v4 agreed (2026-10-03). |
| 2026-10-03 to 10-10 | 4. Simulation benchmark | Simulation and its checks (04j, 04k), seven methods on 5 seeds x 8 scenarios, scoring, sensitivity sets; Phase 4 complete (2026-10-10). |
| 2026-10-10 to 10-21 | 4b. Stress tests | Design frozen (2026-10-11); FastCAR, data-derived clusters, equal contamination, composition mismatch, null runs, verdict table (2026-10-16), matched-error recovery; all computation complete (2026-10-21). |
| 2026-10-21 to 10-24 | 5. Diagnostic | Question revised (2026-10-21); design frozen (2026-10-23); development inputs and candidate signals; stopped by the early-stop rule (2026-10-24). |
| 2026-10-24 | 6. Plan revised | Second base dataset first; dengue check optional; repository clean-up (decision 46). |
| 2026-11-14 | 6.3. Repository clean-up | Public snapshot; project-root marker; end-to-end reproduction script for one seed. |

**Key decisions.**
- *Benchmark design (decisions 9-19).* Eleven EmbryoAtlasData samples (E8.0-E8.5) split into fake groups of 5 and 6, balanced on stage and batch; DE with `~ stage + batch + group`; known DE planted by binomial thinning in four tested cell types; contamination added as extra soup per droplet (own soup plus a lysed erythroid profile) at fractions f 0.02-0.20 and native-ambient factor c 1 or 6, in group B only.
- *Scoring rules fixed before methods ran (decisions 20, 29, 32).* Primary results: class B false-positive excess without Hb genes (T1) and class C recovery (T2) at c = 6; method comparisons descriptive, as seed means with ranges.
- *Checks and exceptions (decisions 30, 33, 39).* Every simulation layer is checked independently (04k and later 04z checks); at most two listed known exceptions per phase, each reproduced and plausible as chance, with robust tables that leave them out; any further failure stops the work.
- *Stop on failure.* A failing step stops the run; fixes are proposed, approved and logged before any rerun.
- *Phase 4b statements fixed in advance (decisions 38, 40-42),* judged with the combining rule "holds only if every part holds".
- *Phase 5 (decisions 43-45).* A sample-level "can the correction be trusted?" diagnostic, developed on development data with a numeric go / no-go (sensitivity >= 0.70) before any held-out data were generated.

**Key outcomes.**
- Phase 4 (primary grid): every correction removed nearly all of the uncorrected class B excess (at most 3.1% of the uncorrected excess), while both OSCA filters lost class C genes (recovery <= 0.079 vs >= 0.364 for the other methods).
- Phase 4b: corrections worked when the empty-droplet soup matched what entered the cells (M1a, D1 hold) but not under composition mismatch (M2 fails) or between-sample soup differences (E1 fails); FastCAR primary failed F1; M1b was inconclusive.
- Phase 5: the best candidate diagnostic reached 0.659 sensitivity (bootstrap 0.477-0.892) against the 0.70 floor, so the phase stopped in development without generating held-out data.


## Where results/ files come from

Scripts are in `analysis/`, `analysis/checks/` and `scripts/`. "Runner logs" means files written by `scripts/run_steps.sh <steps-file> <log-dir>`: `<tag>.log` (R output), `steps_summary.txt` (one line per step) and `mem_<tag>.log` (written by `scripts/poll_container_memory.sh`, started by `run_steps.sh`). Files named `logs_*.out` are the console output of a `run_steps.sh` run, redirected to that file by the launch command. Settings in the form `KEY=value` are environment variables (passed as step-list entries to `run_steps.sh`).

| results/ path | Generated by | Note |
|---|---|---|
| `00_environment.txt` | `analysis/00_check_environment.R` | |
| `02_osca/` | `analysis/01_osca_reproduction.R` | |
| `03_soupx/` | `analysis/02_soupx_comparison.R` | |
| `checks/` (top-level files) | `analysis/checks/02a_edger_legacy_check.R`, `03a_soupx_profile_check.R`, `03b_soupx_hb_rho_check.R`, `03c_soupx_soup_hb_spread_check.R` | Phase 3 checks write directly into `checks/`. |
| `04_sim/` (`seed<k>/plan.txt`, `seed<k>/<scenario>/`, `null/`, `eqcp_c6_f0.05/`, `base/`) | `analysis/04_sim_plan.R` (plans), `analysis/04_sim_generate.R` (per-sample files), `analysis/04_sim_prepare.R` (`base/`) | Folder set in `analysis/sim_helpers.R` (`SIM$res_dir`). |
| `04_methods/seed<k>/<scenario>/sample<N>.csv` | `analysis/04_methods_sample.R` | Default `CLUSTERS=atlas`. |
| `04_methods/seed<k>/` (`scores.csv`, `scores_by_type.csv`, `summary.txt`, ...) | `analysis/04_methods_de.R` | Defaults (no `SET`, no `RES_DIR`). |
| `04_null/` (incl. `pvalue_hist.png`) | `analysis/04_null.R` | |
| `04_grid/summary/`, `04_grid/figures/` | `analysis/04_grid_summary.R` | Default (no `SET`); F1-F6 as PNG and PDF. |
| `04_grid/steps/seed<k>.txt` | `scripts/make_grid_steps.sh <k>` | Written to stdout, redirected to the file; seeds 3 and 4 with `STOP_ON_FAIL_SCEN=c1_f0.10`. |
| `04_grid/logs/seed<k>/`, `seed3_fix/`, `seed5_fix/` | Runner logs (`scripts/run_steps.sh`) | Step lists `04_grid/steps/seed<k>.txt`, `seed<k>_methods.txt`, `seed1_methods_rest.txt`, `de_grid.txt`; `*_fix/` hold reruns of check summaries. |
| `04_sens/sets.txt` (with `sets.csv`, `class_check.csv`) | `analysis/04_sens_sets.R` | |
| `04_sens/<set>/seed<k>/` | `analysis/04_methods_de.R` with `SET=<set>` | E.g. `regress_default` (defaults, output moved), `safeguard_de04`, `stage_group` (`FORMULA=stage_group`), `soupx_peak` / `soupx_low10` (`SOUPX_IN_DIR`; their per-sample inputs `04_sens/soupx_<variant>/per_sample/` by `analysis/04_soupx_range_sample.R`). |
| `04_sens/<set>/summary/`, `figures/`, `compare/`, `compare_vs_<BASE>/` | `analysis/04_grid_summary.R` (`summary/`, `figures/`) and `analysis/04_sens_compare.R` (`compare*/`), each with `SET=<set>` | `compare_vs_<BASE>/` with `BASE=<base>`. |
| `04_sens/steps/soupx_range.txt` | `scripts/make_soupx_range_steps.sh` | Written to stdout, redirected to the file. The hand-written lists cited in this log (`sets.txt`, `check_04r.txt`, `sets_123.txt`, `soupx_range_de.txt`, `soupx_timing.txt`, `stage_group.txt`, `stage_group_regress.txt`) are tracked in `scripts/chains/04_sens/steps/`; `no_pool24_summary.txt`, `regress_*.txt` and `soupx_range_de_test.txt` (fix reruns, regression checks and a test, not cited) are not tracked. |
| `04_sens/logs/<list>/` | Runner logs (`scripts/run_steps.sh`) | One folder per step list in `04_sens/steps/`. |
| `04_addendum/false_calls_by_class/` | `analysis/04_false_calls_by_class.R` | |
| `04_report/` (`data_pack.md`, `csv/`, `figures/`) | `analysis/04_report_pack.R` | `timeline.md` / `.csv` compiled by hand (script header). |
| `04_report/logs/` | Runner logs (`scripts/run_steps.sh`) of `analysis/04_report_de_detail.R` | `rde_s<k>.log`, `mem_rde_s<k>.log`, `steps_summary.txt`; `de_detail_rest.out` is the runner's console output. Step lists `04_report/steps/` (hand-written, tracked in `scripts/chains/04_report/steps/`). The script's own output is under `data/intermediate/04_report/`. |
| `04b_fastcar/<variant>/seed<k>/<scenario>/` | `analysis/04b_fastcar_sample.R` | `VARIANT=primary` / `secondary` / `recommended` / oracle. |
| `04b_fastcar/steps/` | `scripts/make_fastcar_steps.sh` | `3a_seed1.txt`, `3b_seeds2to5.txt`, `3c_oracle.txt`. |
| `04b_fastcar/logs/<list>/`, `logs_3b3c.out` | Runner logs (`scripts/run_steps.sh`) | Step lists in `04b_fastcar/steps/`. |
| `04b_fastcar/step3_summary.txt` | `analysis/checks/04w_fastcar_step3_summary.py` | Stdout redirected to the file. |
| `04b_datacl/seed<k>/<scenario>/sample<N>.csv` | `analysis/04_methods_sample.R` with `CLUSTERS=data` | Default results folder in data mode; Phase 5 mm units also with `S2_OUT=1 RECORD_TOOL_FAILURES=1`. |
| `04b_datacl/steps/` | `scripts/make_datacl_steps.sh` | `4_checks.txt`, `4a_seed1.txt`, `4b_seeds2to5.txt`. |
| `04b_datacl/logs/{4_checks,4a,4b}/`, `logs_4.out`, `logs_4b.out` | Runner logs (`scripts/run_steps.sh`) | `logs/4b/interrupted_2026-10-13/`: partial logs copied by hand before the resume. |
| `04b_eq/steps/6c_methods.txt`, `6d_fastcar.txt` | `scripts/make_eq_steps.sh` | `6a_generate.txt`, `6b_checks.txt`: hand-written, tracked in `scripts/chains/04b_eq/steps/`. |
| `04b_eq/logs/`, `logs_6ab.out`, `logs_6b_rerun.out`, `logs_6cd.out` | Runner logs (`scripts/run_steps.sh`) | `logs/accidental_rerun_2026-10-14/` and `logs/6d/interrupted_2026-10-14/`: archives copied by hand. |
| `04b_eq/step6cd_summary.txt` | `analysis/checks/04za_eq_step6cd_summary.py` | Stdout redirected to the file. |
| `04b_mm/logs/<list>/` (`7b`, `7b_remaining`, `7b_summary_exc`, `diag_04zc_run2`, `7_summary/04ze.log`), `logs_7ab.out`, `logs_7cd.out`, `logs_7b_remaining.out`, `regression/logs`, `regression/logs_guards2` | Runner logs (`scripts/run_steps.sh`) | Step lists from `scripts/make_mm_steps.sh` (`7a`-`7d`); `7b_remaining` run one line at a time via `04b_mm/diag/run_each.sh`; regression logs from `04b_mm/regression/steps.txt`. |
| `04b_mm/step7cd_summary.txt` | `analysis/checks/04zd_mm_step7cd_summary.py` | Stdout redirected to the file. |
| `04b_mm/regression/regen/`, `04b_mm/diag/regen/` | `analysis/04_sim_generate.R` with `OUT_FILE=<path>` | Regenerated files for md5 comparison. |
| `04b_mm/regression/guards_seed1_after_7.0.csv` | `analysis/checks/04y_refactor_regression.R` `MODE=guards SEED=1` | Written as `checks/04b_refactor/guards_seed1.csv`, then moved here by hand. |
| `04b_null/<scenario>/` | `analysis/04b_null_de.R` with `SCENARIO=<scenario>` | |
| `04b_de/<set>/seed<k>/` (`fastcar`, `datacl`, `eq`, `mm_anchor`, `mm_truth`) | `analysis/04_methods_de.R` with `RES_ROOT=results/04b_de SET=<set>` | Settings as in step list `04b_de/steps/8_1_de.txt`. |
| `04b_de/regression/` (`seed<k>/`, `null_f0/`, `compare.txt`, `compare_after_fix.txt`) | `analysis/04_methods_de.R` / `analysis/04b_null_de.R` with `RES_DIR`; comparison files by `analysis/checks/04zg_step8_regression_compare.sh` | Step list `04b_de/steps/8_0_regression.txt`; 04zg stdout redirected, two runs (before and after the rule change). |
| `04b_de/completeness.txt` | `analysis/checks/04zf_step8_de_completeness.py` | Stdout redirected to the file. |
| `04b_de/statements/`, `statements_run.log` | `analysis/04b_statements.R`; `e1_control.csv`, `e1_control_summary.txt` by `analysis/04b_e1_control.R` | `statements_run.log`: console log of `04b_statements.R`, captured by the launch command. |
| `04b_de/posthoc/m2_direction.csv` | `analysis/checks/04zk_m2_direction_posthoc.R` (one run per seed, `SEED=<k> OUTD=<folder>`), then `analysis/checks/04zk_m2_direction_combine.R` (`IN_DIR=<folder>`) | 04zk writes `m2_direction_seed<k>.csv`; the combining script joins seeds 1-5. |
| `04b_de/logs/<list>/` (`8_0`, `8_0_rerun_null`, `8_1`), `logs_8_0.out`, `logs_8_1.out`, `logs_8_1_resume.out` | Runner logs (`scripts/run_steps.sh`) | Step lists in `04b_de/steps/`. |
| `04b_eqcp/steps/` | `scripts/make_eqcp_steps.sh` | `cp0_regression.txt`, `cp_a`-`cp_e` lists. |
| `04b_eqcp/regression/` (`regen/`, `04z_default/`, `null_eq/`, `logs`, `compare.txt`) | `analysis/04_sim_generate.R` (`OUT_FILE`), `analysis/checks/04z_eq_checks.R` (`OUT_DIR`), `analysis/04b_null_de.R` (`RES_DIR`); `compare.txt` by `analysis/checks/04zj_eqcp_regression_compare.py`; logs by `scripts/run_steps.sh` | Settings from `04b_eqcp/steps/cp0_regression.txt`. |
| `04b_eqcp/completeness_with_control.txt` | `analysis/checks/04zf_step8_de_completeness.py` with `WITH_CONTROL=1` | Stdout redirected to the file. |
| `04b_eqcp/logs/<list>`, `logs_chain.out` | Runner logs (`scripts/run_steps.sh`), one folder per list | Launched by `04b_eqcp/run_chain.sh` (tracked in `scripts/chains/`), which runs the `cp_a`-`cp_e` lists in order; `logs_chain.out` is the chain's console output. |
| `04b_matched/` (`cells.csv`, `pooled.csv`, `pairwise.csv`, `diff_vs_none.csv`, `summary.txt`), `check_seed1/`, `refit/` | `analysis/04b_matched_error.R` | `MODE=analyse` (`check_seed1/` with `OUT=`), `MODE=refit` for `refit/`. |
| `04b_matched/logs/<list>` (`e_refit`, `e_analyse`), `logs_chain.out` | Runner logs (`scripts/run_steps.sh`) of `analysis/04b_matched_error.R` | Launched by `04b_matched/run_chain.sh` with step lists `04b_matched/steps/e_refit.txt`, `e_analyse.txt` (all hand-written, tracked in `scripts/chains/04b_matched/`); `logs_chain.out` is the chain's console output. |
| `04b_matched/check_logs/refit_mm_s1.log` | Console output of `analysis/04b_matched_error.R` `MODE=refit SET=mm SEED=1` | Single seed-1 check run before the chain (2026-10-17). |
| `05_dev/mm_datacl/seed<k>/` | `analysis/04_methods_de.R` with `SET=mm_datacl RES_ROOT=results/05_dev` | Step list `05_dev/steps/2_main.txt` (`scripts/make_05_step2_steps.sh`). |
| `05_dev/depth/` | `analysis/05c_unit_depth.R` | |
| `05_dev/3a/`, `05_dev/3b/`, `05_dev/3c/` | `analysis/05c_tables.R`, `analysis/05c_single_signals.R`, `analysis/05c_candidates.R` | One script per folder, in the order listed; `3a_v1_before_eq/`: earlier `05c_tables.R` outputs, kept by hand. |
| `05_dev/steps/` | `scripts/make_05_step2_steps.sh` | Writes `2_checks.txt`, `2_first5.txt`, `2_main.txt`; the other cited lists: hand-written, tracked in `scripts/chains/05_dev/steps/`. |
| `05_dev/logs/<list>/` (`2_main`, `2_rerun_sets`, `3_eq_datacl`) | Runner logs (`scripts/run_steps.sh`) | |
| `checks/04b_datacl/` (`regress.txt`, `repro.txt`, `determinism.txt`) | `analysis/checks/04x_datacl_checks.R` `MODE=<mode>` | Rerun subfolders (`regress/`, `det1/`, `det2/`) by `analysis/04_methods_sample.R` with `OUT_DIR` / `RES_DIR` (`04b_datacl/steps/4_checks.txt`). |
| `checks/04b_refactor/` (`r0/`, `r1/`, `compare.txt`, `guards_seed<k>.csv`, `units.txt`) | `analysis/checks/04y_refactor_regression.R` | `logs/r0/`, `logs/r1/`: runner logs; `logs/r1/failed_2026-10-14/` and `r1/04k_backup/` copied by hand. |
| `checks/04c_design_rank/` (incl. `splits_primary.csv`), `04d_atlas_soup_hb/`, `04e_empty_droplet_rho/` (`atlas_sample<N>.csv`), `04r_soup_window/`, `04s_mismatch_classes/`, `04t_cluster_feasibility/`, `04v_fastcar_no_recommendation/` | `analysis/checks/04c_design_rank_check.R`, `04d_atlas_soup_hb_check.R`, `04e_empty_droplet_rho_check.R`, `04r_soup_window_check.R`, `04s_mismatch_classes.R`, `04t_cluster_feasibility.R`, `04v_fastcar_no_recommendation.R` | One script per folder, in the order listed. |
| `checks/04k_sim_checks/seed<k>/` | `analysis/checks/04k_sim_checks.R` | `<layer>_sample<N>.csv`, `reproduce_*`, `loader_guard_*`, `summary.txt`. |
| `checks/04u_fastcar_feasibility/v2/` | `analysis/checks/04u_fastcar_feasibility.R` | Current version (from commit 04f7362, 2026-10-11). |
| `checks/04u_fastcar_feasibility/` (top-level `seed1_*.csv`, `*_profile.csv`, `run*.out`, `logs*/`) | Earlier versions of `analysis/checks/04u_fastcar_feasibility.R` (commits fc36560 to a63d4e7, 2026-10-10/11) | Those versions wrote to the folder itself; logs are runner logs; step lists `steps.txt`, `steps_test.txt` hand-written, tracked in `scripts/chains/checks/04u_fastcar_feasibility/`. |
| `checks/04z_eq_checks/`, `checks/04z_eqcp_checks/` | `analysis/checks/04z_eq_checks.R` | `04z_eqcp_checks/` with `PROFILE=common`; its `reproduce_list.txt` by `scripts/make_eqcp_steps.sh`. |
| `checks/04zc_mm_comp_diag/`, `04ze_mm_fastcar_profile/`, `04zl_soupx_prior/`, `04zm_dilution_tmm/`, `04zn_review_tables/`, `04zo_var_z_maxsim/`, `04zp_tal1_posterior/` (incl. the `checks/<name>/` of the review follow-ups) | `analysis/checks/04zc_mm_comp_diag.R`, `04ze_mm_fastcar_profile_identity.R`, `04zl_soupx_prior_check.R`, `04zm_dilution_tmm_check.R`, `04zn_review_tables.py`, `04zo_var_z_maxsim.R`, `04zp_tal1_posterior_peaks.R` | One script per folder, in the order listed. |
| `checks/05a_*/` (`05a_inputs`, `05a_s1_posterior`, `05a_tal1`, `05a_test_set`) | `analysis/checks/05a_inputs_check.R`, `05a_s1_posterior_check.R`, `05a_tal1_inputs_check.R`, `05a_test_set_check.R` | |
| `checks/05b_step2/` (`<mode>.txt`, incl. `summary.txt`; `units.csv`) | `analysis/checks/05b_step2_checks.R` `MODE=<mode>` | Rerun subfolders (`reg_*`, `det1`, `det2`, `rerun3`) by `analysis/04_methods_sample.R` / `analysis/05_signals_sample.R` with `OUT_DIR` / `RES_DIR`. |
| `checks/05c_eq_datacl/` | `analysis/checks/05c_eq_datacl_checks.R` | |

### Not generated by a repository script

- **Step lists and chain scripts.** Step lists written by hand (not by a `scripts/make_*_steps.sh` generator) and the chain scripts kept with the results are tracked in `scripts/chains/`, under the path they had in `results/` (`scripts/chains/<path>` was `results/<path>`; see `scripts/chains/README.md`): `04_grid/steps/de_grid.txt`, `seed1_methods_rest.txt`, `seed3_methods.txt`, `seed5_methods.txt` (the last two are the method lines of the generated `seed3.txt` / `seed5.txt`); `04_sens/steps/sets.txt`, `check_04r.txt`, `sets_123.txt`, `soupx_range_de.txt`, `soupx_timing.txt`, `stage_group.txt`, `stage_group_regress.txt`; `04b_eq/steps/6a_generate.txt`, `6b_checks.txt`; `04b_mm/regression/steps.txt`; `04b_mm/diag/steps_7b_remaining.txt` (the lines of `7b_checks.txt` after the failing step); `04b_de/steps/8_0_regression.txt`, `8_1_de.txt`, `8_0_rerun_null.txt` (the `reg_null` line of `8_0_regression.txt`); `04b_matched/steps/e_refit.txt`, `e_analyse.txt`; `04_report/steps/de_detail.txt`, `de_detail_s1.txt`, `de_detail_rest.txt`; `05_dev/steps/2_checks_resume.txt`, `2_main_resume_chk_de.txt`, `2_main_resume_summary.txt`, `2_rerun_sets.txt`, `3_eq_datacl.txt`, `3a_depth.txt`, `3a_tables.txt`, `3b_single.txt`, `3c_candidates.txt`; `checks/04b_refactor/steps/r0.txt`, `r1.txt`, `r1_units_rerun.txt`; `checks/safeguards/steps.txt` (identity checks; its `logs/` are runner logs); `checks/04u_fastcar_feasibility/steps.txt`, `steps_test.txt`. Chain scripts: `04b_eqcp/run_chain.sh` (runs the `cp_a`-`cp_e` lists in order, stopping at the first failing list), `04b_matched/run_chain.sh` (refits, then `MODE=analyse`), `04b_mm/diag/run_each.sh` (one `scripts/run_steps.sh` call per line of `steps_7b_remaining.txt`).
- md5 snapshots taken by hand: `04b_mm/regression/md5_pre7a.txt` (356 files under `04_base` and `04_sim`), `04b_mm/diag/md5_before_diag.txt` (845 files, taken before the 7b diagnosis).
- `checks/04b_refactor/logs/r1/commit.txt`: commit SHA recorded at the start of the R1 run.
- `04_sim/logs/seed1_regen_20261004/`, `04_sim/logs/seeds2-5_planted_20261004/` and `checks/04k_sim_checks/seed1/run_20261004/`: logs of an earlier scratch runner (one `docker run` per step, memory poller per step, stop on first non-zero exit), used before `scripts/run_steps.sh`.
- `05_report/phase5_pack.md`: the Phase 5 report pack, assembled on 2026-10-24 by a one-off script that was not kept. Each table in the pack names the file it was copied from (`results/05_dev/3a`, `3b`, `3c`, `results/checks/05b_step2`, `results/checks/05c_eq_datacl`, `docs/phase5_design.md`, this log), and the pack states that its numbers were copied from those files by the script, not retyped.

## Numbered decisions

Dates in parentheses are the dates on which a decision was logged. Where a group heading gives a date or date range, it applies to every decision in that group unless the decision gives its own date.

### General rules (Phases 2-3)

1. **edgeR method** (2026-09-27). Use edgeR's current default quasi-likelihood method (`legacy = FALSE`), the maintained default in the pinned release and the one `pseudoBulkDGE` uses. Run `legacy = TRUE` once in Phase 4 as a sensitivity check.
2. **Both SoupX estimates** (2026-09-27). Report both SoupX estimates (automatic and marker-guided) in the benchmark, because they disagree on the direction of the contamination gap and there is no ground truth to choose between them.
3. **One heavy step per R process** (2026-09-27). Run each heavy step in its own R process under the 10 GiB container cap, because R keeps freed memory and the Phase 3 SoupX loop peaked within about 0.65 GiB of the cap.
4. **One-pass soup profile** (2026-09-27). Always build the SoupX soup profile with the one-pass helper (`analysis/soupx_helpers.R`) instead of letting SoupX build it from the raw matrix, which needs more than 10 GiB per sample; the result is identical.
5. **Fallback if `adjustCounts` hits the cap** (2026-09-27). Switch to per-cluster `adjustCounts`, reusing the full sample's soup profile and rho; before use, verify that the result is identical to the standard call with `roundToInt = FALSE`.
6. **Packages and image** (standing rules, Phases 2-3). Add packages only when a phase needs them; pin versions; bump the container image tag whenever the image changes; record the change in this log.
7. **Verification scripts** (standing rules, Phases 2-3). Keep every verification script in `analysis/checks/`; these scripts are the evidence for decisions.
8. **Framing of results** (standing rules, Phases 2-3). Frame results honestly: without ground truth, describe differences between methods; do not claim which method is right.

### Phase 4 design (agreed 2026-10-03; details in `docs/phase4_design.md`)

9. **Base dataset** (2026-09-29; agreed in design v4, 2026-10-03). EmbryoAtlasData E8.0 + E8.25 + E8.5: 11 samples, split into fake groups of 5 and 6. Splits are balanced on stage and sequencing batch (36 such splits), with pools 19 and 24 split across groups. Each seed draws its own split. Which side is group B is balanced across seeds: the 6-sample side in seeds 1, 2 and 5, the 5-sample side in seeds 3 and 4.
10. **DE model** (2026-09-29; agreed in design v4, 2026-10-03). `~ stage + batch + group` (6 residual df), `pseudoBulkDGE`, edgeR `legacy = FALSE`, FDR 0.05.
11. **Tested and lysed cell types.** DE is planted in paraxial mesoderm, surface ectoderm, mesenchyme and pharyngeal mesoderm. The lysed type is erythroid, with one profile pooled over all samples; it is never tested.
12. **Planting.** Binomial thinning in cells only: 100 class A genes and up to 35 class C genes per type. Class C is drawn from 3 <= r < 10, so strongly ambient genes with real changes are not tested (a stated limitation).
13. **Contamination model:** absolute extra soup per droplet.
    - Extra soup = 0.5 × the sample's own soup (from its empty-droplet peak) + 0.5 × the erythroid profile.
    - Empty droplets gain k_j × their count. Cells gain Poisson(k_j · c · t_j), where t_j is the sample's typical empty-droplet count.
    - k_j is set so that the median group B cell reaches extra fraction f.
14. **Native-ambient factor c** in {1, 6}:
    - c = 1 means equal capture, a lower bound; run only at f <= 0.10.
    - c = 6 is the Phase 3 SoupX level on Tal1 (a different dataset, so not circular).
    - Grid: f in {0, 0.02, 0.05, 0.10, 0.20}, 8 scenarios × 5 seeds. f = 0.20 is in the full grid only.
15. **Pool 24 (samples 33-35)** has 10-40× more ambient RNA per droplet, but its empty-droplet peak is soup, not debris (check 04h).
    - It stays in the primary set with the same c and is reported separately.
    - Its allocation to groups is recorded per seed and tested in the null.
    - "Without pool 24" (8 samples, `~ stage + group`) is a sensitivity set.
16. **Scoring.**
    - Rho is scored only as the change in the between-group difference relative to f = 0 (the native contamination is unknown, so absolute rho cannot be scored).
    - Class B false positives are reported with and without Hb genes; method comparisons use "without Hb".
    - Filtered genes count as "not called (filtered)", with the same denominators for every method.
17. **Empty default soup range** (fewer than 10k barcodes or 100k UMIs in any group B sample) counts as a tool failure.
    - The whole method × scenario × seed fails.
    - Every average shows its number of failed seeds.
18. **Null pass rule.** Any call at BH 0.05 in at most about 5% of the 40 split × cell-type runs, plus p-value histograms.
19. **Disk.** Store scenarios (about 40 GB) with seeds and draws recorded so that they can be regenerated.

### Added during Steps 4.2-4.4 (2026-10-03 to 2026-10-04)

20. **Planting direction.** Direction is crossed with |log2FC| (half up, half down within each level); fixed before any method ran.
21. **Shared DE function.** One shared function (`analysis/04_de_helpers.R`) for every method. It equals `pseudoBulkDGE` with `legacy = FALSE` (checked on all null runs), and `legacy` can be set for the sensitivity set.
22. **Hb gene sets.** Methods get `^Hb[ab]-` (8 genes, as in Phase 3); the reporting flag for "with / without Hb" also includes Hbq1a and Hbq1b (10 genes).
23. **Class B false positives** are reported as totals and as the excess over the same method's f = 0 run on the same seed.
24. **OSCA filters** (maximum and control-gene) are applied after DE, as in the OSCA book: they only remove genes from the "none" results.
25. **Clusters given to tools.** The tools receive the atlas cell types as clusters (both SoupX estimates and DecontX); this is a best case and is stated as a limitation. DecontX: background = all non-cell droplets, seeded, defaults otherwise.
26. **CellBender** is out of the grid (it needs a GPU); an optional Colab run is to be decided after the grid.
27. **c1_f0.10.** Tools that use the default soup range are scored on seeds 3 and 4 only, because sample 28 has an empty default range in seeds 1, 2 and 5.
28. **Full grid reuse.** Group A at f > 0 reuses each method's f = 0 result (determinism verified for all seven methods).
29. **Recovery criteria** (design section 9): mean FDP <= 0.05; recovery increasing with |log2FC|; recovery at |log2FC| = 2 >= 0.80 (power; for review only); |median directional bias| <= 0.10; no wrong-sign calls.

### Added during Steps 4.4-4.5 (2026-10-05)

30. **Known-exceptions policy** (design section 11). Written after both exceptions were known, before any grid scoring.
    - Allowance: an exception must reproduce identically, be isolated, and be plausible as chance.
    - Cap: the two listed exceptions are the cap; any further exception or a recurring failure stops the work.
    - Robustness: every main table is also given without seed 3 at c1_f0.02 and without seed 5 at c1_f0.10.
    - Reporting: both exceptions are listed with the number of tests per check.
    - The exceptions are listed in `analysis/checks/04k_known_exceptions.csv`; the 04k summary reports a row as KNOWN EXCEPTION only under strict matching.
31. **Composition check limitation.** Its normal approximation understates the tail for low-count genes. The check was not changed after the failure; any future change is to be applied to all five seeds, with both versions reported.
32. **Primary results** (design section 11): T1, class B false-positive excess without Hb, and T2, class C recovery, across f at c = 6; everything else is secondary. Method comparisons are descriptive (no tests between methods). Seed summaries are given as mean [min, max] and n; SE appears in CSVs only, because seeds share samples.
33. **var_z chi-square rule.** Set on 2026-10-05, after exception 1 (seed 3, c1_f0.02, sample 36) had been seen and after the pooled var_z summary for seeds 1-3 had been looked at, but before seeds 4-5 were checked. It is therefore not pre-specified with respect to seeds 1-3. Rule: after seed 5, compute the chi-square of sum(var_z^2) over all group B scenario rows; investigate before scoring if p < 0.01. Result: p = 0.13 (pass). The label was corrected on 2026-10-21 (this log, 2026-10-21); an earlier label had called the rule pre-specified.

### Added during Step 4.6 (2026-10-05 to 2026-10-07)

34. **Sensitivity verdicts** (design section 11; written before any sensitivity run). Each sensitivity set is compared with the primary grid on statements S1-S5. CHANGED = a reversal in the seed mean and in >= 3 of the n seeds; n < 3 = not assessable.
35. **S5 and S4b are reported as pre-specified** (CHANGED in "one per pool" and in "without pool 24"). The explanation via pool 24 at c = 6 is interpretation, not a change to the headline.
36. **SoupX soup-range set.** Group B gets the true window (native window × (1 + k_j), a best case). The 0-10 UMI range is run only where check 04r found it non-empty; elsewhere a failure is recorded.

### Added after Phase 4 (2026-10-10)

37. **Order of work.** Phase 4b now; Phases 5 and 6 deferred (2026-10-11). Phase 5 will use freshly generated held-out data (new seeds from never-used splits, plus at least one scenario family not seen in 4b), because the 4b results will have been read; no Phase 5 constraint shapes 4b.
38. **Phase 4b design frozen** (2026-10-11; `docs/phase4b_design.md`, AGREED). Phase 4b consists of internal stress tests, not external validation. FastCAR is pinned to RUG commit `42b2d34` (0.1.0) in `ambient-r:0.4`. Grid variants: primary 150 / 0.005, secondary 100 / 0.05, recommended at 0.005; an oracle-informed cutoff is run only as a demonstration (not as a best case); FastCAR's inputs are never modified. Judged statements: F1, E1, E2, M1a, M1b, M2, D1 (each holds / fails / inconclusive).
39. **Phase 4b known exceptions** (2026-10-15). Cap of 2 across Phase 4b. Exception 1 = seed 4, mm_w0.25_c6_f0.10, sample 24 (check 04zb); listed in `analysis/checks/04b_known_exceptions.csv` with strict matching. A robust version of every step-8 table is given without that cell.
40. **Step-8 decisions** (2026-10-16, before any step-8 score existed).
    - M1b: the frozen rule is applied literally (the w1.00 step is not assessable, so the result is inconclusive unless the 0.5 -> 0.75 step fails).
    - M2: judged per correction over Phase 4's S2 set (six corrections); overall it fails if any correction fails.
    - E1 / E2: judge the six S2 corrections plus FastCAR primary.
    - A scenario-truth set re-bins planted genes by their true r.
    - Combining parts: a statement holds if and only if every part holds, and fails if any part fails.
    - If E1 fails, the common-profile control runs before step 9.
41. **Common-profile control** (2026-10-17). s-bar = the mean of the normalised per-sample peak-window soup profiles (not pooled raw counts, which pool 24 would dominate). The control is descriptive; E1 stays judged on eq_null only.
42. **E fixed before any refit** (2026-10-17). Every cell is refitted (the stored detail keeps only genes at FDR <= 0.10) and verified md5-identical to the stored scores. Targets 0.01 / 0.05 / 0.10; an unattainable target is never interpolated. Results are pooled over the 4 types only if all attain the target. Paired differences vs None, as mean [min, max] (n). Descriptive and post hoc.

### Later phases

43. **Phase 5 revised** (2026-10-21, author; this log, 2026-10-21).
    - New question: a "can the correction be trusted?" diagnostic that detects soup-composition mismatch (empty-droplet soup not representing what entered cells) and between-sample soup differences, at sample / comparison level first and gene level second. This replaces the earlier plan of a gene-level score compared against the OSCA filters.
    - Reason: Phase 4b showed that corrections work when the soup matches (S2, D1, E) and fail under mismatch (M2) and under between-sample soup differences (E1 plus the common-profile control).
    - Kept: fresh held-out data, including a mismatch family not seen in 4b; design frozen first; real-data features only; a numeric go / no-go; Tier 2 before any generality claim.
    - Order: the step 9 addendum first, then the Phase 5 design draft (agreed before any code).
    - **Tier 1:** fresh held-out data from the same 11 samples (new seeds, unused splits, an unseen scenario family); the basis for go / no-go.
    - **Tier 2:** a second base dataset run through the same pipeline (>= 8 samples with raw matrices including empty droplets, no real condition difference, several well-populated cell types, a lysable population with distinctive markers); required before any generalisation claim.
    - **Tier 3:** real data without ground truth (Tal1, dengue); face validity only.
44. **Phase 5 design AGREED and frozen** (2026-10-23, author; this log, 2026-10-23; `docs/phase5_design.md`). Open items decided:
    - S1 check = exact default-prior match to SoupX (the flat-prior difference is recorded).
    - Primary CI = percentile cluster bootstrap over the 11 samples (>= 2,000 resamples, seeded), with a 0.60 floor on its lower bound; Wilson interval alongside.
    - E1 pattern descriptive; comparison truth (S2) in one-group scenarios only.
    - Judged corrections: SoupX automatic, SoupX marker-guided, DecontX (data clusters) and OSCA subtraction; FastCAR and the OSCA filters are reported.
    - Family (a): ExE endoderm, with Hb as the only user-supplied markers. Family (b): the partner with the most different soup, lambda 0.75 / 1.
    - 7(a)/(b): specificity on contaminated matched negatives (f = 0 reported).
    - A fresh eq draw; a fresh Tier 1 known-exception cap of 2.
    - S2 uses SoupX automatic only, and is dropped if it adds < 0.05 sensitivity at 0.90 specificity in development.
45. **Phase 5 STOPPED in development** (2026-10-24, author; this log, 2026-10-24).
    - Step 2 built the development inputs (474 signal units; 168 mm + 55 eq data-cluster method units).
    - Step 3 (leave-one-physical-sample-out; rules and candidates logged before each computation): best single signal, S1 bimodality, 0.516; S4 (near-constant tool / depth ratio) and S5 (flags nothing at 0.90 specificity) dropped; best candidate C1 (S1 bimodality OR the tools' capped automatic-minus-Hb disagreement) 0.659 (bootstrap 0.477-0.892) at 0.923 contaminated specificity.
    - The early-stop rule (< 0.70) was triggered. At comparison level, C1 flags 53 / 57 S2 failures, with false alarms on 108 / 191 holds.
    - No Tier 1 data were generated; no rescue was attempted. 7 of the 57 development S2 failures arise without mismatch (c1_f0.02).
    - Next: Phase 6 (revised, decision 46).
46. **Phase 6 revised** (2026-10-24, author; this log, 2026-10-24).
    - 6.1, the main work and first: a second base dataset (Tier 2). Criteria: >= 8 one-condition samples, raw droplets including empties, well-populated cell types, a lysable population with distinctive markers, ideally another tissue or species. Steps: candidate search; feasibility checks in the style of 04a-04i; design frozen before any run, with pre-specified replication statements for S1-S3, M1a, M2, D1 and FastCAR; runs, scoring and a short report.
    - 6.2, optional: a dengue PBMC robustness check.
    - 6.3: repository clean-up (README, license, Zenodo DOI), replacing the earlier Nextflow / CI plan.
    - Dropped: the Phase 5 diagnostic on real data.

## 2026-09-26

### Phase 1, environment setup

**Bioconductor release:** 3.23 (current release; 3.24 is devel, due around October 2026).

**Base image:** `bioconductor/bioconductor_docker:RELEASE_3_23-R-4.6.1` (Docker Hub tag last updated 2026-08-11). Pinned to the full release + R version tag rather than `latest` or `RELEASE_3_23`.

**Project image tag:** `ambient-r:0.1` (built 2026-09-27, see below).

**Packages (Phase 1):** DropletUtils, scran, scuttle, edgeR, MouseGastrulationData, muscat. Versions recorded in the 2026-09-27 entry.

**Decisions:**
- RStudio port bound to 127.0.0.1 only; password read from `RSTUDIO_PASSWORD`; the container runs with the host UID/GID so project files keep host ownership.
- The Dockerfile checks that every package loads after install, because `BiocManager::install()` only warns on failure.

**Failed:** `docker` was not available in the build environment (`command not found`). This blocked the image build, the environment check and RStudio.

**Project folder renamed** from `ambient-de-benchmark` to `ambient_RNA` (git history kept). Paths in `README.md` updated; `scripts/run_rstudio.sh` resolves the project path itself, so it needed no change.

## 2026-09-27

### Phase 1, image build and environment check

**Docker:** now available (engine 27.1.1, API 1.46); `docker run hello-world` succeeded. This clears the 2026-09-26 blocker.

**Image:** `ambient-r:0.1` built from `bioconductor/bioconductor_docker:RELEASE_3_23-R-4.6.1` (image ID `ad2eda33bb88`, 5.86 GB). The package load check in the Dockerfile passed.

**Environment check** (`analysis/00_check_environment.R`, output in `results/00_environment.txt`): R 4.6.1 (2026-06-24), Bioconductor 3.23.

| Package | Version |
|---|---|
| DropletUtils | 1.32.0 |
| scran | 1.40.0 |
| scuttle | 1.22.0 |
| edgeR | 4.10.5 |
| MouseGastrulationData | 1.26.0 |
| muscat | 1.26.0 |

**Warning during build (not fixed):** `glmmTMB` 1.1.14 (a muscat dependency) was built against `TMB` 1.9.21, but the image has `TMB` 1.9.25 ("package version mismatch ... re-install glmmTMB from source"). Does not affect loading. May matter if a later phase uses muscat's mixed-model DE (`mm_dream`/`glmmTMB`); if so, reinstall glmmTMB from source in the Dockerfile and bump the image to `0.2`.

**RStudio:** started with `scripts/run_rstudio.sh`; login at http://localhost:8787 works and `library(DropletUtils)` loads.

**Phase 1 complete.** Docker works, `ambient-r:0.1` is built and passes the environment check, RStudio runs from the image. Open item carried forward: the glmmTMB/TMB version-mismatch warning.

### Phase 2, reproduce OSCA multi-sample Chapter 5

**Goal:** reproduce "Problems with ambient RNA" (OSCA multi-sample, Bioc 3.13 book, <https://bioconductor.org/books/3.13/OSCA.multisample/ambient-problems.html>) with the same dataset (Tal1 chimera, `MouseGastrulationData`) and parameters. Reproduction only; no SoupX/DecontX.

**Packages:** the chapter uses MouseGastrulationData, scuttle, scran, DropletUtils and edgeR (limma via edgeR); BiocStyle/rebook are book tooling only. All are in `ambient-r:0.1`, and every function the chapter calls still exists (`controlAmbience` now wraps `ambientContribNegative`). **No image change; still `ambient-r:0.1`.** The book ran R 4.1.0 / Bioc 3.13 (edgeR 3.34.0, scran 1.20.0, DropletUtils 1.12.0); this project runs R 4.6.1 / Bioc 3.23 (edgeR 4.10.5, scran 1.40.0, DropletUtils 1.32.0).

**Data cache:** ExperimentHub downloads persist in `data/cache` (git-ignored) via `EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache` (the project's `data/cache` inside the container).
- Added as `-e` to `scripts/run_rstudio.sh`; rocker's `init_set_env.sh` copies container variables into `Renviron.site`, so RStudio gets it.
- For `Rscript` runs, add `-e EXPERIMENT_HUB_CACHE=...` to the `docker run` command (shown at the top of the script). The script stops if it is unset, so it cannot silently download into the throwaway `/tmp` home.
- First run downloaded 933 MB; a second run loaded everything from cache.

**Script:** `analysis/01_osca_reproduction.R`, seed 20260927. Follows every section of the chapter. One added step not in the book: DE on the ambient-subtracted counts (the book only prints subtracted hemoglobin counts), needed for the "DE after subtraction" output. Outputs in `results/02_osca/` (DE tables before/after each approach, `ambient_contribution.csv`, `genes_removed_10pct_filter.txt`, `hemoglobin_ranks.png`/`.csv`, Fig. 5.1, `summary.txt`).

**Memory:** peak 8.8 GiB (container stats, polled every 5 s), during raw-droplet loading. It completed with only ~2 GiB headroom; the per-sample raw loop is the step to watch if later phases load more data.

**Comparison with the book:**

| Check | Book | This run | Verdict |
|---|---|---|---|
| Hemoglobins among top DEGs before handling | Hbb-bh1, Hbb-y, Hba-x, Hba-a1, Hba-a2 in top 6 | Same 5 in top 6 (Hbb-bh1 #1, Hba-x #2, Hbb-y #3) | Match |
| 10% max-ambient filter | FALSE 1475 / TRUE 15306 / NA 12672 | 1475 / 15306 / 12672 | Match (exact) |
| Hemoglobins gone after 10% filter | none in top list | none left (all removed) | Match |
| Control-gene (Hb) filter | 1388 / 15393 / 12672 | 1388 / 15393 / 12672 | Match (exact) |
| Hemoglobins after subtraction | "several retain strong DE"; Hba-a1/a2 subtracted counts 0,0,365,452 / 0,0,314,329 | Identical subtracted counts; DE: Hba-a1 #3, Hba-a2 #4, Hbb-y #43, Hbb-bs #141 (FDR < 1e-4) | Match |
| Label-specific (pseudoBulkSpecific) | Fdps, Msmo1, Hmgcs1, Idi1 top; Hb p ≥ 0.14 | Same top 4 in order; Hb p ≥ 0.08, FDR ≥ 0.83 | Match |
| Ambient-profile DE | Down 1910 / NotSig 7683 / Up 1645; Hb top 5 | 1856 / 7783 / 1599; same Hb top 5 | Close |
| DE counts before handling | 351 down / 481 up | 262 down / 379 up | Different (explained) |
| DE counts after 10% filter | 317 down / 452 up | 229 / 352 | Different (explained) |
| Erdr1 | #7, p = 2e-289 | #2833, p = 0.12 (same logFC 1.89) | Different (explained) |
| p-value scale | top hits p = 0 | top hits p ≈ 1e-32 | Different (explained) |

**Why the numbers differ:** edgeR 4.0 changed the default of `glmQLFit()` to the new quasi-likelihood method (`legacy = FALSE`). logFCs, filters and contamination estimates are identical to the book; only QL F-tests and p-values change. Checked by refitting the neural crest pseudo-bulk with plain edgeR in the same image (scratch diagnostic, not kept): `legacy = FALSE` gives 262/379; `legacy = TRUE` gives 351 down / 480 up with Erdr1 back at #7 (p = 3e-292), i.e. the book's result. `pseudoBulkDGE()` does not pass `legacy` through, so the script keeps the current default.

**Deprecation warnings (no effect on results):** `aggregateAcrossCells` → `scrapper::aggregateAcrossCells.se`; `sumCountsAcrossFeatures` (inside DropletUtils) → `aggregateAcrossFeatures`; `calcNormFactors` renamed `normLibSizes`. The book's calls were kept for fidelity.

**Failed:** nothing in the reproduction. A first diagnostic attempt passing `legacy=` to `pseudoBulkDGE()` errored (`unused argument`), hence the plain edgeR refit.

**Decision (2026-09-27): edgeR QL method.** The benchmark keeps edgeR's current default, `glmQLFit(legacy = FALSE)` (edgeR 4.10.5 in `ambient-r:0.1`), not the legacy method the OSCA book used (edgeR 3.34.0). Why: it is the maintained default in the pinned release and what `pseudoBulkDGE()` uses; the reproduction showed it changes significance calls but not logFCs, filters or contamination estimates.
- **Phase 4 to-do:** run the DE step once with `legacy = TRUE` as a sensitivity check and report whether conclusions change.

**Follow-ups done:** `scripts/run_rstudio.sh` (cache variable) committed; the `README.md` Rscript command now includes the `EXPERIMENT_HUB_CACHE` flag.

**Phase 2 complete.** The reproduction matches the book on every qualitative pattern; numeric differences are explained by the edgeR QL default.
- **Risk for Phase 3:** memory peaked at 8.8 GiB (raw-droplet loading), ~2 GiB headroom. Loading more data at once may hit the limit. Options: process samples one at a time and save intermediates to `data/`, or provide more memory.

### Phase 3, SoupX comparison (in progress)

**Image `ambient-r:0.2`:** adds SoupX for Phase 3 (count-based ambient correction to compare with the Phase 2 OSCA approaches). Pinned to SoupX 1.6.2 (the build fails on any other version), installed from the Bioc 3.23 container binaries in its own Dockerfile layer. SoupX imports Seurat, so this also added Seurat 5.5.1, SeuratObject 5.4.0 and ~40 CRAN dependencies (image 5.86 → 5.94 GB). Phase 1 package versions unchanged. CRAN dependencies come from P3M `latest`, so they are not date-pinned; versions are recorded instead.

**Script:** `analysis/02_soupx_comparison.R`. SoupX per sample with raw droplets, filtered cells and `celltype.mapped` as clusters; (a) `autoEstCont`, (b) hemoglobin-guided `estimateNonExpressingCells` + `calculateContaminationFraction`; `adjustCounts(roundToInt = TRUE)` (stochastic rounding, fixed seed per sample and method). Same pseudo-bulk edgeR DE as Phase 2; the first three approaches are read from `results/02_osca/`.

**Failed: out of memory on sample 1.** The Rscript container was killed by the kernel OOM killer (exit 137; `anon-rss:10555564kB`) about 3 min in, while building the first SoupChannel. No corrected matrices written. Container memory (5-s polling) went 3.7 → 9.0 → 9.5 GiB; the spike happened between polls, so the 9.5 GiB watchdog did not stop it first. An idle RStudio container (~80 MiB) was the process requesting memory when it ran out, but was not the cause. Cause: the script kept the full per-cell object (`sce.tal1`, all 4 samples) in memory while loading each raw droplet matrix (679k droplets) and building the SoupChannel. Phase 2 freed `sce.tal1` before loading raw data. This is the Phase 2 memory risk realised. Memory available to the container environment was then increased.

**Rerun with memory fixes: out of memory again, sample 1.** Fixes applied to `analysis/02_soupx_comparison.R`: (1) each sample's filtered counts and labels written to `data/intermediate/03_soupx/sample<N>_filtered.rds` and `sce.tal1` freed before the SoupX loop; (2) zero-count droplets dropped before `SoupChannel()` (low-count droplets kept); (3) container cap `--memory=10g --memory-swap=10g` (lowered from a planned 12g to leave headroom for other processes; an idle RStudio container was running).

Killed by the cgroup OOM killer at the 10 GiB cap (exit 137; `anon-rss:10462168kB`), about 80 s into sample 1. Memory from 1-s polling of the container cgroup (`memory.current` / `memory.peak`):

| Stage | Time (UTC) | Memory |
|---|---|---|
| Load `Tal1ChimeraData()` (all 4 samples) | 13:08:50–13:10:02 | peak 9.31 GiB |
| Write per-sample filtered files (full object still loaded) | 13:10:02–13:11:24 | 7.2–9.0 GiB |
| Sample 1 start, after freeing `sce.tal1` | 13:11:36 | 2.66 GiB |
| Sample 1 raw droplets loaded, zero-count dropped (679,262 → 677,860; 1,402 dropped) | 13:11:45 | 5.13 GiB |
| Sample 1 `SoupChannel()` / soup profile | 13:11:45–13:13:04 | climbed to 10.00 GiB cap, killed |

Fix (1) worked (2.7 GiB before raw droplets were loaded); fix (2) barely matters (0.2% of droplets have zero counts). Loading the full dataset peaks at 9.3 GiB before any SoupX work, also close to the cap. Only the four `sample<N>_filtered.rds` files (~100 MB each) were written.

**Finding: stock SoupX needs > 10 GiB for one 679k-droplet Tal1 sample.** Relevant to any method that takes raw droplets. Two costs, both inside SoupX 1.6.2:
1. *Soup profile.* `SoupChannel(tod, toc)` stores the full raw droplet matrix, and `estimateSoup()` computes the profile from `tod[, w]` (all droplets with 0 < UMIs < 100, 677k of 679k here) three times (`rowSums(tod[, w])`, `sum(tod[, w])`, `rowSums(tod[, w])`). Raw matrix plus up to ~2 near-full copies exceeded 10 GiB.
2. *Count correction.* `adjustCounts()` with clusters sums per cluster, then `expandClusters()` redistributes back to cells through large intermediate (triplet) sparse matrices. For sample 1's cells (29,453 genes x 14,751 cells, 48.4M non-zeros, 0.54 GiB as a dgCMatrix), R's own memory (cgroup `anon`) rose from ~4.6 to > 9.6 GiB during one call. Samples 2-4 are similar (13.5-14.3k cells, 44.9-45.6M non-zeros).

Correction to the memory table: the per-second log splits `anon` (R's memory) from `file` (page cache); file cache stayed ≤ 0.15 GiB, so the cgroup figures are essentially R's own memory.

**Fix for cost 1: one-pass soup profile (`analysis/soupx_helpers.R`).** `soup_profile()` computes the same profile as `estimateSoup()` (same droplets, same `est` and `counts`) with one sparse matrix-vector product (raw matrix x 0/1 droplet indicator), so droplet columns are never copied; the raw matrix is then freed. `soupx_channel()` builds `SoupChannel(calcSoupProfile = FALSE)` from the cells, sets the profile with `setSoupProfile()`, and restores the object to what stock SoupX leaves after `estimateSoup()` (`tod` dropped, `nDropUMIs` over all raw droplets). Only `estimateSoup()` reads `tod` or `nDropUMIs` (checked across the SoupX namespace), so everything downstream is SoupX default. The full dataset load (9.3 GiB peak) moved to its own script, `analysis/02a_split_samples.R`; the SoupX run reads its per-sample files. In the loop, the SoupX-auto run is saved, pseudo-bulked and freed before the hemoglobin-guided run starts.

**Check: `analysis/checks/03a_soupx_profile_check.R`** (sample 1, seeded random 100,000 of 677,860 non-empty droplets; 95,526 in the soup range; full sample 1 cells as `toc`). Stock `SoupChannel(calcSoupProfile = TRUE)` vs the helper:

| Comparison | Result |
|---|---|
| Soup profile (`est`, `counts`, gene order) | `identical()` TRUE; max difference 0 |
| Total soup UMIs | 926,860 vs 926,860 |
| `nDropUMIs`, whole SoupChannel object | `identical()` TRUE |
| `autoEstCont` rho | 0.046 vs 0.046 |
| `adjustCounts(roundToInt = TRUE)`, same seed | identical (first run) |

Exact, as expected (the profile is a sum of integer counts). First run completed, cgroup peak 9.98 GiB. A second run reproduced every line up to rho, then was OOM-killed at the 10 GiB cap (exit 137) during the first `adjustCounts()` (peak anon 9.59 GiB, file 0.15 GiB). The check holds both stock and helper objects, so it needs more memory than the main loop; cost 2 is the issue.

**Check: `analysis/checks/02a_edger_legacy_check.R`** (restores the Phase 2 edgeR diagnostic, which had not been kept). Rebuilds the neural crest pseudo-bulk from the per-sample files (matches Phase 2 `de_before.csv`: max |diff| logFC 5e-15, PValue 6e-16) and refits with plain edgeR mirroring `scran:::.pseudo_bulk_edgeR` (scran 1.40.0). `legacy = FALSE` reproduces `pseudoBulkDGE()` exactly (max |diff| PValue 0): 262 down / 379 up, Erdr1 #2833 (p = 0.12). `legacy = TRUE`: 351 down / 480 up, Erdr1 #7 (p = 3.1e-292), top hits p = 0, i.e. the book's result (351 / 481, Erdr1 #7, p = 2e-289). Peak 2.1 GiB anon.

**Memory logging:** `scripts/poll_container_memory.sh <container> <log>` records cgroup `memory.current`, `memory.peak`, and `anon`/`file` from `memory.stat` every second.

**Profile check rerun (lighter version):** `03a_soupx_profile_check.R` now frees each object between the stock and helper `autoEstCont` + `adjustCounts` (stock corrected matrix saved to a temp file, then compared). Completed: every comparison identical, including the rounded corrected counts (same seed); rho 0.046 both. Peak anon 9.24 GiB.

**Full SoupX loop (2026-09-27 13:44–14:00 UTC): completed under the 10 GiB cap, exit 0.** Per-sample memory (cgroup `anon`; file cache ≤ 0.8 GiB) and time:

| Sample | Tomato | Peak anon | Wall time | of which SoupX auto / hemoglobin |
|---|---|---|---|---|
| 1 | TRUE (KO) | 8.86 GiB | 4 min 10 s | 2 min 4 s / 1 min 41 s |
| 2 | TRUE (KO) | 9.31 GiB | 3 min 47 s | 1 min 51 s / 1 min 40 s |
| 3 | FALSE (WT) | 9.30 GiB | 3 min 52 s | 1 min 55 s / 1 min 40 s |
| 4 | FALSE (WT) | 9.35 GiB | 3 min 58 s | 2 min 0 s / 1 min 39 s |

Before the loop: 1.1 GiB. After (DE, 5 s): 8.6 GiB, i.e. freed memory is not returned to the OS quickly. Headroom only ~0.65 GiB, all in `adjustCounts()` (cost 2); per-cluster `adjustCounts` was not needed. Raw loading, zero-count removal and the one-pass soup profile took ~25 s per sample. Raw droplets per sample 674–688k, of which 1.3–1.5k zero-count dropped; 642–647k droplets in the soup range.

**Check: hemoglobin-guided rho (`analysis/checks/03b_soupx_hb_rho_check.R`).** The Hb-guided rho printed as 0.0050 for samples 1 and 2. Unrounded: 0.0049928 and 0.0050035 (95% CI 0.00478–0.00521 and 0.00475–0.00527), so not a floor. Neither the project scripts nor SoupX 1.6.2 has a lower bound, default or fallback: `calculateContaminationFraction()` fits `glm(counts ~ 1, poisson, offset = log(nUMIs * soupFrac))` over the cells `estimateNonExpressingCells()` marks usable, and `setContaminationFraction()` only rejects rho > 0.5 (warns > 0.3). The glm MLE equals sum(Hb in used cells) / sum(nUMIs x soup Hb fraction); recomputed that way it matches SoupX to < 1e-9 relative.

| Sample | Tomato | rho auto | rho Hb | Soup Hb fraction | Hb UMIs in used cells | Expected at rho = 1 | Cells used |
|---|---|---|---|---|---|---|---|
| 1 | TRUE (KO) | 0.049 | 0.00499 | 0.21% (13,153 of 6.30M) | 2,077 | 415,997 | 14,747 of 14,751 |
| 2 | TRUE (KO) | 0.047 | 0.00500 | 0.21% (12,933 of 6.10M) | 1,432 | 286,198 | 10,490 of 13,554 |
| 3 | FALSE (WT) | 0.036 | 0.0461 | 5.63% (300,274 of 5.33M) | 296,015 | 6,424,702 | 8,379 of 13,520 |
| 4 | FALSE (WT) | 0.037 | 0.0476 | 6.09% (371,826 of 6.10M) | 306,413 | 6,438,463 | 8,663 of 14,297 |

Clusters excluded as Hb-expressing: sample 1 Erythroid2/3 (4 cells, 6.0k of 8.1k cell Hb UMIs); sample 2 Erythroid3 (3 cells, 8.7k Hb UMIs), Doublet, ExE mesoderm, Haematoendothelial progenitors; samples 3-4 Erythroid1/2/3, Doublet, Stripped (~10M Hb UMIs, >98% of cell Hb).

Verdict on the hypothesis ("KO ambient has almost no Hb, so the Hb-guided estimate is near zero in KO and much higher in WT"): the pattern is confirmed (KO 0.005 vs WT 0.046–0.048), and KO soup has ~27x less Hb (0.21% vs 5.6–6.1%). But low soup Hb is not by itself what makes rho small (soup Hb fraction is in the denominator, so alone it would raise rho). rho is small in KO because KO cells carry ~10x less Hb than the soup profile predicts at the auto rho (expected at rho = 0.047: ~19.6k Hb UMIs in sample 1's used cells; observed 2,077). In WT the two estimates roughly agree (0.046–0.048 Hb vs 0.036–0.037 auto); in KO they differ ~10x. Samples 1 and 2 matching at 0.0050 is two KO replicates giving similar ratios, not a shared default. The check does not say which KO estimate is right: the Hb estimate there rests on 1.4–2.1k UMIs from genes that make up 0.2% of the soup, and in sample 2 the cluster exclusion also removed three large non-blood clusters.

**Check: soup Hb spread and soup range (`analysis/checks/03c_soupx_soup_hb_spread_check.R`).** Hypothesis: in KO samples a few low-RNA host red blood cells are counted as soup, inflating the soup Hb fraction and pushing the Hb-guided rho down; if so, KO soup Hb should sit in few droplets and rho should rise with a narrower soup range. Each share is compared with a seeded null where each droplet's Hb is Binomial(droplet UMIs, soup Hb fraction).

| Sample | Status | Droplets with any Hb (null) | Top 1% share (null) | Top 10% share (null) | RBC-like droplets* (null) |
|---|---|---|---|---|---|
| 1 | KO | 7,848 (12,585) | 88% (54%) | 100% (100%) | 0 (0) |
| 2 | KO | 7,803 (12,500) | 89% (54%) | 100% (100%) | 0 (0) |
| 3 | WT | 140,185 (160,734) | 2.7% (2.4%) | 26% (26%) | 5 (0) |
| 4 | WT | 145,239 (171,413) | 1.9% (1.9%) | 22% (21%) | 8 (1) |

\* ≥ 5 Hb UMIs and Hb ≥ 50% of the droplet; they carry < 0.02% of soup Hb. The top-10% share is uninformative in KO (only ~1.2% of soup droplets hold any Hb, under the null too).

| Sample | Status | Soup Hb fraction 0-100 → 0-10 UMIs | rho Hb 0-100 → 0-10 | rho Hb 0-10, default cells fixed | rho auto |
|---|---|---|---|---|---|
| 1 | KO | 0.209% → 0.072% | 0.0050 → 0.0135 | 0.0145 | 0.049 |
| 2 | KO | 0.212% → 0.073% | 0.0050 → 0.0145 | 0.0145 | 0.047 |
| 3 | WT | 5.63% → 4.90% | 0.0461 → 0.0530 | 0.0530 | 0.036 |
| 4 | WT | 6.09% → 4.93% | 0.0476 → 0.0568 | 0.0588 | 0.037 |

(0-10 range: 551-556k droplets, 1.76-1.93M soup UMIs.) With 0-10, sample 1 excluded three more clusters (Allantois, Gut, Haematoendothelial progenitors) and sample 4 one more (Blood progenitors 2); holding the default cells fixed gives nearly the same rho, so the rise comes from the soup profile, not the cell selection.

Verdict: partly supported.
- For: KO soup Hb is more clumped than an even spread (88% vs 54% in the top 1% of droplets; 7.8k vs 12.6k droplets with any Hb) and enriched in higher-UMI soup droplets: narrowing to < 10 UMIs cuts the KO soup Hb fraction 2.9x and raises the KO Hb-guided rho 2.7-2.9x. In WT the spread matches the null and the narrower range changes rho by only 15-19%.
- Against "red blood cells": KO soup has no RBC-like droplets (0 in both samples); the data cannot say what these droplets are (debris, cell fragments, or something else).
- It explains only part of the gap: with < 10 UMIs the KO Hb-guided rho (0.014) is still ~3.4x below auto (0.047-0.049), while in WT the Hb-guided rho moves further above auto (0.053-0.057 vs 0.036-0.037).

### Phase 3 summary, SoupX vs OSCA approaches

**Setup.** SoupX 1.6.2 (`ambient-r:0.2`), per sample, raw droplets for the soup profile (0 < UMIs < 100, SoupX default), filtered cells, `celltype.mapped` as clusters. Two contamination estimates: (a) `autoEstCont`, (b) hemoglobin-guided (`estimateNonExpressingCells` + `calculateContaminationFraction`, Hb genes as the non-expressed set). `adjustCounts(roundToInt = TRUE)`, fixed seed per sample and method. DE is Phase 2's model unchanged: neural crest pseudo-bulk, `pseudoBulkDGE`, block on sample pair, tomato+ (Tal1 KO) vs tomato- (WT host), edgeR `glmQLFit(legacy = FALSE)`, FDR ≤ 0.05. Soup profile via `analysis/soupx_helpers.R` (identical to stock `estimateSoup`, check 03a) because stock SoupX does not fit in 10 GiB. Scripts: `02a_split_samples.R`, `02_soupx_comparison.R`; checks 02a, 03a, 03b, 03c. Outputs in `results/03_soupx/` and `results/checks/`.

**Contamination fraction (rho) per sample and method:**

| Sample | Status | rho auto (FWHM range) | rho Hb-guided (95% CI) | Soup Hb fraction | Cells used (Hb) |
|---|---|---|---|---|---|
| 1 | KO | 0.049 (0.010-0.081) | 0.00499 (0.00478-0.00521) | 0.21% | 14,747 of 14,751 |
| 2 | KO | 0.047 (0.010-0.076) | 0.00500 (0.00475-0.00527) | 0.21% | 10,490 of 13,554 |
| 3 | WT | 0.036 (0.021-0.061) | 0.0461 (0.0459-0.0462) | 5.63% | 8,379 of 13,520 |
| 4 | WT | 0.037 (0.018-0.064) | 0.0476 (0.0474-0.0478) | 6.09% | 8,663 of 14,297 |

Count check: no corrected value exceeds the raw value; the fraction of counts removed equals rho for every sample and method; all corrected values are integers.

**The two methods disagree about the contamination gap between conditions.** Auto puts KO slightly above WT (0.047-0.049 vs 0.036-0.037, ~1.3x); Hb-guided puts WT far above KO (0.046-0.048 vs 0.005, ~9.4x). They are close in WT and ~10x apart in KO. Why (checks 03b, 03c):
- No floor or default: Hb-guided rho is sum(Hb in usable cells) / sum(nUMIs x soup Hb fraction); 0.005 in both KO samples is two replicates giving similar ratios.
- KO soup has ~27x less Hb than WT soup (0.21% vs 5.6-6.1%), and KO cells carry ~10x less Hb than that soup profile predicts at the auto rho.
- Part of the KO soup Hb sits in a small set of higher-UMI "soup" droplets: restricting the soup to < 10 UMIs raises the KO Hb-guided rho 2.7-2.9x (to 0.014) but not to the auto level; no RBC-like droplets found. With < 10 UMIs the Hb-guided gap is ~3.9x (WT 0.053-0.057 vs KO 0.014), still opposite in direction to auto.
- In KO the Hb estimate rests on 1.4-2.1k Hb UMIs from genes making up 0.2% of the soup, and cluster exclusion is sensitive (sample 2 drops three large non-blood clusters at the default range).

**Which estimate is correct cannot be settled on this data.** There is no ground-truth contamination fraction; the KO Hb estimate is very sensitive to which droplets count as soup, and autoEstCont's FWHM ranges (e.g. 0.010-0.081 in KO) overlap both. A dataset with known contamination (e.g. species-mixing or spike-in) is needed to decide.

**DE results (neural crest, FDR ≤ 0.05):**

| Approach | Tested | Up | Down | Shared with none | Lost vs none | Gained vs none | Hb genes significant |
|---|---|---|---|---|---|---|---|
| None | 10,650 | 379 | 262 | - | - | - | 7 |
| OSCA 10% filter | 10,370 | 352 | 229 | 581 | 60 | 0 | 0 |
| OSCA subtraction | 10,519 | 446 | 273 | 590 | 51 | 129 | 4 |
| SoupX auto | 10,473 | 347 | 217 | 513 | 128 | 51 | 6 |
| SoupX Hb-guided | 10,507 | 436 | 246 | 566 | 75 | 116 | 3 |

Hemoglobin ranks (1 = top; - = removed or not tested):

| Gene | None | OSCA filter | OSCA subtraction | SoupX auto | SoupX Hb |
|---|---|---|---|---|---|
| Hbb-bh1 | 1 | - | - | 1 | - |
| Hba-x | 2 | - | - | 4 | - |
| Hbb-y | 3 | - | 43 | 2 | - |
| Hba-a1 | 5 | - | 3 | 5 | 3 |
| Hba-a2 | 6 | - | 4 | 6 | 5 |
| Hbb-bs | 18 | - | 141 | 54 | 170 |
| Hbb-bt | 105 | - | - | - | - |

- SoupX auto does not remove the ambient hemoglobin DE; it makes the Hb logFCs more extreme (e.g. Hbb-bh1 -8.1 → -13.4), consistent with assigning more contamination to KO than WT, the opposite of the Hb-based picture.
- SoupX Hb-guided removes Hbb-bh1, Hba-x, Hbb-y and closely tracks OSCA subtraction (Jaccard 0.906 between significant sets; both keep Hba-a1/Hba-a2 in the top 5).
- Genes significant in "none" that the 10% filter drops but SoupX keeps: 19 for auto (mostly Hb genes, plus Cdkn1c, tomato-td, Phlda2), 32 for Hb-guided (Hba-a1/a2, Cdkn1c, tomato-td, Mid1, H19, Dlk1, Hand1, Myl7, Acta2, ...). Genes kept and significant after the filter but lost with SoupX: 87 (auto), 47 (Hb-guided).

**Risks for Phase 4.**
- *Memory margin.* The SoupX loop peaks at 9.35 GiB under the 10 GiB cap: ~0.65 GiB headroom, all taken by `adjustCounts()` (~5 GiB transient for ~14k cells). Larger samples or another method in the same R process will likely hit the cap. Options: per-cluster `adjustCounts` (unrounded result expected identical to stock, needs its own check; rounding sequence would differ), separate containers per method, or more memory. R holds freed memory (8.6 GiB after the loop), so each heavy step should run in its own process.
- *Contamination estimate choice.* The conclusion depends on which SoupX estimate is used, since they disagree on the direction of the gap. Phase 4 should report both and not choose one without ground truth.
- Carried over: the edgeR `legacy = TRUE` sensitivity check (Phase 2 decision) and the glmmTMB/TMB mismatch warning (Phase 1) if muscat mixed models are used.

**Phase 3 complete.**

**Docs updated after Phase 3:** `scripts/run_rstudio.sh` now starts `ambient-r:0.2` (0.1 lacks SoupX). `README.md`: status Phase 3 complete; build and Rscript commands use `ambient-r:0.2`, and the Rscript command has `--memory=10g --memory-swap=10g` plus the cache flag. Project rules record SoupX 1.6.2 in `ambient-r:0.2` and add two Phase 3 rules: run each heavy step in its own R process under the 10 GiB cap, and compute the soup profile in one pass with `analysis/soupx_helpers.R`.

## 2026-09-28

### Phase 4 planning, sample threshold and rho scoring

**Docs added:** `docs/phase0_report.md` and `docs/phase2-3_report.md` (offline copies of the Phase 0 and Phases 2-3 reports; now in `docs/reports/`).

**Decision: base dataset threshold.** The Phase 4 base dataset needs at least 8 comparable samples (4 per fake group) with raw droplet matrices (was "6-8 samples from one condition"). Why: with 2 per group (as in Tal1) the pseudo-bulk test has almost no between-sample variance to estimate, so false-positive rates would not be meaningful; 4 per group makes them measurable, which is the Phase 4 checkpoint. It also leaves room to balance random splits on covariates (e.g. embryo pool, stage, tomato status).

**Decision: how contamination estimates are scored.** The native contamination of the base data is unknown, so no tool's absolute rho can be scored. Phase 4 scores each tool's estimated between-group rho difference against the planted difference (Step 4.5). This tests whether each SoupX estimate (automatic, marker-guided) gets the group difference right; it cannot say which Phase 3 KO value (0.047-0.049 auto vs 0.005 Hb-guided) was true. The Step 4.2 simulation check is worded accordingly: the added contamination matches the intended level (a check of the simulation, not of the tools).

**Documentation fixes:** status-table commits now point to the completing commits (Phase 1 `c566a82`, Phase 2 `106bb67`); the fixed "last commit" hash replaced with `git log --oneline -1`; the documented docker run pattern now includes `--user "$(id -u):$(id -g)" -e HOME=/tmp` as in `README.md`.

### Phase 4, Step 4.1 dataset check (04a), in progress

**Script:** `analysis/checks/04a_dataset_candidates_check.R` (metadata, HEAD sizes, per-sample colData, cell-barcode collision test, verdict per stage; Part B streams raw `.rds` files for their dimensions without loading them). Run in `ambient-r:0.2`, 10 GiB cap, cache flag, memory poller.

**Failed run 1: OOM kill (exit 137) at the 10 GiB cap.** A script bug: the verdict tested `balanced_4v4_splits %in% seq_len(1e9)`, and `%in%` materialises and hashes 1e9 integers (anon 0.9 → 10.4 GiB in 9 s). Fixed to `!is.na(x) & x >= 1`. Also added caps on every length the `.rds` reader reads from the file before allocating (vector 2^40, string 1e6, character vector 1e8, list 1e6), and an unsigned low word for long-vector lengths.

**Failed run 2: every raw read failed (`cannot open the connection`), run still exited 0.** Cause: `MouseGastrulationData` attaches Biobase, whose `cache(expr, dir = ".", prefix = "tmp_R_cache_")` masks ExperimentHub's `cache()`. The first call wrote `tmp_R_cache_eh.RData` (76 bytes) into the project root; later calls loaded it back, replacing `eh` with the string `"EH2895"`, so `gzfile("EH2895")` failed and nothing was downloaded. Found by evaluating the script expression by expression and testing `cache()` after each (broke right after `eh <- ExperimentHub()`; `find("cache")` lists `package:Biobase` first). Fix: `ExperimentHub::cache()` explicitly; Part B now stops if the returned path does not exist and exits with an error if any raw file cannot be read. The stray file was deleted (approved by the author). No other unqualified `cache()` call in `analysis/` or `scripts/`; Phase 2-3 scripts do not call `cache()`. Project rule added: call `ExperimentHub::cache()` explicitly, never bare `cache()`. The reader itself was fine: standalone, Tal1 sample 1 gives 679,262 x 29,453 (`dgTMatrix`, 59.65M non-zeros).

**Run 3:** Tal1 sample 1 is now read first and must give 679,262 droplets or the script stops; it passed. Selected raw files: atlas samples 16, 17, 24, 25, 28, 29, 33-37 and WT chimera 1-10 (21 files, 1.30 GB; download cap 2 GB). **Failed during downloads (exit 1):** atlas sample 25 (`EH2904`, fetch 2920, 81.6 MB) `Transferred a partial file [mghp.osn.xsede.org]: transfer closed with 53162689 bytes remaining`; BiocFileCache removed the partial resource. Three atlas raw files had downloaded before it. Peak anon 0.92 GiB.

**Paused (2026-09-28).** Added a download retry to 04a (after 10, 30 and 60 s, each retry logged; stops if all 3 fail); not yet run. 04a needs a re-run: 3 of the 21 selected raw files are cached (atlas EH2895, EH2896, EH2903), about 1.1 GB remains. 04b (`analysis/checks/04b_pooled_stages_check.R`, pooled adjacent stages: atlas E8.0-E8.5, WT chimera E7.5 + E8.5, and 3-vs-3 single-stage sensitivity sets) has not run; it needs 04a's `raw_dims.csv`. Both scripts committed as work in progress.

## 2026-09-29

### Phase 4, Step 4.1 dataset checks 04a and 04b complete

**04a run 4 (with the download retry): completed, exit 0.** Same selection as run 3 (`RAW_DIMS_SAMPLES="atlas:16,17,24,25,28,29,33,34,35,36,37;wt-chimera:1,...,10"`, `MAX_DOWNLOAD_GB=2`); 25 raw files read (18 downloaded, 1.10 GB; the 3 atlas files from run 3 and Tal1 1-4 were cached). Tal1 sample 1 validation passed (679,262). One download failure: atlas sample 29 (`EH2908`, fetch 2924) `HTTP 500 Internal Server Error`; BiocFileCache removed the resource and the first retry (10 s) succeeded. Peak anon 0.98 GiB. No `tmp_R_cache_*` file written. Script unchanged from `d235d62`; now final.

Raw droplets per sample (`raw_dims.csv`): atlas E8.0-E8.5 498-596k droplets, 20.6-47.1M non-zeros; WT chimera 410-536k droplets, 12.4-26.1M non-zeros; Tal1 674-688k, 54.4-59.7M (Phase 3 peak 8.86-9.35 GiB). Every candidate sample is smaller than Tal1, so Phase 3's per-sample memory is an upper bound. Single-stage verdict unchanged: no stage qualifies (max 6 samples; 0 balanced 4-vs-4 splits anywhere).

**04b (pooled adjacent stages): completed, exit 0.** Script unchanged from `d235d62`; now final. Short run; the memory poller recorded no samples (container exited before the first poll). Atlas E7.0 raw files were not in the 04a selection, so the E7.0 sensitivity set has no droplet counts.

| Set | Samples | < 2,000 clean cells | Cell types >= 50 / >= 100 in every sample | Stage-balanced splits | + covariate | + covariate + pools split | Pools kept together |
|---|---|---|---|---|---|---|---|
| a) atlas E8.0 + E8.25 + E8.5 | 11 (4/3/4) | 0 | 9 / 4 | 108 | 54 | 36 | 0 |
| b) WT chimera E7.5 + E8.5 | 10 (4/6) | 2 (samples 4, 6) | 1 / 0 | 60 | 46 | 10 | 0 |
| sens: atlas E7.0, 3 vs 3 | 6 | 2 (14, 15) | 5 / 5 | 10 | 6 | 6 | 1 (not with covariate) |
| sens: WT chimera E8.5, 3 vs 3 | 6 | 1 (6) | 7 / 2 | 10 | 9 | 3 | 0 |

(Covariate = sequencing batch for atlas, tomato for chimera. Split sizes differ by <= 1, 5 vs 6 for set a and 5 vs 5 for set b; "pools kept" allows <= 2.)

- *Set a (atlas E8.0-E8.5):* 11 samples, all with >= 3,186 clean cells, and 4 cell types with >= 100 cells in every sample (paraxial mesoderm min 176, surface ectoderm 152, mesenchyme 144, pharyngeal mesoderm 119). Stage and sequencing batch are confounded: E8.25 is all batch 2 (3/0), E8.0 and E8.5 are 1/3 each. Pools 19 (24, 25) and 24 (33, 34, 35) cannot be kept in one group under stage balance (0 splits), so pools would be split and handled by blocking.
- *Set b (WT chimera E7.5 + E8.5):* 10 samples, but only mesenchyme reaches >= 50 cells in every sample (min 55, sample 6), none reaches 100. Every pool is one tomato+/tomato- pair, so no split keeps pools together.
- Not decided here: which set becomes the base dataset, and whether 5 vs 6 samples with stage as a covariate (~ stage + group) is acceptable in place of the 4-vs-4 single-stage design.

### Phase 4, Step 4.1 decisions, base dataset and DE model

**Decision 1: base dataset = EmbryoAtlasData E8.0 + E8.25 + E8.5** (samples 16, 33, 34, 35 / 24, 25, 28 / 17, 29, 36, 37; 11 samples, 5 vs 6 fake groups). Splits balanced on stage (per stage the groups differ by <= 1) and on sequencing batch where possible; multi-sample pools 19 (24, 25) and 24 (33, 34, 35) are split across groups, not blocked. Why: no single stage in the atlas or WT chimera data has 8 comparable samples (04a); of the pooled sets, only this one has several well-populated cell types in every sample (4 at >= 100 cells vs 0 for WT chimera E7.5 + E8.5, 04b); no stage-balanced split keeps pools together (04b).

**Decision 2: DE model `~ stage + batch + group`** (chosen over `~ stage + group` because it is full rank and leaves >= 4 residual df; check 04c). Sensitivity: one sample per pool (8 samples, 4 vs 4) with `~ stage + group`, since the batch model leaves only 3 df there.

**Check: `analysis/checks/04c_design_rank_check.R`** (metadata only; output `results/checks/04c_design_rank/`). 72 stage-balanced 5-vs-6 splits with pools split; 36 also batch-balanced (within-batch difference <= 1). In all 72, `~ stage + group` is rank 4 of 4 (7 residual df) and `~ stage + batch + group` full rank, 5 of 5 (6 residual df). One sample per pool: 6 subsets of 8 (one of 33/34/35, one of 24/25), each with 12 stage-balanced 4-vs-4 splits, 6 batch-balanced (36 total); `~ stage + group` 4 df, `~ stage + batch + group` full rank but 3 df. These are sample-level df; a cell type losing a sample in `pseudoBulkDGE()` would have fewer (not expected: every tested type has >= 119 cells per sample).

**Check: `analysis/checks/04d_atlas_soup_hb_check.R`** (one sample per R process, cached files only; output `results/checks/04d_atlas_soup_hb/`). Native soup (0 < UMIs < 100, `soup_profile()`) Hb share (`^Hb[ab]-`, as in Phase 3), and Hb share of erythroid (Erythroid1/2/3) and non-erythroid cells, from the raw columns of the colData cell barcodes; gene names from the atlas `rowdata.rds` by position (the raw .rds has no row names).

| Stage | Samples | Soup Hb | Erythroid cells (share) | Erythroid Hb | Non-erythroid Hb |
|---|---|---|---|---|---|
| E8.0 | 16, 33, 34, 35 | 0.15-0.51% | 234-957 (6.0-21.4%) | 2.4-3.9% | 0.04-0.05% |
| E8.25 | 24, 25, 28 | 0.41-0.66% | 304-615 (7.7-10.3%) | 4.8-7.2% | 0.02-0.03% |
| E8.5 | 17, 29, 36, 37 | 1.8-4.5% | 513-953 (10.0-26.1%) | 18-24% | 0.05-0.13% |

Pooled over the 11 samples: soup Hb 1.59%, erythroid Hb 12.7%. Apart from Hb, the erythroid profile's top genes are ribosomal/housekeeping (Rplp0, Ptma, Rps2, Npm1, Fth1/Ftl1). Validation: raw cell columns equal the processed counts for samples 16 and 33 (the only processed files cached). Peak anon 1.4-3.4 GiB per sample; 7-18 s per sample. Verdict: erythroid is usable as the lysed type (present in every sample, Hb nearly absent from non-erythroid cells, native soup already carries erythroid RNA rising with stage); open questions (small class B set, stage-dependent profile) are in `docs/phase4_design.md`.

**Unplanned download (script error).** The first 04d version loaded cells with `EmbryoAtlasData(type = "processed")`, which downloaded uncached files for samples 16 and 33 (processed counts, reduced dims, size factors; plus the atlas `rowdata.rds`; ~92 MB total) before the run was stopped; the author's instruction was cached files only. Rewritten to use the raw matrix, cached colData and rowdata; the rerun downloaded nothing. The 7 downloaded files were left in `data/cache` (processed counts will likely be needed in Phase 4).

**Design draft:** `docs/phase4_design.md` (not yet agreed). It flags one issue with the planned empty-droplet step: adding extra soup to empty droplets at the same fraction f as cells under-represents it in the soup profile by ~1 / (f + (1 - f) rho); a consistent version needs a native rho (proposed: fixed rho0 = 0.05 with 0.02 / 0.10 sensitivity).

**Paused (2026-09-29).** Next step: review `docs/phase4_design.md`, starting with the empty-droplet open question (constant k, section 7).

## 2026-10-03

### Phase 4, Step 4.1 design review, round 1

**Commit:** the draft was already committed on 2026-09-29 as `e1a65fc` ("Draft Phase 4 design (under review, not agreed)"); not re-committed or amended.

**Decided (with reasons):**
- Base soup per sample (each group B sample's own native soup): keeps each sample's own ambient composition, which differs strongly (soup Hb 0.15-4.5%, 04d; pool 24's ambient level, 04e).
- Erythroid (lysed) profile pooled over all 11 samples: one fixed profile for every split and seed.
- Group B side drawn at random per seed, so group size (5 or 6) is not tied to the contamination direction.
- f = 0.20 in the full grid only, not the first pass.
- Class B size is adequate at w = 0.5 with the drafted thresholds (04f): no change to w or the lysed type.

**Alternative contamination model added to the draft:** "absolute per-droplet" extra soup (Model 2): group B ambient raised by a factor k; each empty droplet gets k x its own count and each cell k x the sample's typical empty count t_j, all from the extra soup. Composition matches by construction; the only assumption is that a cell captures as much ambient as an empty droplet (equal capture). Under that assumption it equals Model 1 with per-cell rho = t_j / L.

**Check: `analysis/checks/04e_empty_droplet_rho_check.R`** (cached files only, one sample per process; peak anon 1.0-1.4 GiB atlas, 2.0-2.2 GiB Tal1). Non-cell barcodes: a 1-10 UMI tail (400-550k barcodes) plus a distinct empty-droplet peak (40-56k droplets). Typical empty count t_j = median UMIs in [mode/2, 2 x mode], mode of the log10-UMI density over non-cell barcodes with 10-999 UMIs. Implied rho = t_j / clean-cell library.
- Atlas: t_j 20-120 UMIs and implied rho medians 0.0009-0.0069 in 8 samples; **pool 24 (33, 34, 35): t_j 516-588 UMIs, implied rho 0.038-0.040** (peak entirely above the SoupX/OSCA soup ranges; 04a's barcode test says separate runs). A fixed 10-99 UMI range gives 14 UMIs there, so it is not a substitute.
- Tal1: implied rho 0.0069-0.0076 in all four samples (no KO/WT gap) vs Phase 3 SoupX auto 0.036-0.049 and Hb-guided 0.005 (KO) / 0.046-0.048 (WT). Implied rho is 5-7x below auto, close to KO Hb-guided. Either cells carry more ambient than empty droplets (implied rho a lower bound) or those estimates are high; not resolved.
- Model 2 at a target f per sample needs k = f/(1-f) x median L / t_j: 1.3-56 at f = 0.05 and up to 266 at f = 0.20 (sample 28, empty droplets would reach ~5,300 UMIs, above the smallest cell). One k for all samples instead gives a ~40-fold range of f across samples.
- Exploratory histograms (atlas 16, 33, 34, 36; Tal1 1) were run from a scratch script, not kept; 04e records the binned counts per sample.

**Check: `analysis/checks/04f_class_sizes_check.R`** (cached files only, one sample per process; peak anon 1.4-2.5 GiB). w = 0.5, per-sample base soup (0 < UMIs < 100), pooled erythroid profile, drafted thresholds, all 72 group B choices (36 batch-balanced splits x 2 sides). Medians: A pool 4,535-4,792; C pool 53-58 (min 49); class B 76-101 (min 70; 64-87 not expressed in the tested type; Hb 6-7). Options computed for comparison only (w = 0.75, 1; base soup from the empty-droplet window): class B medians 73-114. Class B is not only erythroid: it also has yolk-sac / visceral-endoderm genes from the base soup (Ttr, Apoa1, Rbp4, Afp). New open question: ~11-14 class B genes per type also pass the expression filter (e.g. Hbb-bh1, Hba-x) and could be drawn as class C; proposal: draw class C only from 3 <= r < 10 (36-52 genes per type).

**Next:** review the revised draft; first decision is the contamination model (Model 1 fixed rho0 / per-sample k_j / one k), after a tail-vs-peak soup profile check.

### Phase 4, Step 4.1 design review, round 2

**Decided (with reasons):**
- **One contamination model:** absolute per-droplet extra soup with per-sample native rho = c x implied rho (t_j / cell library). Each non-cell barcode gets k_j x its own count and each group B cell k_j x c x t_j, all from q_j; k_j = f/(1-f) x median(L_j) / (c t_j) so the median cell reaches the target f. Why: composition of cells' and empty droplets' ambient matches by construction for any c, and the native-capture uncertainty (implied rho vs Phase 3 SoupX, 5-7x apart) becomes an explicit design factor instead of a hidden assumption.
- **c in {1, 6}.** c = 1 = equal capture (lower bound), only at f <= 0.10 (at f = 0.20 sample 28's typical empty droplet reaches 5,332 UMIs vs its smallest cell 5,086, and every sample's empty-window top exceeds its smallest cell). c = 6 = median (6.3) of the Tal1 ratios of SoupX estimate to implied rho (auto 6.5, 6.5, 4.8, 5.3; WT Hb-guided 6.1, 6.9); KO Hb-guided ratios (0.7) match c ~ 1, so the two levels bracket every Phase 3 estimate. Not calibrated by running SoupX on the base samples (would favour SoupX). Open: c = 6 gives pool 24 a native rho of ~0.23 (5-95% up to ~0.44).
- **Pool 24:** allocation (which group gets 2 of 33/34/35) recorded per seed; the null scenario reports calls by allocation to test whether the 2 : 1 imbalance in native ambient alone causes false positives.
- **Class C from 3 <= r < 10** (36-52 genes per type; plant up to 35). Limitation recorded: strongly ambient genes (r >= 10) with real changes are not tested.

**04e extended** (min cell library per sample; k and typical empty count per sample, f and c; output `k_empty_by_c.csv`). Rerun of all 15 samples: same t_j and implied rho as before; smallest clean-cell library 5,001-5,086 in every atlas sample; no downloads; peak anon <= 2.3 GiB.

**Check: `analysis/checks/04g_tail_vs_peak_check.R`** (cached files only, one sample per process, peak anon <= 2.5 GiB, no downloads). Tail = non-cell barcodes with 1-10 UMIs (424-506k barcodes, 1.0-1.5M UMIs per sample).
- Pearson r of log10(CPM + 1), genes with >= 50 UMIs in tail and peak: tail vs peak 0.963-0.978; tail vs pooled cells 0.976-0.991 (higher in every sample); peak vs cells 0.942-0.973.
- Mixing weight a (tail ~ a x peak + (1 - a) x cells): 0.40-0.77 (median 0.57). SoupX range (0-100) profile: 0.78-0.92 where the peak is inside the range, 0.45-0.58 in pool 24 where it is not.
- Mitochondrial share: tail 2.2-5.2% vs cells 0.6-1.3% (soup-like); Hb share between peak and cells.
- Verdict: the tail is intermediate, roughly half soup-like; not simply barcode errors from cells, not simply small empty droplets. The tools' default soup profile is natively part cell-like (most in pool 24). The simulation adds k_j x n extra soup to tail barcodes too, so the extra part of the tools' soup profile has the right composition (stated simplification). Proposed (open): take the base soup s_j from the empty-droplet peak window rather than the 0-100 range.

**Design draft updated** (`docs/phase4_design.md`, sections 3, 6-12). Not committed.

### Phase 4, Step 4.1 design review, round 3 (pool 24 peak)

**Agreed:** c = 1 / c = 6; rho scored as the change from f = 0. The draft now states that c = 6 comes from the Phase 3 SoupX estimates on Tal1, a different dataset, so there is no circularity.

**Check: `analysis/checks/04h_pool24_peak_check.R`** (cached files only, one sample per process, peak anon <= 2.6 GiB, no downloads). Question: are pool 24's peak droplets (516-588 UMIs, mt 1.3-1.5% vs cells 1.1-1.2%) soup, or cell fragments / debris? Decisive test: for 5,000 peak droplets per sample, LLR of the best cell-type profile vs the pooled peak profile; null = droplets drawn from the pooled peak (soup), control = clean cells downsampled to the same UMIs.
- Pool 24: 14.0 / 17.3 / 19.6% of peak droplets above the null's 99th percentile, vs 99.9-100% of downsampled cells. Other high-depth peaks (29, 36, 37): 9.9-13.2% (cells 81-97%). Low-depth peaks: 4-5% (little power; cells 21-53%).
- Malat1 (nuclear) depleted in pool 24's peak (0.03-0.04% vs cells 0.09%); ExE endoderm markers enriched 3.3-5.3x (1.8-8.5x in 7 of the other 8), erythroid / blood progenitors depleted, as elsewhere. Peak vs cells r = 0.967-0.971 (others 0.930-0.975). Pool 24's three peaks correlate 0.998-0.999 with each other vs 0.952 with other samples (one suspension, three channels).
- Verdict: pool 24's peak is soup at the droplet level, not cell debris. Its low mt share stays unexplained.

**Decided:** base soup s_j from the empty-droplet peak window (agreed in principle, confirmed by 04h); pool 24 stays in the primary set with the same c.

**04c extended:** section 3, without pool 24 (8 samples, 4 vs 4): 12 stage-balanced splits with pool 19 split, all batch-balanced; `~ stage + group` 4 residual df, `~ stage + batch + group` 3 df. Primary and one-per-pool results unchanged on rerun. Proposed as a sensitivity set (pool 24's native rho is ~0.23 at c = 6; still open).

**Committed** as "Phase 4 design v2 (under review)".

### Phase 4, Step 4.1 design v3 (open questions closed)

**Decided (with reasons):**
1. **Pool 24 at c = 6:** c is applied uniformly (pool 24's peak is soup, 04h, so it gets no special c); pool 24 is reported separately; "without pool 24" (8 samples, `~ stage + group`, 4 residual df, 12 splits) stays a sensitivity set. The draft records that the three pool 24 samples look like technical replicates of one suspension (peak correlation 0.998-0.999 vs 0.952 with other samples), which is why they are split across groups.
2. **w = 0.5 fixed**, not a design factor. Class B is large enough at 0.5 (04f), and fixing it keeps the grid at 8 scenarios.
3. **CellBender and DecontX runtime:** decided at Step 4.3. DecontX is timed on one sample before the full grid.
4. **Disk:** store scenarios (about 40 GB for the primary grid) as cells plus all non-zero non-cell droplets. That covers the tools' soup ranges, the empty-droplet peak above 100 UMIs (pool 24) and any tool needing all empty droplets. Seeds and draws are recorded (split, group B side, pool 24 allocation, k_j, planted genes) so scenarios can be regenerated.
5. **Barcode-neighbour test of the tail:** not done; listed as a limitation.

`docs/phase4_design.md` section 12 now lists no blocking open question, only the two items deferred to Step 4.3, plus the stated limitations. Committed as "Phase 4 design v3 (pending final review)". Step 4.2 not started.

### Phase 4, Step 4.1 changes after the v3 review (not committed)

**Check: `analysis/checks/04i_soup_range_check.R`** (cached files only, one sample per process, peak anon <= 1.5 GiB, no downloads). Every non-cell barcode gains round(k_j n), so at high k even n = 1 can leave the default soup ranges (SoupX 0 < UMIs < 100; OSCA `ambientProfileEmpty` <= 100). Per group B sample and scenario (k from 04e):
- Empty: only sample 28 at c = 1, f = 0.10 (k = 118; n = 1 → 119).
- Degenerate (only native n = 1 left): 28 at c = 1, f = 0.05; 16 and 24 at c = 1, f = 0.10. Nothing at c = 6 is empty or degenerate.
- Elsewhere 158-540k barcodes and 1.9-20M UMIs stay in range, but at high k only the low-count tail (native n up to 1-10) plus added soup, so the profile is mostly q_j plus the tail's half-soup-like native profile (04g). SoupX and OSCA counts differ by < 1% except up to 7% (sample 37).
- Proposed rule (awaiting decision): a group B default range with < 10,000 barcodes or < 100,000 UMIs = "tool failure (empty default soup range)" for default-range methods, recorded and counted, excluded from averages, scenario kept; degenerate runs scored and flagged. Reason: a real sample with this much ambient would break the default range the same way; the peak-window SoupX variant shows the correct-range result.

**Draft changes (`docs/phase4_design.md`), from the v3 review:**
1. Soup-range check (04i table, proposed rule) in section 7; per scenario-seed soup-range counts added to the section 9 simulation checks.
2. Hb genes are both class B (6-7 per type) and the markers for SoupX marker-guided and `ambientContribNegative`: class B FPs reported with and without Hb; marker-guided advantage stated as a limitation.
3. Gene filtering: every class B and null gene stays in the denominator for every method; filtered genes count as "not called (filtered)"; number filtered reported per method (section 11).
4. Sensitivity set 3: SoupX with the empty-droplet peak window as its soup range (window recomputed per sample on the simulated data); 0-10 UMIs as a second variant.
5. Each cell's added total ~ Poisson(k_j c t_j) (then multinomial over q_j); f and the planted rho gap defined on the expectation; empty droplets keep round(k_j n).
6. Null pass rule: any call at BH 0.05 in at most ~5% of the 40 split x cell-type runs (<= 2; 3-4 reviewed), plus p-value histograms.
7. Step 4.2 checks raw cell columns == processed counts in all 11 samples (downloads the 9 missing processed files, ~0.4 GB).
8. "Without pool 24": sample 16 is the only E8.0 sample, so the group effect there rests on E8.25 and E8.5 only.

Not committed; awaiting review of the diff and the soup-range rule.

### Phase 4, Step 4.1 complete: design v4 agreed

**Approved (author):** all eight v3-review changes, including the 0.4 GB processed-file download in Step 4.2 and the "without Hb" class B figure for method comparisons.

**Soup-range rule (agreed, with clarification):** a group B default soup range with < 10,000 barcodes or < 100,000 UMIs = tool failure. DE needs every sample, so a failure on any group B sample fails the whole method x scenario x seed. Failures are counted in their own row and excluded from averages; every average shows the number of failed seeds for that scenario, so methods are never compared on different seed subsets without it being visible. Degenerate runs are scored and flagged; scenarios are kept.

**`docs/phase4_design.md` is v4, agreed 2026-10-03.** Committed as "Phase 4 design v4 (agreed)", with 04i. Next: Step 4.2, from the design's "Order of work" (section 9).

### Phase 4, Step 4.2 started: raw vs processed check (04j)

**Check: `analysis/checks/04j_raw_vs_processed_check.R`** (all 11 samples, one per process; downloads the missing processed files, approved).

**Failed on sample 16 (exit 1), a bug in the check, not the data.** Sample 16: raw cell columns equal the processed counts exactly (sum of absolute differences 0; 20,839,744 non-zeros in both; all 6,230 barcodes in the raw matrix; dimensions 29,452 x 6,230 match rowdata x colData), but `gene_order_ok` was FALSE. Cause: the processed .rds (`dgTMatrix`) has no row or column names, like the raw .rds; MouseGastrulationData attaches rowdata and colData by position, so `identical(rownames(proc), rowdata$ENSEMBL)` compared NULL with a vector. The "Using 'localHub=TRUE'" message in the log came from the script's own localHub call; the hub answers HTTP 200. No downloads happened (stopped at the first sample). Stopped per the project rule to stop on failure. Proposed fix: when the processed matrix has no names, record gene/column order as "by position (no names)" instead of FALSE, require only matching dimensions, and keep exact value equality and equal non-zero counts as the pass criteria.

**04j fix (approved) and rerun: all 11 samples pass.** Gene and cell order recorded as "by position". A sample passes only on matching dimensions (processed = rowdata genes x colData cells; raw has the same genes), exactly equal values (sum of absolute differences 0) and equal non-zero counts. Added, at the author's request, a same-gene-metadata check (fail if not): MouseGastrulationData's loader `.getRNAseqData` attaches `rd = "rowdata"` in both its raw and processed branches and nothing else; the hub has exactly one atlas `rowdata.rds` (1.0.0); and the package's own raw object (`EmbryoAtlasData(type = "raw")`) has row names identical, in order, to `rowdata.rds` ENSEMBL. All TRUE in every sample.
- Cells per sample 4,011-7,569 (all colData cells, incl. doublets / stripped), 13.7-26.8M non-zeros; abs diff 0 and equal non-zeros in all.
- Downloads: the 9 missing processed-count files (samples 34, 35, 24, 25, 28, 17, 29, 36, 37); cache 2.3 → 2.6 GB; no retries. Peak anon <= 3.9 GiB; 28-54 s per sample.

### Phase 4, Step 4.2: simulation scripts, seed plans, design change

**Scripts written** (`analysis/sim_helpers.R`, `04_sim_prepare.R`, `04_sim_plan.R`, `04_sim_generate.R`, `analysis/checks/04k_sim_checks.R`). Approved choices: doublets / stripped nuclei get added soup (they stay cells); planting only in clean tested-type cells; scenario files only for group B samples (group A and f = 0 use the planted layer and native non-cell droplets via the loader). Unplanted class C pool genes (3 <= r < 10) are their own null subgroup, "C-pool, not planted", reported separately from class B and other nulls (design sections 8, 11).

**Seeding:** planted layer seeded by (seed, sample) only; each scenario's added soup by (seed, c, f, sample) via rng_seed(), never by run order. 04k regenerates one sample-scenario and one planted file to a temporary file (generator OUT_FILE) and requires identical(). Nesting contamination across f was considered and not adopted: added-count noise is negligible at pseudo-bulk level next to sample and split differences, and nesting would make empty-droplet totals random instead of exactly round(k n) (it also only works within one c).

**04k independence:** recomputes k (from 04e's t and median library, not the plan), expected cell totals, f, rho, the planted rho gap, thinning probabilities (2^-|log2FC|), soup-range counts and flags with its own code; cell barcodes and the clean flag from colData directly; q_j recomputed independently in the summary (base files, 04e windows, colData) and compared with the plan. Shared with `sim_helpers.R`, in a separate environment: file paths (reading only); the SIM constants, compared with 04k's own copies (stops if they differ); `load_sim_sample()`, not trusted but tested against direct readRDS in every scenario and f0 check, because downstream methods will use it.

**Prepare and plan:** prepare passed for all 11 samples (t, window and median library equal 04e; peak anon <= 2.6 GiB) and shared (36 splits; pooled erythroid Hb 12.7%; 6,357-6,691 expressed genes per tested type).

**Design change before any method was run: balanced group B side.** The first plan drew the side independently per seed; all 5 draws put group B on the 6-sample side (runif 0.365, 0.580, 0.064, 0.515, 0.656 with the 6-sample side as side_y in seeds 1 and 3 and as the other side in 2, 4, 5; chance ~1 in 32), tying group size to contamination direction. New rule: group B on the 6-sample side in 3 seeds, 5-sample side in 2; seed 1 kept as a 6-sample seed (its files stay valid); the other two drawn from seeds 2-5 with RNG seed 20261010 → seeds 2 and 5. The plan stream still consumes the old runif() (ignored), so seed 1's plan is identical on all original fields (verified by re-planning seed 1 to a temporary root) and only seeds 2-5 were re-planned. Sample 28 is always on the 6-sample side (E8.25 splits 2 : 1 with pool 19 split), so it is in group B in seeds 1, 2, 5 (3 of 5), and the c = 1, f = 0.10 empty-soup-range failure affects those 3 seeds. Pool 24 has two samples in group B in seeds 1 and 4. Design section 3 updated.

**Seed 1 run stopped: out of memory at c1_f0.10, sample 28** (exit 137, cgroup kill at the 10 GiB cap; peak anon 9.92 GiB). k = 118 for sample 28 (~840M counts to add to its non-cell droplets). Memory rose 0.1 → 3.8 GiB during the draws, then to 7.1 GiB and over the cap while assembling the added-count matrix. The previous step, sample 24 at c1_f0.10 (k = 50, 1,020.8M non-cell counts added), completed at 9.73 GiB, a near miss. Peaks elsewhere: c1_f0.02 <= 4.3 GiB, c1_f0.05 <= 7.6 GiB (sample 28). Cause: `rmultinom_cols()` keeps every chunk's aggregated triplets (16 bytes per non-zero), unlists them (a copy), builds one sparse matrix (sort / convert overhead), and the result is then added to the native non-cell matrix (another copy), all in one process. Completed before the stop (all exit 0): prepare (11 + shared), plan, planted (11), c1_f0.02 and c1_f0.05 (all group B samples), c1_f0.10 samples 33, 34, 24. Realised median clean-cell f matched the target in every completed group B sample (e.g. 0.0999-0.0500-0.0200 vs 0.10-0.05-0.02). Soup-range flags so far: degenerate at c1_f0.05 / 28 and c1_f0.10 / 24 (as 04i predicted). Proposed fix: add the soup in column blocks of non-cell droplets (same RNG stream, so existing files should be reproduced exactly).

**Block-wise fix applied and verified for reproducibility (approved).** `rmultinom_cols()` replaced by `add_multinom_blocks()` (blocks of `SIM$block_counts` = 2e7 added counts, added to the native block and kept). Synthetic test: identical to the old algorithm (values, dims, dimnames, RNG state after) at block sizes 1e5, 3.3e5, 1e7. Real test, regenerating stored files with the new code: c1_f0.02 sample 33 and c1_f0.10 sample 24 identical to the stored files in every slot (cells, non-cell, per-cell added counts, meta, whole object). So seed 1 stays on one code version.

**Resumed run failed again: c1_f0.10 sample 28 OOM (exit 137, peak anon 9.89 GiB).** The block loop climbs slowly to ~3.4 GiB, then 4.2 → 6.5 → 7.6 → 9.9 GiB in the final `do.call(cbind, blocks)` over ~42 sparse blocks, which makes several full-size intermediate copies. For scale (completed files): c1_f0.10 sample 24 non-cell 137.0M non-zeros (1.57 GiB in memory; native 8.9M); c1_f0.05 sample 28 119.3M (1.37 GiB; native 4.7M); c1_f0.02 sample 28 60.1M. Expected for c1_f0.10 sample 28: ~170M non-zeros, ~2 GiB. Stopped per the project rule. Proposed fix: assemble the dgCMatrix slots directly instead of `do.call(cbind, blocks)` (peak about 2x the final matrix plus native data; same matrix).

**Direct-assembly fix (approved) verified, then c1_f0.10 sample 28 completed.** `add_multinom_blocks()` now assembles the result's dgCMatrix slots directly (preallocated i / x, blocks freed as copied, p from block pointers) and runs `validObject(complete = TRUE)`. Synthetic test still identical to the old algorithm. Three regenerations with the new code are identical to the stored files and pass validObject: c1_f0.02 sample 33 (peak generator + compare 2.98 GiB), c1_f0.10 sample 24 (4.62 GiB; old generator alone 9.73 GiB), c1_f0.05 sample 28 (3.94 GiB). **Sample 28, c1_f0.10, new code: peak anon 6.18 GiB, exit 0** (killed at ~9.9 GiB twice before).

**Seed 1 generation complete** (all 8 scenarios; every generator step exit 0). Peaks: other c1_f0.10 <= 6.2 GiB, all c6 scenarios <= 2.4 GiB. Realised median clean-cell f within 0.5% of target in every group B sample. Soup-range flags: empty at c1_f0.10 / 28; degenerate at c1_f0.05 / 28 and c1_f0.10 / 24 (as 04i).

**04k stopped: out of memory checking c1_f0.05 sample 28** (exit 137, peak 9.95 GiB). The scenario check held the native non-cell matrix, the simulated one, their full difference, a drop0() copy, the same for cells, and the loader's output at once; c1_f0.05 samples 24 / 33 / 34 already needed 7-8 GiB. Results before the stop: planted 11/11 pass (max |z| 2.5-3.7, no increases, nothing changed outside planted genes); f0 11/11 pass; c1_f0.02 10/11 pass; c1_f0.05 6/6 checked pass. **One check failure: c1_f0.02 sample 37, cell_var_ratio = 1.058 > 1.05** (all other criteria pass: mean ratio 0.9993, composition max |z| 4.1, realised f 0.02004). A_c comes straight from rpois(); with 4,011 cells the SE of var / mean is sqrt(2 / 4010) = 0.022, so 1.058 is ~2.6 SE. A fixed ±5% band is only ~2.3 SE at this n, so across ~42 scenario x sample tests such failures are expected: a tolerance design flaw in 04k, not a data problem.

**Disk, seed 1 (from the files): 7.2 GB**, not ~15 GB as estimated: base 0.80 GB (11 samples, shared by all seeds), planted 0.46 GB, scenarios 0.50 (c6_f0.02) to 1.8 GB (c1_f0.10); one group B file 140-470 MB. Implies ~36 GB for 5 seeds plus 0.8 GB base, in line with the design's ~40 GB (section 10 unchanged). All files saveRDS default (gzip), e.g. c1_f0.10 sample 24: 137M non-cell non-zeros, 1.57 GiB in memory, 369 MB on disk. Added counts are 87-96% of non-cell non-zeros at c = 1, so storing "added only" would save little there. The cells part (16-27M non-zeros) is the main content duplicated across a sample's 7 scenario files. Storage format unchanged.

**04k fixes (approved), before re-running all of 04k for seed 1.**
1. Memory: the loader's output is compared with the file first and freed; added totals and per-gene sums come from row / column sums of the simulated and native matrices; non-negativity and added non-zeros are counted in column blocks of 20,000; no full difference matrix or drop0() copy.
2. SE-scaled tolerances replace the fixed bands for every stochastic test. Why: the fixed ±5% band on variance / mean was only ~2.3 SE at n ~ 4,000 cells, so chance failures were expected. New: cell mean ratio within 1 ± 4 / sqrt(n mu); variance / mean within 1 ± 4 sqrt(2 / (n - 1) + 1 / (n mu)); composition and thinning max |z| <= qnorm(1 - 0.001 / (2 m)) for m genes (family-wise 0.001; ~4.6 for 270 genes, ~5.2 for 3,000); non-cell ratio within the exact rounding bound 0.5 N / (k sum n); realised median clean-cell f within 4 SE, with the SE from 200 seeded Poisson redraws. Deterministic checks stay exact. The summary adds the distribution of variance-to-mean ratios over all group B scenario rows (mean, range, above vs below 1, sign test, mean z) and flags a consistent lean above 1 even if every row passes.

An editing slip while applying these duplicated a section of 04k; found by the parse check, repaired by removing the duplicate, re-parsed.

**04k re-run for seed 1 (fixed memory, SE-scaled tolerances): all per-sample checks pass; the summary step failed (collation bug).** Per-sample, one process each (peak <= 7.59 GiB, c1_f0.10 sample 28; c1_f0.05 sample 28 5.11 GiB, previously killed at 9.95): planted 11/11, f0 11/11, each of the 7 contaminated scenarios 11/11 (group A: loader returns planted cells + native non-cell exactly; group B: every exact check TRUE: dims / dimnames, base vs colData, own k = plan k, non-cell totals = round(k n), no negatives, loader = file, rho gap and soup-range counts / flags = the generator's record), reproduce planted 16 and c6_f0.10 33: identical.
- Variance / mean of cell added totals over 42 group B rows: mean 1.0036, range 0.962-1.058, 22 above / 20 below 1, mean z 0.19 (SE of mean 0.15), max |z| 2.61 (c1_f0.02 sample 37): no lean above 1.
- Realised median clean-cell f: z -1.56 to 2.22 (mean 0.03).
- Composition max |z|: non-cell 3.53-5.12 (thresholds 5.21-5.40), cells 3.37-4.64; the 5.12 is c6_f0.02 sample 34 (smallest k, 0.089), isolated.
- Planted thinning max |z| 2.49-3.67 (threshold 4.63).
- Soup-range flags: empty only c1_f0.10 / 28; degenerate c1_f0.05 / 28 and c1_f0.10 / 24 (as 04i).

**Summary failed** (exit 1): `rbind` of per-sample rows within a scenario layer, where group A rows (5 columns) and group B rows (~45 columns) differ. Not run: the summary's independent q_j recompute, the flag verification against the expected set, the variance-ratio flag logic and `storage.csv` (the numbers above were collated read-only from the per-sample CSVs). Proposed fix: print group A and group B rows of each layer as separate tables, then re-run `SAMPLE=summary` only.

**Paused (2026-10-03).** Seed 1 generated (all 8 scenarios); per-sample 04k checks pass; the 04k summary step is pending (collation bug). Seeds 2-5 are planned (balanced group B side) but not generated. Next: (1) fix the 04k summary (bind only same-shape rows); (2) re-run the 04k summary only (independent q_j recompute, "empty" flag verification, variance-ratio lean flag, `storage.csv`); (3) code review of the simulation scripts and 04k before the null scenario (design section 9, step 2).

## 2026-10-04

### Phase 4, Step 4.2: 04k summary complete for seed 1

**04k summary fixes.**
1. As planned, each layer is printed as one table per group (`### group A`, `### group B`); only same-shape rows are bound.
2. Found while fixing (1): the storage step had the same mismatch (planted rows carry 5 of the 9 storage columns, group B scenario rows 9); missing columns are now filled with NA.
3. The first re-run failed (exit 1, before any check): `vapply(tl, function(x) x$group[1], "")` gave "values must be length 1", because the two reproduce CSVs have no `group` column. Fix (approved by the author): rows without `group` form their own group, "all".

Before re-running, every per-sample CSV type was listed by column set and mapped to each summary step: 5 types (reproduce: 6 columns, no group; f0: 9; group A scenario: 9; planted: 18; group B scenario: 48). Each layer/group maps to exactly one type; flags and variance ratios read only group B scenario rows; storage reads planted and group B scenario rows. Non-CSV inputs (plan q_j / group_B / pool24 fields, 04e t / lib_median / window, base files, colData) present. The .log files in the folder do not match the summary's file pattern.

**Re-run (SAMPLE=summary, seed 1): exit 0, ALL CHECKS PASS**, peak anon 1.64 GiB, ~40 s. (Corrected later the same day: first reported as 0.86 GiB, which was the memory poller's file-cache column read by mistake; the poller log columns are time, current, peak, anon, file.)
- All 104 per-sample rows pass (planted 11, f0 11, 7 scenarios x 11, 2 reproduce). The 35 FALSE values printed are `scenario_file_exists` for group A rows (7 x 5), as designed.
- q_j recomputed independently (base non-cell droplets in 04e's window, clean erythroid cells from colData): max |own - plan| = 0 for all six group B samples (33, 34, 24, 28, 17, 37). PASS.
- Soup-range flags: empty only at c1_f0.10 / 28 (expected) -> PASS; degenerate c1_f0.05 / 28 and c1_f0.10 / 24, exactly 04i's expectations.
- Variance / mean of cell added totals, 42 group B rows: mean 1.0036, range 0.962-1.058, 22 above / 20 below (sign test p = 0.878), mean z 0.19 (SE 0.15): no lean.
- Storage (storage.csv written): base 797 MB; planted 454 MB; scenarios 501 (c6_f0.02) to 1,827 MB (c1_f0.10); seed 1 total 7,313 MB.

Seed 1 simulation checked. Next: code review of the simulation scripts and 04k before seeds 2-5 and the null scenario (design section 9, step 2).

### Phase 4, Step 4.2: code review fixes (before any method was run)

Review of sim_helpers.R, 04_sim_generate.R and 04_sim_plan.R against the design: core logic agreed (thinning direction, k, extra soup, Poisson cells / exact empties, rho gap, classes, seeding, side balance). Fixes:

**1. Loader bug (fixed).** `load_sim_sample()` fell back to planted cells + native non-cell droplets when a group B scenario file was missing, i.e. returned f = 0 data under a contaminated label. Group membership now comes from the seed's plan: a group B sample in an f > 0 scenario stops if its file is missing; a group A sample stops if a scenario file exists (stale file). New 04k test LAYER=loader_guard redirects H$layer_file for one scenario (c6_f0.10) and restores it: group B sample 33 -> missing path -> "Missing scenario file ..." (pass); group A sample 16 -> existing file -> "Unexpected scenario file ..." (pass). The same redirect on the old loader (HEAD) returned data with no error (scenario_meta NULL), so the test separates old from new. The 04k summary requires guard rows for both groups.

**2. Direction crossed with |log2FC| (design-level fix, before any method was run).** Direction and |log2FC| were shuffled independently, so up / down was not balanced within a fold change: max |up - down| within a type x class x level was 11, 7, 7, 8, 17 in seeds 1-5. Now, within each level, half up / half down; the extra gene of an odd level alternates up, down, ... across levels (A: 34 / 33 / 33 -> 17-17, 17-16, 16-17; C 35: 12 / 12 / 11 -> 6-6, 6-6, 6-5). The plan stops if any type x class x level has |up - down| > 1; the 04k summary recounts it from the plan. Design section 6 updated. Dry run (PLAN_OUT_ROOT, scratch only) for all 5 seeds: groups, split, pool 24, q_j, k and planting RNG seeds identical to the stored plans; class B sets identical; max |up - down| per level 1. The planted genes of the first tested type (paraxial mesoderm) are identical; later types differ (the draw consumes RNG differently), 79-93% of planted genes kept per seed. Seed 1 therefore had to be regenerated (planted + all 7 scenarios) and 04k re-run.

**3. Review questions.**
- a) `ty$lib` = colSums of the per-sample pseudo-bulk (sum over clean type-T cells), so the class B rule, mean over group B of lib_T x 0.1 / 0.9 x q_B >= 10, means >= 10 expected added counts per sample pseudo-bulk at f = 0.10 (not per cell). It approximates the simulation, which adds f / (1 - f) x med_L (the sample's median over all clean cells) per cell, i.e. n_T x f / (1 - f) x med_L x q_j per pseudo-bulk. Ratio expected / planned 0.88-1.06 (mean type-T library vs med_L: mesenchyme 0.93, paraxial 1.03, pharyngeal 1.00, surface ectoderm 0.94). Seed 1, f = 0.10, mean over the 6 group B samples (planned / expected / realised c1, c6), selected genes: mesenchyme Smlr1 10.2 / 9.5 / 10.2, 10.2; Crb3 10.2 / 9.4 / 10.0, 10.0; Fabp3 28.7 / 25.9 / 24.2, 22.2; Hba-x 8,016 / 7,289 / 7,218, 7,327; paraxial Smlr1 10.0 / 10.6 / 10.0, 12.3; Tal1 25.9 / 26.8 / 28.0, 27.5; Hbb-bh1 12,771 / 13,104 / 13,088, 13,066; surface ectoderm Ncf4 10.6 / 9.8 / 7.5, 11.8; Fgg 10.6 / 9.3 / 8.3, 8.0; pharyngeal Prss50 10.2 / 9.9 / 10.0, 9.7. So borderline class B genes get ~9-11 expected added counts per sample pseudo-bulk. Not changed (awaiting decision).
- b) e, each p_T and each q_j sum to 1 (|sum - 1| = 0 in seed 1); the plan now stops otherwise.
- c) Hb flag now ^Hb[ab]- plus Hbq1a / Hbq1b (Hbb-bt, -bs, -bh2, -bh1, -y, Hba-x, -a1, -a2, Hbq1b, Hbq1a; 8 -> 10 genes; Hbs1l, Hbp1, Hbegf not matched). Hb genes in class B unchanged: 7 / 7 / 7 / 6 per type in seed 1 (27 over 4 types in every seed). Hbq1a / Hbq1b are not expressed in any tested type and fall short of the >= 10 added-count rule (Hbq1b r 197-305 but 5.6-7.7 added; Hbq1a 0.2-0.25 added), so they are "null". The marker set given to SoupX / OSCA was not yet defined in code; whether it uses this flag was open.

**Decisions on the review (author, 2026-10-04).**
- Class B rule: kept as is; design section 8 now states it uses the mean type-T pseudo-bulk library as an approximation, with planned added counts 0.88-1.06x what the simulation adds.
- Two Hb sets (design sections 5 and 11): the methods (SoupX marker-guided, `ambientContribNegative`) get `^Hb[ab]-` (8 genes), as in Phase 3, for comparability and because Hbq1a / Hbq1b add negligible counts; the reporting flag for class B FPs "with / without Hb" is the wider 10-gene set (^Hb[ab]- + Hbq1a / Hbq1b). Neither extra gene is class B in any type or seed, so the "without Hb" class B sets are the same under both.

**Re-plan, regeneration and 04k (approved).**
- Re-plan, all 5 seeds (04_sim_plan.R, exit 0): every stored plan.rds is identical() to the scratch dry run above (groups, split, q_j, k, class B sets unchanged; direction crossed).
- Seed 1 regenerated: planted (11 samples) and all 7 scenarios (6 group B samples each), 53 processes, all exit 0. Peak anon 6.10 GiB (c1_f0.10 sample 28; was 6.18), then 4.72 (c1_f0.10 / 24), 3.83 (c1_f0.05 / 28). Realised median clean-cell f within 0.0001 of target. Soup-range flags as before: empty c1_f0.10 / 28; degenerate c1_f0.05 / 28, c1_f0.10 / 24. One step (c1_f0.05 sample 33) took 1,344 s instead of ~60 s because the run was interrupted (the memory poller logged nothing for ~22 min); the file passed every 04k check.
- 04k, all 104 steps (one process each), all exit 0; summary: **ALL CHECKS PASS** (99 per-sample rows, 2 reproduce, 2 loader guard).
  - Planted: max |z| 2.82-3.73 (threshold 4.63); no increases; nothing changed outside the planted genes or in the other direction. This checks the files against the new plan, so the planted files are the re-planned ones (all 53 data files have the regeneration date).
  - Scenarios, 42 group B rows: non-cell composition max |z| 3.53-5.12 (thresholds 5.21-5.40; closest c6_f0.02 / 34, 5.12 vs 5.21, as before), cells 3.37-4.64 (5.10-5.32); median-f z -1.56 to 2.22.
  - Variance / mean of cell added totals: mean 1.0036, range 0.962-1.058, 22 above / 20 below (sign test p = 0.878), mean z 0.19: no lean. Identical to the previous run, as expected: A_c is drawn with the same per-scenario RNG seed after the non-cell draws, whose consumption does not depend on the planted genes.
  - Reproduce (planted 16, c6_f0.10 33): identical. Loader guard: B 33 "Missing ...", A 16 "Unexpected ...": pass.
  - Direction x |log2FC| per type: A 17-17, 17-16, 16-17; C 6-6, 6-6, 6-5: PASS. q_j recompute: PASS. Storage: seed 1 7,313 MB (unchanged to 0.1 MB per layer; planted 454 MB).
  - Peak anon 7.92 GiB (c1_f0.10 sample 28 check; was 7.59).
- **Poller reading error (corrected).** The poller log columns are time, current, peak, anon, file; the runner summaries for these runs had read column 5 (file cache) as anon. All peaks above were recomputed from column 4 of the logs; the earlier 04k summary figure (0.86 GiB) is corrected to 1.64 GiB in its entry.
- Runs used a scratch runner (one docker run per step, poller per step, stop on first non-zero exit); logs in results/04_sim/logs/seed1_regen_20261004/ and results/checks/04k_sim_checks/seed1/run_20261004/.

Seeds 2-5 re-planned but not generated. Next: null scenario (design section 9, step 2).

### Memory-column audit; step runner added to scripts/

**Phase 3 peaks (8.86-9.35 GiB, margin ~0.65 GiB): poller logs not kept, so they cannot be recomputed.** results/03_soupx/ has only outputs, and no log with the poller's header ("time current peak anon file") exists outside the Phase 4 folders; the Phase 3 logs were evidently written outside the project. This log and docs/reports/phase2-3_report.md are therefore left unchanged. The Phase 3 figures are very unlikely to be the file-cache column: the same entry (this log, 2026-09-27, full SoupX loop) reports anon and file separately, with file cache <= 0.8 GiB, which cannot give 8.86-9.35 GiB; and the earlier OOM kills were at kernel anon-rss 10,462,168-10,555,564 kB (KiB), i.e. 9.98-10.07 GiB, consistent with anon reaching the cap. If they were memory.current or memory.peak instead of anon, they include <= 0.8 GiB of file cache, so the stated margin would be conservative (true anon margin >= 0.65 GiB).

**Earlier Phase 4 peaks: correct.** Recomputed from every surviving check log (column 4 = anon): 04a 0.98, 04d 3.43, 04e 2.27, 04f 2.54, 04g 2.54, 04h 2.62, 04i 1.48, 04j 3.85 GiB, matching the figures in this log (04b's log has no samples, as recorded). The column-5 misreading was confined to the seed 1 runner summaries and is corrected in the previous entry.

**Step runner: scripts/run_steps.sh** (from the scratch runner used for seed 1). One container per step under the 10 GiB cap with EXPERIMENT_HUB_CACHE, the memory poller per step, R output and memory logs per step, a one-line summary per step (exit, peak anon from column 4, seconds); stops at the first non-zero exit. Rows recorded as pass = FALSE without an error (04k per-sample) must be read separately. Smoke test from another directory (04k loader_guard sample 33): exit 0, pass.

### Phase 4, Step 4.4 started: shared DE helper and the null scenario

**analysis/04_de_helpers.R** (used by every method and scenario). `pb_sample()`: one sample's pseudo-bulk per tested type (sum of clean cells of the type), from any method's cell matrix, one sample per process. `de_pseudobulk()`: the steps of scran::pseudoBulkDGE()'s edgeR path (scran 1.40.0, edgeR 4.10.5) written out so `legacy` can be passed (pseudoBulkDGE() does not pass it; 02a): filterByExpr(design, group) -> calcNormFactors -> rank check -> estimateDisp -> glmQLFit(robust = TRUE, legacy = FALSE) -> QL F-test on groupB. Returns every gene in input order (tested flag, NA where filtered) and the filtered list, so every method keeps the same denominators (section 11). Primary model ~ stage + batch + group.

**analysis/04_null.R**: native data (no planting, no soup), method none, 10 splits x 4 tested types. Decisions (approved by the author): splits = the first 10 of the seeded permutation used by 04_sim_plan.R (splits 1-5 = seeds 1-5's, checked against the plans); group B as in the seed plans for 1-5 and on the 6-sample side in 2 of splits 6-10 (RNG seed 20261014 -> splits 7, 9), 5 of 10 overall. In the null the B label only flips the sign of logFC, so the pool 24 check records each call's direction relative to the group holding two pool 24 samples, its ambient enrichment (r_native = pooled native soup / p_T, flag >= 10) and Hb (wide flag); design section 9 updated. Added at review: the runs share samples, so summary.txt also reports recurrence of called genes across runs and, for recurring genes, samples always on one side and the most deviant sample per type (descriptive; pass rule unchanged).

**Run (scripts/run_steps.sh, 12 processes, all exit 0).** Pseudo-bulk per sample equal to the pseudo-bulk stored by 04_sim_prepare.R in all 11 (peak anon <= 0.56 GiB, 4-6 s each). DE: 184 s, peak anon 0.88 GiB.
- Integrity: every run equals pseudoBulkDGE() (same tested genes, max |PValue difference| 0); residual df 6 in all 40.
- Genes tested per type (same in every split; filterByExpr depends on the smallest group size, always 5): paraxial 9,473, surface ectoderm 9,919, mesenchyme 9,864, pharyngeal 9,248 (of 29,452).
- **Pass rule: 1 of 40 runs with any call at FDR <= 0.05 -> PASS.** The one call: Acta1, surface ectoderm, split 9 (FDR 0.022, logFC -1.77 in B; lower in the pool-24-heavy group, which is B there; r_native 0.57, not ambient-enriched; not Hb). No gene recurs. Pool-24-heavy group is B in 20 runs (1 with a call), A in 20 (0).
- Smallest FDR per type over splits: paraxial 0.32, surface ectoderm 0.022, mesenchyme 0.48, pharyngeal 0.24.
- P-value histograms (results/04_null/pvalue_hist.png), pooled over the 10 splits: close to uniform, no spike near 0; the first bin (p < 0.05) holds 0.042 / 0.042 / 0.047 / 0.042 of p-values (uniform 0.050), so slightly conservative, as expected for robust QL with 6 residual df; per run 0.024-0.071.
- So the native pool 24 imbalance (two vs one pool 24 sample) produced no ambient-gene false positives with the primary model.

Next (design section 9, step 3): uncontaminated recovery (f = 0 with planted DE, method none).

### Phase 4, Step 4.4: uncontaminated recovery, criteria agreed

**analysis/04_recovery.R** (f = 0, planted DE, method none, 5 seeds x 4 types, primary model). Per sample and seed: pseudo-bulk via load_sim_sample(k, "f0", s) and pb_sample(), required to differ from the native pseudo-bulk only in that sample's thinned genes, never upwards. DE via the shared helper with each seed's own split; recovery, FDP, bias and non-planted calls by type, class (A, C), direction and |log2FC|.

**Criteria (design section 9 gave none; proposed and agreed with the author with three changes before running).** Recovered = called with the planted sign; filtered planted genes are not found; false = non-planted calls + wrong-sign planted calls. Correctness: (1) mean FDP over 20 runs <= 0.05 pass, <= 0.08 review, else fail, pooled FDP reported alongside; (2) recovery strictly increasing 0.5 < 1 < 2 per type, else fail; (4) directional bias sign(planted) x (measured - planted) over tested planted genes (shrinkage is negative for both directions instead of cancelling; changed from the plain difference at review), |median| per type x level <= 0.10 pass, <= 0.20 review, else fail, also per direction; (5) wrong-sign calls 0 pass, else review. Power: (3) recovery at |log2FC| = 2 per type >= 0.80 pass, else review "power, not correctness: the benchmark may be underpowered; revisit the fold-change levels" (changed at review from fail below 0.60). Recorded in design section 9.

**Run plan (approved):** planted layer for seeds 2-5 (44 processes); 04k planted checks on seeds 2-5 (44) plus one reproduce-planted check per seed (4); the 04k summary is not run for seeds 2-5 (it expects scenario and loader-guard rows), planted rows are collated directly; then recovery (55 pseudo-bulk processes + DE). All via scripts/run_steps.sh.

**Seeds 2-5 planted layer (44 processes) and 04k checks (44 planted + 4 reproduce): all exit 0, peak anon 3.80 GiB.** Planted 11/11 pass in every seed; max |z| 2.30-4.00 (threshold 4.63); no increases, nothing changed outside planted genes or in the other direction; base = colData. Reproduce planted (seed 2 / 33, 3 / 28, 4 / 37, 5 / 24): identical. Logs in results/04_sim/logs/seeds2-5_planted_20261004/.

**Recovery run (56 processes, all exit 0; pseudo-bulk peak 0.97 GiB, DE 44 s).** Every pseudo-bulk differed from native only in the sample's thinned genes, never up. 20 runs, residual df 6; genes tested 9,248-9,936 per type; no planted gene filtered (all 135 per type tested). **Overall PASS (correctness PASS, power PASS).**
1. FDP: mean 0.033 (per run 0.000-0.091; pooled 0.034 = 75 false / 2,224 calls) -> PASS. Highest runs: seed 5 pharyngeal 0.091, mesenchyme 0.077, surface ectoderm 0.068.
2. Recovery per type, |log2FC| 0.5 / 1 / 2: mesenchyme 0.50 / 0.96 / 1.00; paraxial 0.47 / 0.96 / 1.00; pharyngeal 0.38 / 0.96 / 0.995; surface ectoderm 0.44 / 0.94 / 1.00 -> increasing in all, PASS. Class A 0.47 / 0.96 / 0.998, class C 0.40 / 0.94 / 1.00; down 0.41 / 0.95 / 0.998, up 0.48 / 0.95 / 1.00.
3. Recovery at 2: 0.995-1.00 -> PASS (power is not limiting at 2; at 0.5 it is ~0.4-0.5, as expected).
4. Directional bias over tested planted genes, |median| per type x level <= 0.025 (max pharyngeal 0.5, -0.025) -> PASS; SD 0.14-0.22; per direction medians -0.008 to 0.010 (all types), largest per type x direction x level surface ectoderm up 2, +0.053. No shrinkage. Over recovered genes only: +0.085 at 0.5 (selection), ~0.01 at 1 and 2.
5. Wrong-direction calls: 0 -> PASS.

**Non-planted calls (75): class B 1, C-pool not planted 0, other null 74.** All 75 are native split differences, not created by planting: in the null run on the same split (null splits 1-5 = seeds 1-5, same group B) every one has the same sign and logFC (max |difference| 0.01) and native p 3e-5 to 8e-4; they were not called in the null because BH with no true positives needs far smaller p, while with ~100 planted true positives per run the BH cut-off rises to p ~ 4-6e-4. This is BH controlling the proportion. Recurring examples: seed 1 Erh (+0.6, all 4 types); seed 5 ribosomal / mitochondrial genes (Rps21, Rpl39, Rpl38, Rps29, Rpl37, Atp5k, Ndufa3, mt-Nd3; ~-0.4 in B, in 3-4 types), a coherent native difference in that split. The one class B call is Hbb-bh1, seed 3, surface ectoderm (+0.89 in B, FDR 0.021; native p 2.2e-4): a native Hb difference between the groups at f = 0, so class B scoring at f > 0 should be read against the f = 0 baseline of the same seed.

Next (design section 9, step 4): small first pass (seed 1; f = 0 and f = 0.10 at c = 1 and c = 6; methods none, OSCA 10% filter, SoupX automatic).

### Phase 4, Step 4.4: small first pass (seed 1; none, OSCA 10% filter, SoupX automatic)

**Design additions (agreed).** Section 11: class B FPs are reported as totals and as the excess over the same method's f = 0 run on the same seed (with and without Hb); f = 0 results per method are informative in themselves (native differences, e.g. Hbb-bh1 in seed 3). Section 9: the OSCA filter is applied after DE (OSCA book, Phase 2), so it can only remove genes from the "none" results, never add calls.

**Scripts.** analysis/04_method_helpers.R (one-pass SoupX soup profile and OSCA ambientProfileEmpty profile from cells + non-cell droplets without binding them; soupx_auto_sample(): soupx_channel() route, autoEstCont(), adjustCounts(roundToInt = TRUE), failures recorded not raised; osca_filter_keep(): ambientContribMaximum(mode = "proportion"), mean over samples <= 0.10). analysis/04_methods_sample.R (one sample x scenario per process: none pseudo-bulk, OSCA profile, SoupX auto pseudo-bulk + rho; clusters = atlas cell types, NA -> "unlabelled"; rounding seed rng_seed(seed, 60, sample), scenario-independent). analysis/04_methods_de.R (DE via the shared helper; scores per method x scenario x type; failures; rho gap; SoupX f = 0 rho vs implied native rho). analysis/checks/04l_method_helpers_check.R.

**Run (scripts/run_steps.sh, 36 processes, all exit 0; peak anon 4.73 GiB, SoupX 48-71 s per sample; DE 126 s).**
- 04l: one-pass profiles identical to soup_profile(cbind(...)) (counts, est, nDropUMIs) and to DropletUtils::ambientProfileEmpty(cbind(...), good.turing = FALSE, round = FALSE) on f0 sample 37 and c6_f0.10 sample 33.
- Determinism: group A pseudo-bulks, OSCA profiles and SoupX rho identical in f0, c1_f0.10 and c6_f0.10.
- SoupX count check: no corrected value above its input, all integer; fraction removed = rho. Only warning: Matrix "giveCsparse is deprecated" from inside SoupX (all 32 runs).
- **Tool failures:** c1_f0.10, sample 28 (group B): 0 droplets in both default ranges -> osca_filter and soupx_auto both fail c1_f0.10 for seed 1 (recorded; scores only for none). Sample 24 degenerate there.

**Results, totals over the 4 tested types (391 class B genes, 364 without Hb; 400 A, 140 C planted).**

| Scenario | Method | B FP (excess) | B FP no Hb | A rec | C rec | wrong sign | mean FDP |
|---|---|---|---|---|---|---|---|
| f0 | none | 0 (0) | 0 | 0.795 | 0.750 | 0 | 0.023 |
| f0 | OSCA filter | 0 (0) | 0 | 0.790 | 0.207 | 0 | 0.028 |
| f0 | SoupX auto | 0 (0) | 0 | 0.802 | 0.757 | 0 | 0.030 |
| c1_f0.10 | none | 337 (337) | 320 | 0.820 | 0.629 | 4 | 0.512 |
| c1_f0.10 | OSCA filter, SoupX auto | tool failure (sample 28) | | | | | |
| c6_f0.10 | none | 334 (334) | 317 | 0.828 | 0.621 | 3 | 0.507 |
| c6_f0.10 | OSCA filter | 0 (0) | 0 | 0.452 | 0.000 | 0 | 0.121 |
| c6_f0.10 | SoupX auto | 1 (1) | 1 | 0.795 | 0.707 | 0 | 0.027 |

- Without correction, f = 0.10 makes 86% of class B genes false positives (FDP ~0.51) and costs class C recovery (0.75 -> 0.62-0.63, 3-4 class C genes called in the wrong direction). c barely matters for "none" (cells get the same expected added counts at any c; c only changes the empty droplets the tools see).
- OSCA 10% filter removes every class B FP but also planted genes: at f0 96 planted genes (C recovery 0.75 -> 0.21), at c6_f0.10 296 of 540 (A 0.45, C 0.00), plus 370 class B; its FDP (0.12) rises because the remaining calls lose true positives while non-class-B null calls stay (25 null calls vs 10 at f0).
- SoupX automatic at c6_f0.10: 1 class B FP (paraxial mesoderm), A and C recovery near f0 (0.795, 0.707), FDP 0.027.
- **Rho gap (SoupX auto):** c6_f0.10 D - D(f0) = 0.0982 vs planted gap 0.0962 (D(f0) = 0.0021; group B rho 0.118-0.154, group A unchanged). c1_f0.10 not scored (failure); its other group B samples' rho was 0.116-0.159.
- **SoupX rho at f = 0 vs implied native rho (t / median library, 04e), report only:** ratio median 6.25, range 1.68-17.0; pool 24 1.68-1.91 (rho 0.064-0.076), other samples 3.8-17.0 (rho 0.016-0.027; sample 28 17.0, implied 0.00094). c is not changed.

Next: full grid (design section 9, step 5) after review. Seeds 2-5 have planted layers but no scenario files.

### Phase 4: OSCA filter check (04m), c1_f0.10 note, Step 4.3 (DecontX, ambient-r:0.3)

**04m: why the OSCA 10% filter removes planted class A genes** (seed 1; analysis/checks/04m_osca_filter_check.R; one light process, 124 s). True ambient share of each planted gene's pseudo-bulk, known from the simulation: native n_T x c x t_j x s_j,g (times p_thin where the gene was thinned, since thinning includes the native share; a first version omitted this and overstated the share in thinned samples, corrected before reporting) plus the exact added counts (scenario minus f0 pseudo-bulk), averaged over the 11 samples like the filter.
- **c6_f0.10:** 156 class A genes removed; 149 have a true mean share > 10%, 7 are removed by the estimate alone. All 140 class C removed, all with true share > 10%. Medians: OSCA estimate 0.089 vs true 0.113 for A (estimate / true 0.87), 0.32 vs 0.41 for C (0.85). **So the class A losses come from true ambient shares above 10%, not from an inflated upper bound:** at c = 6 the total ambient fraction (native c t / L, 0.23 in pool 24, plus f = 0.10 added in group B) puts genes of about average ambient enrichment (r near 1) above 10% of their counts in the 11-sample mean. Top removed A genes: true share 0.30-0.34 overall, 0.50-0.57 in group B, 0.04-0.09 in group A.
- **f0:** the attribution depends on the unobservable c. Class A: 2 removed (upper bound at c = 1 and c = 6). Class C: 94 removed; at c = 1 70 are upper-bound-only and 24 true share > 10%; at c = 6, 86 true and 8 upper bound. OSCA's estimate is ~4x the true share at c = 1 and ~0.7x at c = 6 (medians), i.e. it behaves like an upper bound only if native ambient is low (c near 1).

**c1_f0.10 results come from seeds 3 and 4 only for the default-range tools** (sample 28 is in group B in seeds 1, 2, 5; empty default range). Recorded in design section 7; "none" and DecontX (no UMI range) are scored on all 5.

**Step 4.3: DecontX installed; image ambient-r:0.3.** Dockerfile: celda pinned to 1.28.0 (Bioconductor 3.23; build fails on another version), plus 8 CRAN dependencies (enrichR, MCMCprecision, dbscan, dendextend, ggdendro, pROC, WriteXLS, combinat), all binaries; build 17 s for the new layer, image 5.97 GB. Environment check on 0.3: Bioconductor 3.23, R 4.6.1, DropletUtils 1.32.0, scran 1.40.0, scuttle 1.22.0, edgeR 4.10.5, SoupX 1.6.2, celda 1.28.0; the known glmmTMB / TMB version warning only. Project rules, README.md and scripts/run_rstudio.sh updated to 0.3; scripts/run_steps.sh takes $IMAGE (default ambient-r:0.3).
- **DecontX settings (proposed for the benchmark):** decontX(x = all colData cells, z = atlas cell types (NA -> "unlabelled"), background = all stored non-cell droplets (DecontX uses their row sums as the background profile, no UMI range, so no default-range failure), seed = rng_seed(seed, 62, sample), other arguments default (maxIter 500)). rho = mean contamination over all cells. Corrected counts are non-integer; their pseudo-bulk is rounded.
- **Timing (analysis/checks/04n_decontx_timing.R):** f0 sample 37 (4,011 cells, 6.9M non-cell non-zeros): 60 s, peak 2.47 GiB, mean contamination 0.048 (clean cells 0.025). Worst case c1_f0.10 sample 24 (6,707 cells, 137.0M non-cell non-zeros): 88 s (+10 s load), peak 5.41 GiB, mean contamination 0.140 (clean 0.120), 12.9% of counts removed. No corrected value above its input. Warnings: scuttle deprecation notices (centerSizeFactors / normalizeCounts) from inside celda. Section 10 runtime estimate: about +1-1.5 min per sample, i.e. +11-17 min per scenario-seed.
- **CellBender (proposed, awaiting the author's decision):** leave it out of the grid (it needs a GPU for data of this size, and none is available), with an optional one-off run later on free Google Colab for one scenario-seed, imported and scored like the others; stated as a limitation.

### Phase 4, Step 4.4: all seven methods on seed 1 (f0, c1_f0.10, c6_f0.10)

**Decisions (agreed with the author).**
- CellBender left out of the grid (needs a GPU at this data size), stated as a limitation; an optional one-off Colab run is decided after the grid.
- All three correction tools get the atlas cell types as clusters: best cases (design sections 9, 12).
- Full grid: once determinism holds for every method (it does, below), group A at f > 0 reuses each method's f0 result; only group B samples run per scenario (design sections 9, 10, with the updated runtime estimate, ~18-19 h for the remaining primary grid).
- **OSCA finding (recorded as agreed):** at c = 6 the 10% filter's class A losses are genuine ambient shares above 10% (149 of 156 at c6_f0.10), not estimate inflation; at f = 0 the cause depends on the unobservable c (mostly estimate at c = 1, mostly genuine at c = 6; 04m entry above).

**Scripts:** 04_method_helpers.R (+ osca_control_keep, osca_subtract, soupx_hb_sample, decontx_sample; Hb markers ^Hb[ab]-), 04_methods_sample.R (+ DecontX first with the non-cell droplets, then SoupX marker-guided and automatic; compares SoupX automatic with the previous file), 04_methods_de.R (all seven methods; failures per method; rho gap and f0 rho vs implied for SoupX auto, SoupX Hb and DecontX).

**Run (ambient-r:0.3, scripts/run_steps.sh, 34 processes, all exit 0).** Per sample 99-227 s (mean 177 s), peak 6.30 GiB; DE 193 s.
- SoupX automatic identical to the first pass (ambient-r:0.2) in all 33 sample-scenarios: the image change does not alter results.
- Determinism: group A pseudo-bulks for every method, OSCA profiles and all three tools' rho identical in f0, c1_f0.10, c6_f0.10.
- DecontX: no value above input; removes 4.2-12.3% of counts at f0, 12.2-19.2% in group B at f = 0.10. SoupX Hb always excludes the erythroid clusters (11 / 11 samples) and in 3-5 samples also tested types (Mesenchyme, Paraxial, Pharyngeal, Surface ectoderm), as its rule drops clusters whose Hb exceeds the soup expectation.
- Tool failures: c1_f0.10, sample 28 (empty default ranges): OSCA filter, OSCA control, OSCA subtraction, SoupX auto, SoupX Hb. DecontX (no UMI range) runs there.

**Results, totals over the 4 tested types (391 class B; A 400, C 140 planted):**

| Scenario | Method | B FP (excess) | B no Hb | A rec | C rec | mean FDP | planted filtered |
|---|---|---|---|---|---|---|---|
| f0 | none | 0 (0) | 0 | 0.795 | 0.750 | 0.023 | 0 |
| f0 | OSCA filter | 0 | 0 | 0.790 | 0.207 | 0.028 | 96 |
| f0 | OSCA control | 0 | 0 | 0.700 | 0.129 | 0.034 | 150 |
| f0 | OSCA subtraction | 0 | 0 | 0.797 | 0.614 | 0.024 | 1 |
| f0 | SoupX auto | 0 | 0 | 0.802 | 0.757 | 0.030 | 0 |
| f0 | SoupX Hb | 0 | 0 | 0.800 | 0.743 | 0.023 | 0 |
| f0 | DecontX | 0 | 0 | 0.795 | 0.514 | 0.020 | 20 |
| c1_f0.10 | none | 337 (337) | 320 | 0.820 | 0.629 | 0.512 | 0 |
| c1_f0.10 | DecontX | 3 (3) | 3 | 0.782 | 0.514 | 0.052 | 7 |
| c1_f0.10 | 5 default-range methods | tool failure (28) | | | | | |
| c6_f0.10 | none | 334 (334) | 317 | 0.828 | 0.621 | 0.507 | 0 |
| c6_f0.10 | OSCA filter | 0 | 0 | 0.452 | 0.000 | 0.121 | 296 |
| c6_f0.10 | OSCA control | 0 | 0 | 0.122 | 0.000 | 0.270 | 464 |
| c6_f0.10 | OSCA subtraction | 0 | 0 | 0.743 | 0.386 | 0.025 | 2 |
| c6_f0.10 | SoupX auto | 1 (1) | 1 | 0.795 | 0.707 | 0.027 | 0 |
| c6_f0.10 | SoupX Hb | 2 (2) | 1 | 0.735 | 0.407 | 0.033 | 2 |
| c6_f0.10 | DecontX | 1 (1) | 1 | 0.782 | 0.457 | 0.023 | 15 |

- Every correction removes nearly all class B FPs at f = 0.10 (0-3 of 391 vs 334-337 uncorrected); they differ in what they cost.
- OSCA control-gene filter is the most aggressive: at c6_f0.10 it removes 464 of 540 planted genes (A 0.12), FDP 0.27.
- Class C (real changes in ambient-enriched genes) is where methods differ: SoupX auto keeps 0.71 at c6_f0.10 (0.76 at f0), DecontX 0.46 (0.51 already at f0), SoupX Hb 0.41, OSCA subtraction 0.39, OSCA filters 0.
- **Rho gap (D - D(f0) vs planted gap):** SoupX auto c6 0.098 vs 0.096; SoupX Hb c6 0.147 vs 0.096 (overestimates; pool 24 samples 33 / 34 get 0.31 at c6_f0.10 vs 0.11-0.12 for the others); DecontX c1 0.084 vs 0.105, c6 0.095 vs 0.096.
- **Rho at f0 vs implied native rho (report only):** median ratio SoupX auto 6.25 (1.7-17.0), SoupX Hb 7.60 (1.0-20.1), DecontX 16.2 (3.2-85.0; DecontX rho is a mean over all cells incl. erythroid and doublets).

Next: full primary grid (design section 9, step 5): generate seeds 2-5 scenarios, 04k on them, methods with group A reuse, DE.

### Phase 4: pool 24 Hb soup check (04o); full grid started

**04o: SoupX default-range soup vs peak-window soup, Hb share** (seed 1; analysis/checks/04o_pool24_hb_soup_check.R; existing files only, one sample per process, <= 1.5 GiB). Hypothesis: the default-range soup (< 100 UMIs) has a lower Hb (^Hb[ab]-) share than the peak window in pool 24, inflating SoupX marker-guided rho there (0.31 for 33 / 34 at c6_f0.10).

| Scenario | Sample (pool) | Default-range Hb | Peak-window Hb | Ratio | SoupX Hb rho | SoupX auto rho |
|---|---|---|---|---|---|---|
| f0 | 33 (24) | 0.21% | 0.090% | 2.29 | 0.038 | 0.065 |
| f0 | 34 (24) | 0.15% | 0.089% | 1.72 | 0.052 | 0.064 |
| f0 | 35 (24) | 0.17% | 0.090% | 1.83 | 0.044 | 0.076 |
| f0 | 24 (19) | 0.66% | 0.56% | 1.18 | 0.033 | 0.018 |
| f0 | 37 (26) | 4.45% | 4.29% | 1.04 | 0.025 | 0.021 |
| c6_f0.10 | 33 (24) | 2.07% | 2.17% | 0.95 | 0.305 | 0.148 |
| c6_f0.10 | 34 (24) | 2.03% | 2.16% | 0.94 | 0.311 | 0.154 |
| c6_f0.10 | 24 (19) | 6.03% | 6.03% | 1.00 | 0.111 | 0.122 |
| c6_f0.10 | 37 (26) | 8.00% | 7.98% | 1.00 | 0.121 | 0.128 |

**Hypothesis not supported:** at c6_f0.10 the two soups have the same Hb share (ratio 0.94-1.00); at f0 the default range has a higher Hb share than the peak window in pool 24 (1.7-2.3x), which would lower, not raise, the rho.

**What explains it instead (a property of the model, not of the range):** pool 24's native soup has almost no Hb (0.15-0.21%, E8.0), so nearly all Hb in its empty droplets at f > 0 comes from the added soup. A marker whose native soup share is ~0 makes SoupX's estimate equal to the simulation's total ambient under the scenario's c: added Hb in cells / (added share of soup Hb) = c t (1 + k) / L. Seed 1, c6_f0.10: sample 33 6 x 516 / 13,711 x 1.49 = 0.34 (SoupX Hb 0.31); 24: 6 x 29 / 13,132 x 9.39 = 0.12 (0.11); 37: 6 x 45 / 16,261 x 7.69 = 0.13 (0.12). At f0 there is no added Hb, so the same method measures only the real native ambient (0.04-0.05). For pool 24, D - D(f0) therefore contains the design's assumed native capture at c = 6 (6 x 0.038 = 0.23), not only the added soup; for the other samples c t / L is small (0.01-0.02) and the effect is minor. SoupX automatic (many native marker genes) does not show it. Sensitivity set 3 (peak window) will not change this (same Hb share). Left open for discussion: how to report the marker-guided rho gap for pool 24.

**Full grid (design section 9, step 5).** scripts/make_grid_steps.sh writes one seed's step list (generate 7 scenarios for group B -> 04k on all samples incl. reproduce, loader guard and summary, which exits 1 on any failure -> methods: f0 for all 11, scenarios for group B only). analysis/04_methods_de.R: group A at f > 0 now reuses its f0 result when the scenario file does not exist (counted in summary.txt). Seeds run one at a time, detached (nohup setsid), logs in results/04_grid/logs/seed<k>/.

**Follow-up: pool 24's marker-guided f0 baseline (seed 1, existing files).**

| Sample | Assumed native rho c = 1 (t / median L) | c = 6 | SoupX auto f0 | SoupX Hb f0 | Hb / c1 | Hb / c6 | Hb / auto |
|---|---|---|---|---|---|---|---|
| 33 | 0.0376 | 0.226 | 0.065 | 0.0377 | 1.00 | 0.17 | 0.58 |
| 34 | 0.0382 | 0.229 | 0.064 | 0.0523 | 1.37 | 0.23 | 0.82 |
| 35 | 0.0397 | 0.239 | 0.076 | 0.0436 | 1.10 | 0.18 | 0.57 |

- The criterion "far below both" is only partly met: marker-guided f0 rho equals the c = 1 assumption (1.0-1.4x), is moderately below SoupX automatic (0.57-0.82x) and far below the c = 6 assumption (0.17-0.23x).
- Cross-check at c = 1 (c1_f0.10; group B samples 33, 34): marker-guided rho(f) - rho(f0) = 0.100 / 0.085 vs planted gap 0.101 / 0.100, and rho(f) 0.138 / 0.137 vs predicted t (1 + k) / L 0.149 / 0.149. At c = 6: 0.268 / 0.258 vs planted 0.077 / 0.076 (rho(f) 0.305 / 0.311 vs predicted 0.337 / 0.340).
- **Likely explanation:** because pool 24's native soup has almost no Hb, the marker sees native ambient in cells only at about the c = 1 level at f0, while at f > 0 its estimate follows the scenario's total ambient under the assumed c. The f0 baseline is therefore too low relative to the c = 6 model (by 0.23 - 0.04 = ~0.19), and the change inflates. It is right at c = 1.
- **Parallel with Phase 3 (partial):** there, Hb-guided rho collapsed in the KO samples (0.005) where Hb was scarce in the native soup; here the same scarcity makes the marker-guided baseline insensitive to native ambient beyond the c = 1 level. In both, a marker that is rare in the native soup gives an unreliable native estimate.
- **Reporting decision (agreed with the author):** pool 24's marker-guided rho gap is shown separately with this explanation, not averaged in. 04_methods_de.R now reports the gap without pool 24 and each group B sample's change vs its planted gap (rho_per_sample.csv). Seed 1 rerun (all earlier numbers unchanged): without pool 24, c6_f0.10 gap SoupX auto 0.104, SoupX Hb 0.089, DecontX 0.103 vs planted 0.106; DecontX c1_f0.10 0.099 vs 0.107. Design section 11 updated.

**f0 fallback guard (before committing the DE change).** The lookup moved to method_file() (04_method_helpers.R): the fallback applies only to samples the seed's plan puts in group A, at f > 0; a missing group B result, a missing f0 result, or an unknown scenario stops with an error, as in load_sim_sample(). analysis/checks/04p_method_file_guard_check.R (seed 2's plan, stand-in files in a temporary directory): 8 / 8 cases pass (group B present -> own file; group B missing -> error, also when its f0 exists; group A missing -> its f0, reused; group A present -> own file; group A with f0 missing -> error; f0 missing -> error; unknown scenario -> error).
- **Interpretation (agreed):** for pool 24, three independent estimates put native rho around 0.04-0.06: the empty-droplet estimate (c = 1, 0.038-0.040), SoupX marker-guided at f0 (0.038-0.052) and SoupX automatic at f0 (0.064-0.076). SoupX automatic's ratio to the implied rho is 1.7-1.9 in pool 24 vs a median of ~6 elsewhere (seed 1). So a uniform c = 6 most likely overstates pool 24's native contamination: its empty droplets already carry high ambient, and multiplying by 6 gives ~0.23. Pool 24's marker-guided rho gap at c = 6 therefore reflects the c assumption more than a failure of the marker-guided method. This supports reporting pool 24 separately and the "without pool 24" sensitivity set. No change to the grid.

**Seed 2: generated, checked and methods run** (2026-10-04, scripts/make_grid_steps.sh 2 -> results/04_grid/steps/seed2.txt; detached nohup run; 187 steps, all exit 0; logs in results/04_grid/logs/seed2/). Group B 16, 35, 24, 28, 29, 36 (6-sample side); group A 33, 34, 25, 17, 37.
- Generation: 42 group B scenario files, 48 min, peak 6.08 GiB (c1_f0.10 sample 28).
- 04k (92 steps, 42 min, peak 7.92 GiB): ALL CHECKS PASS. Planted (from earlier) and f0 11 / 11; every scenario 11 / 11; reproduce c6_f0.10 sample 16 identical; loader guard A and B pass; direction x |log2FC| PASS; q_j recomputed = plan (max diff 0); soup-range flags: empty only c1_f0.10 / 28 (expected), degenerate c1_f0.05 / 28, c1_f0.10 / 16, c1_f0.10 / 24 (= 04i); variance / mean of cell added totals mean 0.998, range 0.948-1.028, 21 / 21, no lean. Storage: seed 2 7,777 MB (7.6 GB on disk).
- Methods (53 steps: f0 x 11, 7 scenarios x 6 group B; group A at f > 0 reuses f0): 164 min, 147-244 s per sample, peak 6.44 GiB. Only failure: c1_f0.10 sample 28, empty default ranges (OSCA profile and both SoupX modes undefined; DecontX ran), as expected. No SoupX or DecontX value above its input.
- Total wall time ~4.3 h. DE / scoring waits until seed 5 (as agreed).

**Paused after seed 2 of the full grid.** Next: seeds 3, 4, 5 (same procedure: bash scripts/make_grid_steps.sh <seed> > results/04_grid/steps/seed<seed>.txt, then a detached scripts/run_steps.sh run; commit after each seed), then DE / scoring across all 5 seeds (analysis/04_methods_de.R per seed with all 8 scenarios).

## 2026-10-05

### Phase 4 grid: stop on method failure; seed 3 started

- **Stop on failure where none is expected.** 04_methods_sample.R records a method failure (empty default range, SoupX error) and exits 0, so run_steps.sh would not stop on it. New opt-in: STOP_ON_FAIL=1 makes it exit 1 after writing its outputs if any method (OSCA profile, SoupX auto, SoupX Hb, DecontX) failed. make_grid_steps.sh adds it to the method steps of the scenarios in STOP_ON_FAIL_SCEN (comma-separated). Without the variable the step list is unchanged (seed 2's list regenerated: identical).
- **Seed 3** (group B 16, 34, 24, 36, 37, the 5-sample side; group A 33, 35, 25, 28, 17, 29): sample 28 is in group A, so no failure is expected at c1_f0.10. Steps: STOP_ON_FAIL_SCEN=c1_f0.10 bash scripts/make_grid_steps.sh 3 > results/04_grid/steps/seed3.txt (173 steps), run detached with nohup setsid scripts/run_steps.sh; logs in results/04_grid/logs/seed3/.

**Seed 3 stopped at chk_s3_summary (exit 1, step 127 of 173; methods not run).** Two causes:
1. **Code bug (empty-flag check).** With no "empty" rows, `paste0(layer, "/", sample)` on zero-length columns gave "/" rather than character(), so `setequal("/", character())` was FALSE ("empty: / (expected: none) -> FAIL"). The expectation was already taken from the plan (sample 28 in group B); seeds 1 and 2 never hit the bug because 28 was in group B there. Fixed in 04k_sim_checks.R (flag_cells(): character() when nothing matches; same for the reported degenerate list). Seeds 3 and 4 have 28 in group A.
2. **c1_f0.02, sample 36 (group B): variance-to-mean ratio of cell added totals 1.0863, limit 1 +- 0.0808 (4 SE), z 4.28.** The only pass = FALSE row in seeds 1-3; the row's other checks pass. Evidence that it is chance, not a generator problem (read-only checks):
   - the generator draws `A_c <- rpois(n, mu)` with one scalar mu; the stored A_c are identical to colSums(scenario) - colSums(planted), so the gene allocation neither loses nor adds counts;
   - the SE is right: 4,000 rpois sets (n 4,915, mu 321.1) give SD of var / mean 0.0201 vs the formula's 0.0202; P(>= 1.0863) = 0.0003;
   - no outlier cells: dropping the 20 most extreme cells leaves 1.044 (c6_f0.02, a normal row, drops by a similar amount, 1.007 -> 0.971); max single-cell |z| 4.0;
   - sample 36 c1_f0.05 is also high (z 3.62) but its draws are uncorrelated with c1_f0.02's (r 0.009); c1_f0.10 z 0.17, c6_f0.02 0.34;
   - reproduce check re-run on c1_f0.02 / 36: regenerated file identical;
   - pooled var_z over seeds 1-3: c1 rows N 51, mean 0.20 (SE 0.14), SD 1.27; c6 rows N 68, mean -0.09, SD 0.99.

   **Decision (agreed with the author):** not regenerated (redrawing until a check passes selects on the outcome); the 4 SE rule is unchanged. New file analysis/checks/04k_known_exceptions.csv (seed, layer, sample, check, value, limit, reason, date) lists this row. The 04k summary reports a listed row as "KNOWN EXCEPTION" (not PASS) only if it is listed, the listed check is the only failing component of its pass rule (recomputed from the row's columns) and its value equals the listed value; any other failure still exits 1. Tested (scratch script): listed row -> known; changed value, an added second failure, another seed, an unlisted row -> not known.
- **Re-runs** (results/04_grid/logs/seed3_fix/): seed 1 and seed 2 summaries exit 0, identical to before apart from timestamp, a temp path and the new "Known exceptions: none failing" section; seed 3 reproduce c1_f0.02 / 36 identical; seed 3 summary exit 0: "empty: none (expected: none) -> PASS", degenerate c1_f0.10/16, c1_f0.10/24 (= 04i), "ALL OTHER CHECKS PASS; 1 KNOWN EXCEPTION(S)".
- **c1 vs c6 draws are the same process.** At a given f, the expected added count per cell k c t (= f / (1 - f) x median library) does not depend on c (seed 3 sample 36: mu 321.54 at both c1_f0.02 and c6_f0.02). In 04k, c enters the variance check only through mu = k c t; var_z = (var / mean - 1) / sqrt(2 / (n - 1) + 1 / (n mu)) with no branch on c, so the z computation is identical for c1 and c6 rows.
- **Pre-specified rule (before seeds 4-5 are checked):** after seed 5, test whether the SD of var_z across all group B scenario rows (all 5 seeds) is consistent with 1: chi-square, sum(var_z^2) on N df (mean 0 under the null). If p < 0.01, investigate before scoring.
- Seed 3 continues from its method steps (results/04_grid/steps/seed3_methods.txt = the 46 meth_s3_* lines of seed3.txt; same log dir).

**Seed 3: generated, checked and methods run** (STOP_ON_FAIL_SCEN=c1_f0.10 scripts/make_grid_steps.sh 3 -> results/04_grid/steps/seed3.txt; detached nohup runs; logs in results/04_grid/logs/seed3/). Group B 16, 34, 24, 36, 37 (5-sample side); group A 33, 35, 25, 28, 17, 29.
- Generation: 35 group B scenario files, 36 min, peak 4.66 GiB (c1_f0.10 sample 16); all exit 0.
- 04k (92 steps, 38 min, peak 6.03 GiB): the first summary stopped the run (flag bug and the sample 36 row, above); after the fix: seed 3 summary exit 0, "ALL OTHER CHECKS PASS; 1 KNOWN EXCEPTION(S)" (the exception is c1_f0.02 / 36; c1_f0.10 / 36 is not involved). Reproduce c6_f0.10 / 16 and c1_f0.02 / 36 identical; loader guard A and B pass; q_j = plan (max diff 0); empty flags none (expected none); degenerate c1_f0.10/16, c1_f0.10/24 (= 04i); variance / mean of cell added totals mean 0.9999, range 0.952-1.086, no lean. Storage: seed 3 6,075 MB (6.0 GB on disk).
- Methods (46 steps: f0 x 11, 7 scenarios x 5 group B; group A at f > 0 reuses f0; resumed from seed3_methods.txt): 131 min, 125-229 s per sample, peak 6.02 GiB (c1_f0.10 sample 16); all exit 0. **No method failed in any scenario**, including c1_f0.10 (STOP_ON_FAIL=1 never triggered): OSCA profile, SoupX automatic, SoupX marker-guided and DecontX ok for all five group B samples (c1_f0.10 rho: SoupX auto 0.117-0.155, SoupX Hb 0.102-0.137, DecontX 0.140-0.202). No SoupX or DecontX value above its input. Only warning: Matrix's "'giveCsparse' is deprecated" in every SoupX row (as in seed 2).
- Total compute ~3.5 h (plus the pause for the summary fix). DE / scoring waits until seed 5 (as agreed).

**Paused after seed 3 of the full grid.** Next: seed 4 (sample 28 in group A, so STOP_ON_FAIL_SCEN=c1_f0.10 again), then seed 5 (28 in group B: no STOP_ON_FAIL_SCEN), then the var_z SD chi-square rule, then DE / scoring across all 5 seeds.

**Seed 4: generated, checked and methods run** (STOP_ON_FAIL_SCEN=c1_f0.10 scripts/make_grid_steps.sh 4 -> results/04_grid/steps/seed4.txt; one detached nohup run; 173 steps, all exit 0; logs in results/04_grid/logs/seed4/). Group B 33, 34, 24, 17, 36 (5-sample side); group A 16, 35, 25, 28, 29, 37.
- Generation: 35 group B scenario files, 34 min, peak 4.45 GiB (c1_f0.10 sample 24).
- 04k (92 steps, 38 min, peak 5.98 GiB): ALL CHECKS PASS, no pass = FALSE rows; known exceptions: none failing. Reproduce c6_f0.10 / 33 identical; loader guard A and B pass; q_j = plan; empty flags none (expected none); degenerate c1_f0.10/24 (= 04i); variance / mean of cell added totals mean 0.998, range 0.968-1.032, max |var_z| 1.65, no lean. Storage: seed 4 5,760 MB (5.7 GB on disk).
- Methods (46 steps: f0 x 11, 7 scenarios x 5 group B; group A at f > 0 reuses f0): 135 min, 133-235 s per sample, peak 5.86 GiB (c1_f0.10 sample 24). No method failed in any scenario, including c1_f0.10 (STOP_ON_FAIL=1 never triggered); c1_f0.10 rho: SoupX auto 0.116-0.156, SoupX Hb 0.102-0.137, DecontX 0.136-0.197. No SoupX or DecontX value above its input. Only warning: Matrix's "'giveCsparse' is deprecated" in every SoupX row.
- Total wall time ~3.5 h.

**Paused after seed 4 of the full grid.** Next: seed 5 (sample 28 in group B: no STOP_ON_FAIL_SCEN; its c1_f0.10 failure for the default-range methods is expected), then the var_z SD chi-square rule, then DE / scoring across all 5 seeds.

**Seed 5 stopped at chk_s5_summary (exit 1, step 134 of 187; methods not run).** Group B 16, 33, 25, 28, 36, 37 (6-sample side); group A 34, 35, 24, 17, 29. Generation and 04k steps all exit 0. One pass = FALSE row: **c1_f0.10, sample 37 (group B): cell composition max |z| 5.28 vs threshold 5.26** (qnorm(1 - 0.001 / (2m)), m = 6,787 genes with >= 50 expected; family-wise 0.001 per row). Every other component of the row passes (var_z -0.16). All other summary sections pass: empty c1_f0.10/28 (expected), degenerate c1_f0.05/28, c1_f0.10/16 (= 04i), q_j = plan, loader guard A and B, reproduce c6_f0.10 / 16 identical, variance / mean no lean (mean 0.9999, range 0.966-1.039). Classified as a data failure (chance), not a code bug. Evidence (read-only):
- One gene drives it: ENSMUSG00000070462, ~198 added counts vs 136.3 expected (q 1.88e-05, N 7,248,148); next gene z 3.68. z over all tested genes: mean -0.017, SD 1.000; one |z| > 4 vs 0.43 expected.
- Not systematic: the same gene's z in sample 37's other layers is 0.31 (c1_f0.05), -0.57 (c6_f0.05), 0.06 (c6_f0.10), -0.16 (c6_f0.20).
- Only composition failure in 196 group B scenario rows of seeds 1-5 (next closest 0.31 below its threshold; non-cell composition never within 0.09). With ~392 composition tests (cells and non-cell) at a 0.001 family-wise rate, P(>= 1 failure) = 0.32.
- Reproduce check re-run on c1_f0.10 / 37: regenerated file identical.
- **Known limitation of the composition check (recorded, not changed):** z = (added - Nq) / sqrt(Nq(1 - q)) is a normal approximation; for genes with low expected counts the binomial upper tail is heavier. Here the exact one-sided binomial P is 4.2e-07 vs normal 6.5e-08 (6.5x), so the check's real family-wise rate is somewhat above its nominal 0.001 for low-count genes. **Decision (agreed with the author): no switch to an exact binomial test now:** under it this row would pass, so changing the rule after the failure would move the goalposts. Any future change must be applied to all five seeds and both versions reported.
- **Decision (agreed):** not regenerated; listed in analysis/checks/04k_known_exceptions.csv (check cell_comp, value 5.28). 04k_sim_checks.R: EXC_VALUE gains cell_comp = "cell_comp_max_z" (the only code change; row_fails() already named the component). Scratch negative test extended: for both listed rows (var_ratio, cell_comp) the listed row is excused; a changed value, an added second failure, another seed and an unlisted row are not (10 / 10 as expected).
- Re-runs (results/04_grid/logs/seed5_fix/): seed 3 summary exit 0 (its exception still matched), seed 5 summary exit 0, "ALL OTHER CHECKS PASS; 1 KNOWN EXCEPTION(S)".
- **Known exceptions for the Phase 4 report (2):**
  1. seed 3, c1_f0.02, sample 36: variance / mean 1.0863 (z 4.28; limit 1 +- 0.0808);
  2. seed 5, c1_f0.10, sample 37: cell composition max |z| 5.28 (limit 5.26).
- Seed 5 resumes from its method steps (results/04_grid/steps/seed5_methods.txt = the 53 meth_s5_* lines of seed5.txt; no STOP_ON_FAIL; same log dir).

**Seed 5: generated, checked and methods run** (scripts/make_grid_steps.sh 5, no STOP_ON_FAIL_SCEN -> results/04_grid/steps/seed5.txt; detached nohup runs; logs in results/04_grid/logs/seed5/). Group B 16, 33, 25, 28, 36, 37 (6-sample side); group A 34, 35, 24, 17, 29.
- Generation: 42 group B scenario files, 47 min, peak 6.07 GiB (c1_f0.10 sample 28); all exit 0.
- 04k (92 steps, 41 min, peak 7.91 GiB): the first summary stopped the run (c1_f0.10 / 37 composition, above); after listing it: summary exit 0, "ALL OTHER CHECKS PASS; 1 KNOWN EXCEPTION(S)". Storage: seed 5 7,619 MB (7.5 GB on disk).
- Methods (53 steps: f0 x 11, 7 scenarios x 6 group B; group A at f > 0 reuses f0; resumed from seed5_methods.txt): 150 min, 95-241 s per sample, peak 6.34 GiB (c1_f0.10 sample 28); all exit 0. **Only tool failures: c1_f0.10 sample 28, empty default ranges** (OSCA profile -> OSCA 10% filter, control-gene and subtraction; SoupX automatic and marker-guided: "undefined soup profile (no UMIs in 0 < UMIs < 100)"), as expected; DecontX ran (rho 0.141). No other failure or error. c1_f0.10 rho for the other group B samples: SoupX auto 0.116-0.157, SoupX Hb 0.101-0.138, DecontX 0.140-0.201. No SoupX or DecontX value above its input. Only warning: Matrix's "'giveCsparse' is deprecated" in every SoupX row that ran.
- Total compute ~4.0 h (plus the pause for the exception).
- **Full primary grid: 8 scenarios x 5 seeds generated and checked (04k; 2 known exceptions); methods run per sample for seeds 2-5 (all scenarios) and seed 1 (f0, c1_f0.10, c6_f0.10 only).** DE / scoring not started (plan to be reviewed first). [Corrected 2026-10-05: this line first said "all methods run per sample"; seed 1's other five scenarios had no method runs, found when the grid DE stopped; see below.]

**Pre-specified var_z test (rule fixed before seeds 4-5 were checked):** chi-square of sum(var_z^2) on N df over all group B scenario rows of 04k, seeds 1-5 (rows per seed 42 / 42 / 35 / 35 / 42; scratch script reading results/checks/04k_sim_checks/seed*/c[16]_f*_sample*.csv; var_z as stored, 2 decimals).

| Rows | N | sum(var_z^2) | p (upper) | mean z | SD z |
|---|---|---|---|---|---|
| All (pre-specified) | 196 | 218.5 | 0.130 | -0.003 | 1.059 |
| c1 (exploratory) | 84 | 116.5 | 0.011 | 0.086 | 1.181 |
| c6 (exploratory) | 112 | 102.0 | 0.740 | -0.069 | 0.956 |

- **Pre-specified rule: p = 0.13 >= 0.01 -> pass; no investigation needed before scoring.** Lower tail (SD below 1) p = 0.87.
- Exploratory, not part of the rule: the c1 rows sit just above the 0.01 line (p 0.011; c1 vs c6 variance F test p 0.038). Seed by seed, c1 SD is 1.24 / 0.76 / 1.78 / 1.05 / 1.00, so most of the excess is seed 3, where sample 36 gives z 4.28 (c1_f0.02, the known exception) and 3.62 (c1_f0.05). Without the excepted row, all rows give 200.2 on 195 df, p 0.39. c1 and c6 draws come from the same process (at a given f, mu = k c t does not depend on c; same z computation), so the c1 / c6 difference is read as chance; noted, no action.

**Known-exceptions policy (written after both exceptions were known but before any scoring of the full grid).** Added to docs/phase4_design.md section 11 ("Known exceptions in the simulation checks").
- (a) Allowance: a failed 04k row may be listed only if the reproduce check is identical, the failure is isolated (no pattern across the sample's layers or across seeds for that check) and its rate is plausible as chance given the number of tests. Both exceptions meet all three.
- (b) Cap: the two listed exceptions are the cap; any further exception, or a recurring failure (e.g. from a rerun or regeneration), stops the work for full investigation.
- (c) Robustness: the excluded unit is the scenario x seed (DE needs every sample): seed 3 from c1_f0.02, seed 5 from c1_f0.10 (there this affects "none" and DecontX only; the five default-range methods already fail in seed 5). Every main table is reported with and without these.
- (d) Reporting: the Phase 4 report lists both exceptions with the number of tests per check (variance / mean: 196 group B scenario rows, one 4 SE test each; composition: 196 cell + 196 non-cell rows, each family-wise 0.001).

**Scoring plan agreed (before any grid scoring).** Added to docs/phase4_design.md section 11 ("Primary results and how methods are compared"):
- Primary results: T1 class B FP excess over own f0 without Hb, and T2 class C recovery, across f at c = 6. Everything else is secondary.
- Method comparisons are descriptive (size, direction, consistency across seeds); no hypothesis tests between methods.
- Seed summaries: mean [min-max], n; per-seed values when n <= 2; SE in the CSVs only (the 5 seeds share samples, so SE overstates precision).
- T1 also shows C-pool-unplanted and other-null FPs (expected gradient B > C-pool > other null).
- Tables T1-T8 per method x scenario, primary and robustness versions (without seed 3 c1_f0.02 and seed 5 c1_f0.10). Figures: (1) class B FP excess without Hb vs f; (2) A and C recovery vs f; (3) B FP excess vs C recovery at c6_f0.10, c6_f0.20 and c1_f0.05 (the strongest c1 scenario with all methods at n = 5); (4) calibration; (5) C fold-change bias vs f; (6) rho gap vs planted, pool 24 marker-guided separately.
- Order: script changes shown, seed 1 test / regression check against the first-pass outputs, background run (5 DE steps + aggregation), report. Sensitivity sets afterwards as separate steps.

**Grid DE stopped at its first step.** results/04_grid/steps/de_grid.txt (seeds 1-5, all 8 scenarios, then 04_grid_summary.R); de_s1 exit 1 after 3 s: "Missing method result for group B sample 33 (c1_f0.02): data/intermediate/04_methods/seed1/c1_f0.02/sample33.rds" (method_file() guard, as designed). Cause: seed 1's method steps were run only for the first pass (f0, c1_f0.10, c6_f0.10, 2026-10-04); its other five scenarios (c1_f0.02, c1_f0.05, c6_f0.02, c6_f0.05, c6_f0.20) were generated and checked (04k, all pass) but never run through 04_methods_sample.R (design section 10 lists them: "seed 1, 5 more scenarios x 6 group B samples = 30 runs"). Missed in the seed-by-seed procedure and in the seed 5 report. Nothing else ran. Seed 1 regression check of the new DE code had passed beforehand (first-pass outputs identical in every shared column; new columns consistent with existing ones).
- **Pre-flight completeness check added:** analysis/checks/04q_method_results_complete.R lists, from each seed's plan, every expected method result (f0 for all 11 samples; each f > 0 scenario for group B) and exits 1 listing all missing files before any scoring. Run now: 251 expected, 221 present, **30 missing, exactly seed 1's five scenarios x group B 33, 34, 24, 28, 17, 37** (seeds 2-5 none). It is now the first step of results/04_grid/steps/de_grid.txt.
- **Fix (agreed):** seed 1's 30 method steps (results/04_grid/steps/seed1_methods_rest.txt, STOP_ON_FAIL=1 on all five scenarios: none is expected to fail; seeds 2 and 5, also with sample 28 in group B, failed only at c1_f0.10), then de_grid.txt (04q, DE seeds 1-5, 04_grid_summary.R), chained in one detached run (the DE run starts only if all 30 exit 0).

### Phase 4, Step 4.5: full-grid DE and scoring (seeds 1-5)

**Run.** Seed 1's 30 missing method steps: all exit 0 (no STOP_ON_FAIL trigger). de_grid.txt: preflight 04q PASS (251 / 251); 04_methods_de.R per seed, all 8 scenarios: 549-625 s, peak 1.97 GiB; all exit 0. 04_grid_summary.R failed on its first run (exit 1, 9 s): `if (r$n == 0)` on NA, because pooled() built the T3 "pooled over types and seeds" rows with n = NA (bug in the new script; per-seed outputs fine). **Fixes (agreed, tested on a scratch copy first):** pooled() records n, seeds, failed and excluded seeds; options(width = 250); ranges printed as "[min, max]" (negative values were ambiguous with "-"); fx() without coercion warnings; c = 1 panels end at f = 0.10 (free x); F4 / F6 captions; F1, F3 and F5 get a second panel without "None" (own y-scale, one shared legend at the top). F4 not zoomed: there the OSCA filters, not only "None", reach ~0.8 at c6_f0.20. Summary step re-run only (exit 0, 30 s, 0.26 GiB, no warnings); no DE step re-run.

**Hand checks (per-seed scores_by_type.csv vs table):** T1 class B excess without Hb, SoupX automatic, c6_f0.10: per seed 1, 3, 2, 2, 0 -> 1.6 [0.0, 3.0] 5 = table; T2 class C recovery, none, c6_f0.20: 0.514, 0.514, 0.507, 0.521, 0.514 -> 0.514 [0.507, 0.521] 5 = table. Outputs: results/04_grid/summary/{primary,robust}/summary.txt, stats.csv, per_seed.csv; results/04_grid/figures/{primary,robust}/F1-F6.

**Primary results (c = 6; mean [min, max] over 5 seeds; descriptive).**

T1 class B FP excess over own f0, without Hb:

| Method | f 0.02 | 0.05 | 0.10 | 0.20 |
|---|---|---|---|---|
| None | 43.4 [37, 51] | 155.0 [138, 168] | 314.6 [296, 339] | 363.8 [351, 382] |
| OSCA 10% filter | 0 | 0 | 0 | 0 |
| OSCA control genes | 0 | 0 | 0 | 0 |
| OSCA subtraction | 0.0 [0, 0] | 0.2 [0, 1] | 0.0 [0, 0] | -0.2 [-1, 0] |
| SoupX automatic | -0.4 [-1, 0] | 0.2 [-1, 1] | 1.6 [0, 3] | 4.6 [0, 11] |
| SoupX marker-guided | -0.2 [-1, 0] | 0.0 [0, 0] | 1.0 [0, 2] | 1.2 [-1, 3] |
| DecontX | 0.0 [0, 0] | 0.0 [0, 0] | 0.4 [0, 1] | 1.4 [0, 5] |

T2 class C recovery (f0 for reference):

| Method | f0 | f 0.02 | 0.05 | 0.10 | 0.20 |
|---|---|---|---|---|---|
| None | 0.774 | 0.747 | 0.700 | 0.613 | 0.514 |
| OSCA 10% filter | 0.209 | 0.057 | 0.001 | 0.000 | 0.000 |
| OSCA control genes | 0.123 | 0.004 | 0.001 | 0.000 | 0.000 |
| OSCA subtraction | 0.640 | 0.471 | 0.501 | 0.473 | 0.463 |
| SoupX automatic | 0.749 | 0.731 | 0.716 | 0.686 | 0.581 |
| SoupX marker-guided | 0.749 | 0.474 | 0.500 | 0.451 | 0.433 |
| DecontX | 0.520 | 0.521 | 0.501 | 0.474 | 0.459 |

- Uncorrected: class B FP excess rises with f (43 -> 364 of ~391-414 class B genes; B FP rate 0.14 -> 0.99). Every method keeps the excess at <= 5 per seed-average at every c = 6 level; SoupX automatic's rises most at f = 0.20 (4.6, one seed 11).
- Class C: OSCA filters remove class C (0.21 / 0.12 already at f0, ~0 from f = 0.05). SoupX automatic keeps the most (0.73 -> 0.58), above uncorrected at f >= 0.10. SoupX marker-guided and OSCA subtraction drop to ~0.47 already at f = 0.02 and then stay flat; DecontX is flat at ~0.46-0.52 (0.52 at f0, i.e. a cost unrelated to added soup). Ranges overlap between subtraction, marker-guided and DecontX.
- Gradient (uncorrected): B > C-pool unplanted > other nulls at every f > 0 (c6_f0.10: 0.87 / 0.44 / 0.0007).

**Secondary (brief).**
- Class A recovery: ~0.80 for none, SoupX auto, DecontX (0.78-0.82); SoupX marker-guided and subtraction 0.74-0.77; OSCA filters fall to 0.12 / 0.08 at c6_f0.20 (filter losses: 470 / 492 planted genes removed).
- FDP pooled over types and seeds, FDR 0.05, c = 6: subtraction, both SoupX, DecontX 0.022-0.039 at every f; none 0.14 -> 0.75; OSCA filters 0.04-0.16 up to f = 0.10, then 0.77 / 0.83 at f = 0.20. Calibration at 0.01 / 0.10 the same pattern (corrections 0.004-0.010 / 0.049-0.066).
- Fold change, class C (median estimated - planted): none +0.16 -> +0.99; SoupX auto +0.02 -> +0.10; DecontX +0.09 -> +0.26; SoupX marker-guided -0.13 to -0.17 and subtraction -0.09 to -0.15 (over-correction). Class B median logFC (truth 0) at c6_f0.20: none 2.44, DecontX 0.47, SoupX auto 0.33, subtraction 0.02, marker-guided -0.06.
- Rho gap, (D - D(f0)) - planted, c = 6: SoupX auto -0.005 to +0.003, DecontX -0.007 to +0.003; SoupX marker-guided +0.03 to +0.05 with all samples, -0.010 to -0.021 without pool 24 (headline). Pool 24 group B samples (marker-guided) at c = 6: change 0.21-0.34 vs planted 0.015-0.15; at c = 1 on the identity line (as 04o).
- Count check: no SoupX or DecontX value above its input (261 rows). Failures: 15 = 5 default-range methods x seeds 1, 2, 5 at c1_f0.10 only.
- c = 1: same pattern; corrections' excess slightly higher at c = 1 (SoupX auto 4.6-6.0, DecontX 2.2-5.0, subtraction 1.5-3.2).
- Rho at f0 / implied native rho (T8): SoupX auto median 7.2 (pool 24: 1.7), marker-guided 10.9 (1.1), DecontX 17.8 (3.6).

**Robust version** (without seed 3 c1_f0.02, seed 5 c1_f0.10): only c1_f0.02 (all methods, n 5 -> 4) and c1_f0.10 (none, DecontX, n 5 -> 4) change; c = 6 (primary results) unaffected by construction. Largest changes: c1_f0.02 class B excess subtraction 3.2 -> 4.0, SoupX auto 4.6 -> 4.0; c1_f0.10 DecontX 5.0 -> 4.0, pooled FDP 0.061 -> 0.048; class C recovery changes <= 0.008. **No conclusion changes.**

## 2026-10-06

### Phase 4, Step 4.6 plan: sensitivity sets, criteria and deviations (before any sensitivity run)

**Plan (agreed with the author).** Design section 4 numbering: (1) one sample per pool, (2) edgeR `legacy = TRUE`, (3) SoupX soup ranges, (4) without pool 24.
- (1), (2), (4) are DE only on the existing per-sample method results (analysis/04_methods_de.R with settable samples, formula, legacy and output folder; defaults must reproduce seed 1 exactly). Outputs in results/04_sens/<set>/.
- (3): check 04r first (cached native totals and k_j only; empty-droplet totals are exactly n + round(k_j n), and k_j depends on sample, c and f, not on the seed): the 04e rule on contaminated totals vs the native window x (1 + k_j), and barcodes / UMIs in 0-10 UMIs. Then SoupX automatic and marker-guided per sample with the peak window (full grid) and 0-10 UMIs (f0 and the c = 6 scenarios where 04r shows it defined; elsewhere 04r's counts are the result), same rounding seeds as the primary run. If the 04e rule misidentifies the peak on contaminated data, group B uses native window x (1 + k_j), labelled a best case (true k_j).
- Comparison with the primary grid: paired per-seed differences in T1 / T2 (and secondary measures), descriptive; plus the five headline statements below.

**Headline statements and "changed" criteria** (design section 11, written before any sensitivity run). Judged at c = 6, f 0.02-0.20. Changed = the ordering or direction reverses in the seed mean and in >= 3 of the n contributing seeds; magnitude alone does not count; ties count as reversals; < 3 contributing seeds = not assessable. Per-seed reversal counts always reported.
- S1: uncorrected class B excess (without Hb) rises with f. Changed if "None" at the higher of two consecutive f is <= the lower.
- S2: every correction removes nearly all of the uncorrected excess. Changed if a correction's excess is > 10% of "None"'s at the same f and seed and > 5 genes (primary max 3.1%).
- S3: both OSCA filters lose class C. Changed if a filter's class C recovery is >= the lowest non-filter method's (primary: <= 0.079 vs >= 0.364).
- S4: (a) SoupX automatic keeps the most class C among corrections; (b) more than uncorrected at f >= 0.10. Changed if another correction is >= SoupX auto, or SoupX auto <= "None" at f 0.10 / 0.20 (primary 5/5).
- S5: subtraction and SoupX marker-guided over-correct class C fold change. Changed if their bias (mean over seeds of per-seed median estimated - planted) is >= 0 (primary: < 0 in 4-5 of 5 seeds at every f).

All five hold in the primary grid in the mean and in >= 4 of 5 seeds.

**Deviations (agreed; design section 4).**
- Without pool 24: primary splits with 33-35 dropped, not new draws from the 12 splits. Seeds 1 and 3 are 4 vs 4; seeds 2, 5 are 5 vs 3, seed 4 3 vs 5 (group B first); all stage- and batch-balanced, `~ stage + group`, 4 residual df. Seeds 1 and 3 shown separately. Reason: plans, planted genes, draws and method results unchanged, DE only.
- One sample per pool: primary splits, not new draws. The rule fixes the side: the pool 24 sample opposite sample 16 (E8.0 1 : 1), the pool 19 sample opposite sample 28 (E8.25 1 : 1). That side always holds two pool 24 samples (a recorded RNG seed picks one) and one pool 19 sample. Always 4 vs 4, stage- and batch-balanced.
- Both subset sets keep each seed's gene classes; a side check reports how many genes would change class if class B were recomputed from the subset's group B samples.

### Phase 4, Step 4.6: code, regression, sets 1, 2, 4 (DE only) and check 04r

**Code** (commit d1d1081): 04_methods_de.R gets SET, SAMPLES, FORMULA, LEGACY, SOUPX_IN_DIR; 04_grid_summary.R gets SET, SCENARIOS, CC_DIR, SAMPLES; new 04_sens_sets.R (subsets, class side check) and 04_sens_compare.R (paired differences; S1-S5 as in design section 11).

**Regression:** 04_methods_de.R with defaults (seed 1, all 8 scenarios, output moved to results/04_sens/regress_default) reproduces all 8 primary CSVs byte-for-byte; 04_grid_summary.R on it reproduces stats.csv, per_seed.csv, failures, count check and T8 byte-for-byte (primary and robust); 04_sens_compare.R on it gives all differences 0 and all statements "holds" (S5 near misses = the primary's, as in section 11). scripts/run_steps.sh: container name settable (RUN_NAME, default ambient-run) so two step lists can run side by side.

**Subsets (04_sens_sets.R; results/04_sens/sets.txt).** As enumerated in the plan. One per pool keeps 34 / 34 / 33 / 33 / 35 (seeds 1-5; RNG rng_seed(seed, 70) = 20431003 ... 20831003) and pool 19 sample 25 / 25 / 24 / 24 / 24; all 4 vs 4, stage- and batch-balanced, 4 residual df. Class side check (classes recomputed from the subset's group B; scoring keeps the seed's classes): class B changes by 8-31 of 378-409 genes per seed (no_pool24 seed 4: 28 lost, 7 gained); 0-3 recomputed class B genes are planted; 0-9 planted A genes would have r > 1; 2-19 planted C genes fall outside 3 <= r < 10.

**Runs** (results/04_sens/steps/sets_123.txt, detached; logs results/04_sens/logs/sets_123/): DE 450-613 s per seed, peak 1.69-1.95 GiB, all 15 exit 0. Summary + comparison: legacy and one_per_pool exit 0. **sum_no_pool24 FAILED (exit 1, 10 s):** "Error in aggregate.data.frame: no rows to aggregate" at 04_grid_summary.R:327 (the "pool 24 shown separately" T5 block aggregates pool 24's per-sample rho rows; this set has none). T8 (lines 342-346) and F6 (402-403) assume pool 24 too. Stopped; fix proposed, not applied. DE outputs for no_pool24 are complete.

**Results (c = 6; S1-S5 per design section 11).**
- edgeR legacy = TRUE: all five statements hold. Uncorrected excess and "none" recovery unchanged (<= 6 genes, <= 0.014). Every correction loses class C recovery (-0.04 to -0.09 mean; SoupX auto 0.731 -> 0.693 at f 0.02, 0.581 -> 0.516 at f 0.20) and subtraction / marker-guided lose class A (-0.02 to -0.03); FDP unchanged (corrections 0.020-0.034). Near miss S4b: SoupX auto <= none at f 0.20 in 3 seeds (mean 0.516 vs 0.511, not reversed); at f 0.10 in 2.
- One sample per pool: S1, S2, S3, S4a hold; **S4b CHANGED at f 0.20** (SoupX auto 0.480 vs none 0.501; seeds 1, 2, 4) and **S5 CHANGED** for subtraction at every f (bias +0.020 to +0.069; 3-4 of 5 seeds >= 0) and marker-guided at f 0.05-0.20 (+0.005 to +0.036; 3 seeds). Power falls with 8 samples / 4 df: uncorrected excess 43 -> 18 at f 0.02, 315 -> 228 at f 0.10; class A recovery ~0.81 -> ~0.62 for all non-filter methods; corrections' pooled FDP ~0.03 -> ~0.06 (one seed up to +0.145). Near misses S4a: subtraction and marker-guided >= SoupX auto in 2-3 seeds (f 0.20: 3 seeds, means 0.471 / 0.461 vs 0.480).
- **Provisional (computed from no_pool24's planted_genes.csv outside the summary, pending the fix): the class C over-correction (S5) follows the number of pool 24 samples.** Mean class C bias, subtraction / marker-guided: primary (3 pool 24 samples) -0.09 to -0.15 / -0.13 to -0.17; one per pool (1) +0.02 to +0.07 / -0.01 to +0.04; without pool 24 (0) +0.09 to +0.12 / +0.09 to +0.15 (4-5 of 5 seeds >= 0). SoupX auto ~0 in all three. Consistent with 04o (Hb-scaled corrections over-correct pool 24 at c = 6, where c most likely overstates its native contamination).

**Check 04r (analysis/checks/04r_soup_window_check.R; 11 + 1 steps, <= 0.51 GiB, ~5 s per sample; results/checks/04r_soup_window/).** k matches every plan (max diff 4e-13). (1) The 04e rule on contaminated totals matches the true window (Jaccard >= 0.80) in only 13 of 77 sample x scenario combinations (pool 24 at low k, and 36 at c6_f0.02); elsewhere it locks onto the shifted 1-10 UMI tail (e.g. sample 28: rule mode 1 + k, Jaccard 0 in all 7). **Per the agreed rule, group B uses the true window (native window x (1 + k_j), best case).** No cell's expected total falls in any true window (max top 5,000 UMIs; smallest cell 5,001). (2) 0-10 UMIs defined (no empty group B sample): c6_f0.02 in all 5 seeds, c6_f0.05 in seeds 3 and 4, c6_f0.10 in seed 4; never at c6_f0.20 or at c = 1. So the 0-10 variant runs SoupX at f0 (all 55), c6_f0.02 (28 group B runs), c6_f0.05 seeds 3-4 and c6_f0.10 seed 4; elsewhere a failure record cites 04r.

**Prepared, not run (awaiting review):** analysis/04_soupx_range_sample.R, scripts/make_soupx_range_steps.sh (results/04_sens/steps/soupx_range.txt, 251 sample steps + 10 DE + 4 summary / compare).

### Phase 4, Step 4.6: no_pool24 summary fixed; S4b / S5 reporting; peak-window note

**Fix (agreed):** 04_grid_summary.R skips the pool 24 parts when a set has no pool 24 sample (T5 "pool 24 shown separately" prints "none in this set"; T8 pool 24 columns NA / "none in this set"; F6 without the pool 24 panel). sum_no_pool24 and cmp_no_pool24 re-run (exit 0, 26 s and 2 s); summary regression on regress_default still byte-identical (stats.csv, per_seed.csv, primary and robust).

**Without pool 24 (c = 6; robust = primary for every statement):** S1, S2, S3 hold; **S4a CHANGED at f 0.20** (subtraction 0.489 and marker-guided 0.511 >= SoupX auto 0.479; 4 and 5 of 5 seeds); **S4b CHANGED at f 0.20** (SoupX auto 0.479 vs none 0.500; 4 seeds); **S5 CHANGED at every f** for both (bias subtraction +0.094 to +0.123, marker-guided +0.091 to +0.146; 4-5 of 5 seeds >= 0). S2 near misses: subtraction / marker-guided excess up to 14-19% of None's in one seed at f 0.02 (mean 3.2 vs 28.6); means at f 0.20: subtraction 8.6, marker-guided 17.6, SoupX auto 4.8, DecontX 3.6 vs None 357 (under 10%). Class C recovery: subtraction 0.47-0.50 -> 0.49-0.54, marker-guided 0.43-0.50 -> 0.51-0.57, SoupX auto 0.58-0.73 -> 0.48-0.58, DecontX -> 0.43-0.46. Class A ~0.80 -> ~0.61 (power, 8 samples, 4 df); corrections' pooled FDP 0.044-0.097 (primary 0.022-0.038). Seeds 1 and 3 (4 vs 4) separately: same pattern (results/04_sens/no_pool24/compare/).

**Reporting decision (agreed with the author): S5 and S4b are reported as pre-specified.** Primary S5 holds; by the section 11 criteria it CHANGES in the sensitivity sets (one per pool and without pool 24) and reverses as pool 24 is removed. S4b is reported as changed in one per pool (and without pool 24); S4a as changed without pool 24 at f 0.20. Interpretation, not a change to the headline: c = 6 most likely overstates pool 24's native contamination (04o), so the Hb-guided corrections over-correct pool 24 at c = 6. Supporting evidence (primary grid, c = 1, secondary, existing data): class C fold-change bias, mean [min, max] over seeds (n; seeds >= 0):
- subtraction: c1_f0.02 +0.130 [+0.066, +0.240] (5; 5), c1_f0.05 +0.136 [+0.054, +0.279] (5; 5), c1_f0.10 +0.082 [+0.064, +0.099] (2; 2);
- marker-guided: +0.063 [-0.022, +0.128] (5; 4), +0.094 [+0.010, +0.161] (5; 5), +0.057 [+0.026, +0.088] (2; 2);
- vs c = 6: subtraction -0.15 to -0.09, marker-guided -0.17 to -0.13. SoupX auto at c = 1: -0.04 to -0.09 (c = 6: +0.02 to +0.10). Robust version: c1_f0.02 n = 4, subtraction +0.146, marker-guided +0.069 (3 of 4 >= 0).

**Note (sensitivity set 3, SoupX soup ranges):** the automatic peak-window rule (04e) fails on contaminated data in 64 of 77 sample x scenario cases (04r, Jaccard < 0.80 against the true window); set 3 therefore gives group B the native window x (1 + k_j), a best case (it uses the true k_j).

**Soup-range timing test** (results/04_sens/steps/soupx_timing.txt, seed 1; outputs kept, deterministic): f0 sample 29 (both variants) 218 s, peak 5.10 GiB; c6_f0.02 sample 37 (both) 133 s, 2.98 GiB; c1_f0.10 sample 28 (peak only) 108 s, 3.97 GiB. All exit 0. Sanity: sample 28 at c1_f0.10, where the default range failed, gives SoupX auto rho 0.119 / marker-guided 0.104 vs expected total ~0.112 (native 0.001 + planted gap 0.111); f0 sample 29 SoupX auto 0.026 (default 0.027), marker-guided 0.040 (default 0.030; 0-10 range 0.030). Estimate for the full set: 98 steps with both variants run x ~175 s + 153 peak-only steps x ~110 s ~ 9.5 h, plus DE 10 x ~9.5 min ~ 1.6 h and summaries: ~11 h, detached. Awaiting the author's go-ahead.

### Phase 4, Step 4.6: interpretation note; paused before the soup-range set

**Interpretation (not a pre-specified result).** Across settings, the sign of each method's class C fold-change bias follows its native-rho estimate relative to the assumed native level (c x implied rho):
- SoupX automatic estimates native rho at ~6x the implied level (T8: median ratio 7.2 at f0). It over-corrects at c = 1 (class C bias -0.04 to -0.09) and is about right at c = 6 (+0.02 to +0.10).
- The Hb-guided methods (SoupX marker-guided, OSCA subtraction) estimate pool 24's native rho near the c = 1 level (04o: 1.0-1.4x implied). They are about right or under-correct at c = 1 (+0.06 to +0.14) and over-correct at c = 6 (-0.09 to -0.17), where the assumed native level for pool 24 is ~6x their estimate; with pool 24 removed the over-correction disappears (one per pool +0.02 to +0.07 / -0.01 to +0.04; without pool 24 +0.09 to +0.15).
- So whether a method over- or under-corrects depends on the true native contamination, which is unobservable in real data; the benchmark brackets it with c = 1 and c = 6 but cannot say which applies.

**Paused (2026-10-06).** Sets 1, 2 and 4 (one per pool, edgeR legacy, without pool 24) are done and compared; check 04r and the soup-range timing test are done. **Next step:** launch results/04_sens/steps/soupx_range.txt detached (~11 h; bash scripts/run_steps.sh results/04_sens/steps/soupx_range.txt results/04_sens/logs/soupx_range), then report the soupx_peak and soupx_low10 comparisons.

## 2026-10-07

### Phase 4, Step 4.6: soup-range set, per-sample steps done; DE guard fixed; DE resumed

**Per-sample steps** (results/04_sens/steps/soupx_range.txt; logs results/04_sens/logs/soupx_range/): all 251 per-sample steps exit 0 (peak 3.3-5.2 GiB, 85-192 s each). The list has 265 steps (251 per-sample + 10 DE + 4 summary / compare; 271 lines less 6 comments); the launch count of 268 was wrong because it subtracted 3 comment lines, not 6.

**DE stopped at de_soupx_peak_s1** (exit 1, 2 s): "SoupX variant file does not match seed / sample 16". Cause: a type mismatch in the new guard in 04_methods_de.R (`identical(c(v$seed, v$sample), c(seed, s))`): `seed` is integer, `samples` comes from SIM$samples (double), so `identical()` was FALSE although the values were equal. No data problem: all 418 variant files checked (seed, scenario, sample and variant match their paths). Peak: SoupX ok in 251 / 251. low10: 98 runs + 69 failure records, matching 04r exactly (runs at f0, c6_f0.02 all seeds, c6_f0.05 seeds 3-4, c6_f0.10 seed 4).

**Fix (agreed):** compare as.integer values. Added a scenario check: v$scenario must equal the scenario, or "f0" when the group A file is reused, so a wrong-scenario file cannot pass.

**Test, seed 1** (logs results/04_sens/logs/soupx_range_de/): de_soupx_peak_s1 exit 0 (572 s, 1.86 GiB); de_soupx_low10_s1 exit 0 (351 s, 1.32 GiB).
- Peak: SoupX methods run at c1_f0.10, where the default range failed on sample 28; the only failures are the three OSCA methods there (sample 28 undefined OSCA profile, as in the primary grid).
- low10: SoupX auto / marker-guided fail at c6_f0.05, c6_f0.10 and c6_f0.20, citing 04r, as planned.

**Resumed:** the remaining 8 DE steps + 4 summary / compare steps (results/04_sens/steps/soupx_range_de.txt), logs results/04_sens/logs/soupx_range_de/. No per-sample step re-run.

### Phase 4, Step 4.6: soup-range set results; Step 4.6 done

**Runs** (results/04_sens/logs/soupx_range_de/, all steps done): DE 10 / 10 exit 0 (peak 572-619 s, 1.86-1.87 GiB; low10 351-385 s, 1.32-1.44 GiB); summary / compare for both variants exit 0. Only the two SoupX methods change; the other five match the primary (all paired diffs 0). Count check: no SoupX value above input in either variant. Failures: peak none for SoupX (only the three OSCA methods at c1_f0.10, seeds 1, 2, 5, sample 28, as in the primary grid); low10 only the 04r failure records (seeds 1, 2, 5 at c6_f0.05-0.20, seed 3 at c6_f0.10-0.20, seed 4 at c6_f0.20; c6_f0.20 failed in all seeds).

**Section 11 verdicts (primary = robust in both variants).**
- soupx_peak: S1, S2, S3, S4a, S4b, S5 all hold. Near miss S5: marker-guided class C bias moves from -0.172 / -0.142 / -0.131 / -0.131 to -0.025 / -0.025 / -0.024 / -0.022 (c6_f0.02-0.20) and is >= 0 in 3 of 5 seeds (2, 3, 5) at every f; it holds only because the seed mean stays < 0. The seeds still < 0 (1, 4) are the two with two pool 24 samples in group B (33, 34); seeds 2, 3, 5 have one. Subtraction unchanged (not a SoupX method).
- soupx_low10: S1, S2, S3, S4a, S5 hold; S4b not assessable (SoupX fails at f 0.20 in all seeds and runs at f 0.10 in seed 4 only). Assessable checks: S2 18 of 24, S4a 5 of 20, S5 5 of 8. Only c6_f0.02 has all 5 seeds (c6_f0.05 n = 2, c6_f0.10 n = 1).

**Peak window, c = 6 (set mean; primary -> peak).**
- T1 class B excess: SoupX auto at f 0.20 4.6 -> 10.2 [7, 16] (S2 ratio <= 4.5%); marker-guided 1.2 -> 3.2; <= 2.2 elsewhere.
- T2 class C: SoupX auto 0.731 / 0.716 / 0.686 / 0.581 -> 0.741 / 0.726 / 0.681 / 0.590; marker-guided 0.474 / 0.500 / 0.451 / 0.433 -> 0.540 / 0.534 / 0.504 / 0.464. Class A marker-guided 0.738-0.761 -> 0.742-0.778.
- Pooled FDP: SoupX auto 0.029-0.050, marker-guided 0.031-0.041.
- Class C bias SoupX auto +0.016 to +0.104 -> +0.043 to +0.166.

**Rho gap, peak window (D - D(f0) - planted).**
- SoupX auto: c = 6 -0.001 to -0.010 (primary +0.003 to -0.000); c = 1 +0.002 to -0.003, all five seeds at c1_f0.10.
- Marker-guided without pool 24 (headline): c = 6 -0.012 / -0.015 / -0.019 / -0.023 (primary -0.010 to -0.021); c = 1 -0.023 to -0.030 (primary -0.019 to -0.027).
- Marker-guided, all samples: c = 6 +0.018 to +0.021 (primary +0.031 to +0.046).
- Pool 24 marker-guided (group B sample x seeds, rho(f) - rho(f0) vs own planted gap): c = 6 overshoot smaller but still large, 0.132 / 0.166 / 0.207 / 0.294 vs planted 0.015 / 0.038 / 0.077 / 0.151 (primary 0.225 / 0.218 / 0.264 / 0.335); c = 1 now undershoots, -0.011 / 0.009 / 0.053 vs 0.020 / 0.051 / 0.101 (primary 0.024 / 0.049 / 0.090). T8: the peak window raises marker-guided f0 rho for pool 24 from 1.10x to 2.25x implied (not pool 24 10.9x -> 12.8x).
- low10: SoupX auto -0.001 at c6_f0.02; marker-guided without pool 24 -0.006 [-0.008, -0.005] at c6_f0.02; pool 24 marker-guided overshoot 0.297 vs 0.015 (primary 0.225).

**c1_f0.10, now available in seeds 1, 2 and 5 (peak window).** SoupX auto excess 2 / 1 / 4 (seeds 3, 4: 4 / 5), class C 0.721 / 0.700 / 0.729, FDP 0.024-0.078, class C bias -0.085 / +0.020 / -0.008. Marker-guided excess 13 / 36 / 24 (seeds 3, 4: 14 / 11), class C 0.679 / 0.621 / 0.679, FDP 0.066 / 0.128 / 0.110, class C bias +0.154 / +0.393 / +0.239. All-seed means: SoupX auto excess 3.2 [1, 5], class C 0.713; marker-guided excess 19.6 [11, 36], class C 0.656. Sample 28's 0-UMI peak problem is gone with the true window; the c = 1 caveat (decision 27) does not apply to this variant.

**Unexpected.**
1. Marker-guided under-corrects at c = 1 with the peak window: class B excess 12.4 [1, 29] / 17.6 [7, 36] / 19.6 [11, 36] at c1_f0.02 / 0.05 / 0.10 (primary 2.0 / 1.4 / 3.0, n 5 / 5 / 2); pooled FDP 0.068-0.087 (primary 0.036-0.042); class C bias +0.174 / +0.200 / +0.219 (primary +0.063 / +0.094 / +0.057). The S2 rule (> 10% of None's excess and > 5) applied at c = 1 fails in 3 / 2 / 1 of 5 seeds (largest seed 2 at c1_f0.02, 29 of 59 = 49%); primary 1 / 0 seeds. S2 is defined at c = 6 only, so no verdict changes; reported descriptively. SoupX auto does not show this (c = 1 excess 2.0-3.2).
2. Marker-guided class C recovery at f0 drops with the peak window (0.749 -> 0.686 [0.636, 0.736]; class A unchanged 0.806), so part of its lower class C at f > 0 is present without added contamination. low10 f0: 0.764.
3. low10 makes marker-guided over-correct more at c6_f0.02 (class C bias -0.172 -> -0.271 [-0.596, -0.090], class C 0.474 -> 0.420, class A 0.747 -> 0.688); pool 24 overshoot larger (0.297).

**Interpretation (not a pre-specified result).** Consistent with the 2026-10-06 note (this log): the soup range changes the marker-guided native-rho estimate for pool 24 (2.25x vs 1.10x implied), and its class C bias follows: with a higher native estimate it over-corrects less at c = 6 (S5 near reversal, 3 of 5 seeds) and under-corrects at c = 1. The pre-specified S5 still holds in both variants. SoupX automatic is robust to the soup range (mean paired differences <= +0.067 class C bias and <= 0.015 class C recovery; S4 holds).

**Combined verdicts, Step 4.6 (primary version; robust identical in every set).**

| Statement | legacy | one per pool | without pool 24 | soupx_peak | soupx_low10 |
|---|---|---|---|---|---|
| S1 uncorrected excess rises with f | holds | holds | holds | holds | holds |
| S2 corrections remove nearly all excess | holds | holds | holds | holds | holds (18 / 24 checks assessable) |
| S3 OSCA filters lose class C | holds | holds | holds | holds | holds |
| S4a SoupX auto keeps most class C | holds | holds | **CHANGED** (f 0.20) | holds | holds (5 / 20 assessable) |
| S4b SoupX auto > none at f >= 0.10 | holds | **CHANGED** (f 0.20) | **CHANGED** (f 0.20) | holds | not assessable |
| S5 subtraction / marker-guided over-correct class C | holds | **CHANGED** | **CHANGED** | holds (near miss: marker-guided 3 / 5 seeds) | holds (5 / 8 assessable) |

**Step 4.6 done.** Next: Step 4.7, the Phase 4 report.

### Phase 4, Step 4.7 part 1: report data pack

**Built** results/04_report/data_pack.md (+ 32 CSVs in csv/, 36 figure PNGs in figures/, timeline.md / .csv) for the Phase 4 report. Scripts: analysis/04_report_pack.R (reads existing outputs only) and analysis/04_report_de_detail.R (per-gene DE detail). No new simulation or method run. Every value cites its source file; values not in a summary file are labelled "post hoc, descriptive".

**Per-gene DE detail (post hoc, descriptive).** The grid saved scores and planted genes only, so items 5b / 5h needed per-gene results: 04_report_de_detail.R re-fits the grid's own DE (de_pseudobulk, legacy = FALSE) on the saved per-sample pseudo-bulks (data/intermediate/04_methods), f0 + c = 6, methods none / subtraction / SoupX x2 / DecontX (filters = None + keep masks). Before saving it checks calls, class B / C-pool / null FPs and false calls per type against scores_by_type.csv (all 7 methods) and planted-gene logFC against planted_genes.csv: identical in all 5 seeds (405-425 s, 0.93 GiB each; logs results/04_report/logs/). Output data/intermediate/04_report/de_detail_seed<k>.rds (not tracked).

**Post hoc values computed for the pack** (all labelled): class C recovery by direction; 5b false calls by class / r band; 5e pool 24 per-sample error (delta - planted); 5h Hb logFC vs None; 6.3 S5 bias grouped by pool 24 count in group B; 6.4 S2 rule applied at c = 1; 04k per-criterion counts (row pass is authoritative); var_z chi-square recomputed (N 196, sum 218.5, p 0.1295; this log 0.130).

**5b (OSCA filters' FDP at c6_f0.20 despite 0 class B excess).** Their false calls are almost all non-ambient other nulls with native r < 1 (OSCA 10% filter 164.8 of 165.0 per seed; control-gene 150.2 of 150.2), mostly down in group B (807 down / 17 up over seeds for the 10% filter), i.e. composition-shift calls that filters testing ambient share cannot remove; meanwhile the filters remove the ambient-affected true positives (planted losses 470 / 492), so calls fall from 1,632 (None) to 214 / 182 and the same ~150-165 false calls become 74-80% of them. At c6_f0.10: 23.6 / 17.0 false calls of 196 / 106 (FDP 0.121 / 0.155), again r < 1 nulls (19.0 / 16.4). Totals reproduce the stored FDP_pooled_05 exactly.

**5h (Hb genes vs None, c = 6).** No correction widens Hb differences the way SoupX automatic did in Phase 3, except SoupX marker-guided on its own marker genes: Hba-a1 / Hba-a2 in paraxial mesoderm, seed 2 (6.5 -> 20.9 at c6_f0.20, called) and Hbb-bh1 in mesenchyme flipping from +3 to +5 (up in B) to about -10.4 (called in seeds 1 and 2 at several f). Widened and called: marker-guided 1 / 3 / 3 / 4 rows (c6_f0.02-0.20; of 30-35 tested); SoupX auto 0 at c = 6 (1 at f0); subtraction 0-1; DecontX 0. Most Hb genes are filtered out after correction (tested in both: 0-64 of 200 rows vs 105-152 for None).

**Key-results summary vs report pack (appendix).** All values match within rounding, with labelling notes: the corrections' FDP 0.022-0.039 and the OSCA filters' 0.77-0.83 are FDP pooled over types AND seeds (FDP_pooled_seeds_05; seed means 0.022-0.038 and 0.741 / 0.801); the robust "4.6 -> 4.0 / 3.2 -> 4.0" are SoupX auto and subtraction. One difference, not resolved (raised with the author): the summary's "Rho gap: SoupX auto and DecontX within +-0.01 of planted" gives no c; this log (2026-10-05) states it for c = 6, where it holds (DecontX -0.007 to +0.003); at c = 1 DecontX is -0.011 / -0.014 / -0.018 (all samples).

**Other notes for the report.**
- None's class C recovery decline is direction-specific: at c6_f0.20 up in B 0.997, down in B 0.003 (mean 0.514).
- Figures: F4 not zoomed (corrections on the floor); F6 shares one axis range with the pool 24 overshoot; the soupx_peak figures carry the hard-coded caption "c1_f0.10 default-range methods seeds 3 and 4 only", wrong for that set.
- Timeline (39 rows, compiled from this log, checked): sources disagree in places (balanced group B side logged after v4 here but filed under v4 in the key-results summary; that summary had both OSCA filters post-DE where this log and the design say the 10% filter, and called one item a decision that this log calls a consequence).

## 2026-10-10

### Phase 4, Step 4.6 addendum: model-change check (stage_group), plan (before any run)

**Purpose.** The two 8-sample sets (one_per_pool, no_pool24) used `~ stage + group`; the primary uses `~ stage + batch + group`. Their S4 / S5 changes (one_per_pool: S4b at f 0.20, S5; no_pool24: S4a at f 0.20, S4b at f 0.20, S5) therefore mix a sample-set change with a model change.

**Check.** Rescore the primary 11-sample grid (8 scenarios x 5 seeds x 7 methods) with `~ stage + group` (7 residual df), reusing the saved per-sample method results and pseudo-bulks, as the edgeR-legacy set did (04_methods_de.R FORMULA=stage_group, all 11 samples, legacy = FALSE). DE only. New set: **stage_group** (results/04_sens/stage_group/).

**Comparisons** (existing S1-S5 rules and CHANGED definition, design section 11; primary and robust): (a) stage_group vs primary: does dropping the batch term alone change any statement? (b) one_per_pool vs stage_group and no_pool24 vs stage_group (same formula; no_pool24 also with seeds 1 and 3 shown separately).

**Interpretation rules (fixed before any run).**
- If (a) changes nothing and (b) still shows the S4 / S5 changes: "the changes are associated with the sample-set change rather than explained solely by dropping the batch term". Not attributed to pool 24's ambient burden specifically (removing samples also changes power and stage balance).
- (a) changes nothing but (b) no longer shows some S4 / S5 changes: report each statement separately, with seeds reversed in all three comparisons. For a change not reaching the CHANGED rule against stage_group: "against a same-formula 11-sample baseline, the 8-sample results do not meet the CHANGED rule, so this change cannot be attributed to the sample set alone. The model change and the sample-set change may each contribute effects below the threshold." Not to be called explained or resolved.
- (a) changes any statement (S1-S5): report it as is; for each such statement the 8-sample verdicts in (b) cannot separate model from sample set and carry that qualification. Statements unchanged in (a) follow the existing rules. (Replaces an earlier S4 / S5-only wording.)
- no_pool24 seeds 1 and 3 (the two 4-vs-4 splits) stay descriptive.

**Code.** 04_sens_compare.R gets BASE (baseline set; default "primary" = results/04_grid/summary, unchanged outputs; otherwise results/04_sens/<BASE>/summary, written to results/04_sens/<SET>/compare_vs_<BASE>/). 04_sens_sets.R records stage_group (all 11 samples, formula-only change) with the same balance and rank checks (7 residual df expected; class side check should show no changes). Regression before the DE runs: 04_sens_sets.R rows for existing sets and 04_sens_compare.R outputs for legacy and no_pool24 (default BASE) identical to the current files.

### Phase 4, Step 4.6 addendum: regression of the script changes; heading fix

**First regression** (results/04_sens/steps/stage_group_regress.txt; logs results/04_sens/logs/stage_group_regress/; outputs backed up first): sets.csv and class_check.csv rows for existing sets byte-identical; legacy and no_pool24 diffs.csv, statements.csv, seeds_separate.csv identical. Two differences:
- no_pool24 compare.txt (primary and robust), one heading line: "## Seeds 1, 3 shown separately (descriptive, not judged)" became "... shown separately, set vs primary (...)", because the BASE change appended ", set vs <BASE>" unconditionally. Commit 06e4cb5's claim "default outputs unchanged" was therefore not true for this heading; fixed in the follow-up commit (suffix only when BASE != primary).
- sets.txt: the stage_group rows widen the printed group_B / group_A columns, so existing rows' spacing changes (values unchanged). Accepted as an expected formatting change (agreed): sets.txt is a printed view of sets.csv, whose existing rows are byte-identical; the csv is the authoritative check.

**Second regression after the fix** (logs .../stage_group_regress2/): all default-baseline outputs (legacy, no_pool24; primary and robust) identical to the backup apart from timestamp lines; sets.csv / class_check.csv existing rows identical. stage_group rows: stage- and batch-balanced, rank ok, 7 residual df in all 5 seeds; class side check 0 lost / 0 gained in every seed.

### Phase 4, Step 4.6 addendum: stage_group results; interpretation rule applied

**Runs** (results/04_sens/steps/stage_group.txt; logs results/04_sens/logs/stage_group/): DE 540-628 s per seed, peak 1.76-1.97 GiB; summary 30 s; three compares 2-3 s; all 9 steps exit 0. Outputs: results/04_sens/stage_group/{seed1-5,summary,figures,compare}/, one_per_pool/compare_vs_stage_group/, no_pool24/compare_vs_stage_group/. Robust = primary in every statement of every comparison.

**(a) stage_group vs primary:** S1, S2, S3, S4a, S4b, S5 all hold; no check CHANGED. Per-seed reversals 0 everywhere except S5 marker-guided f 0.20, 1/5 (seed 2; the primary's own near miss, primary 1/5). Primary's S5 near misses at f 0.10 (1/5 each) go to 0/5. stage_group values (c = 6, f 0.02-0.20): SoupX auto class C 0.699 / 0.679 / 0.656 / 0.556 vs None 0.583 (f 0.10) / 0.510 (f 0.20); class C bias subtraction -0.160 to -0.098, marker-guided -0.178 to -0.124.

**(b) 8-sample sets vs stage_group:** one_per_pool S4b CHANGED (f 0.20, 3/5: seeds 1, 2, 4), S5 CHANGED (7 of 8 checks; subtraction 3-4/5, marker-guided 3/5; marker-guided f 0.02 holds, 3/5 but mean -0.014); S4a holds (max 3/5, means not reversed). no_pool24 S4a CHANGED at f 0.20 (subtraction 4/5, marker-guided 5/5), S4b CHANGED at f 0.20 (4/5), S5 CHANGED at every f (4-5/5); S2 holds (max 1/5). stage_group reversal counts on those checks: 0/5 (S5 marker-guided f 0.20: 1/5).

**Note on (b), found after the run:** S1-S5 are judged on each set's own per-seed values (design section 11); the baseline enters only as the reference column and in the paired diffs. The set-side verdict columns of compare_vs_stage_group are therefore identical to those of compare/ (vs primary): checked, identical in all 4 set x version statements.csv files. (b) cannot differ from the earlier 8-sample verdicts by construction; the new information is (a) and the paired differences in compare_vs_stage_group/diffs.csv.

**Interpretation rule applied** (fixed before the run): (a) changes nothing and (b) still shows every S4 / S5 change (one_per_pool S4b, S5; no_pool24 S4a, S4b, S5), so "the changes are associated with the sample-set change rather than explained solely by dropping the batch term"; not attributed to pool 24's ambient burden specifically. The uncovered-case rules do not apply. S1-S3 hold in all comparisons.

**False calls by class at c6_f0.05** (post hoc, descriptive; analysis/04_false_calls_by_class.R, same categories and code as data pack 5b; reads de_detail_seed<k>.rds, no DE refit; its c6_f0.20 table reproduces the pack's exactly and per-seed totals equal false_calls in scores_by_type.csv; results/04_addendum/false_calls_by_class/). Mean [min, max] per seed over 4 types. None: class B (not Hb) 155.0 [138, 168], Hb 18.6 [11, 23], C-pool unplanted 2.6 [0, 5], other null r >= 10 0, 3 <= r < 10 2.8 [1, 5], 1 <= r < 3 6.4 [4, 12], r < 1 12.8 [2, 23], wrong sign 0; total 198.2 of 621.2 calls (FDP 0.318). OSCA 10% filter: 1 <= r < 3 3.8 [0, 10], r < 1 12.2 [2, 21], all else 0; 16.0 of 262.0 (0.060). OSCA control genes: 3.2 [0, 9], 10.8 [1, 19]; 14.0 of 165.4 (0.082). As at f 0.10 / 0.20, the filters' remaining false calls are low-r other nulls (composition-shift calls), not ambient genes. Report not edited.

### Phase 4 complete; decisions on what comes next

- **Phase 4 complete**; Phase 4 report written. Model-change check done (06e4cb5, c959727, 6e1c72c).
- **Nie et al. 2026 (Nature Communications), full text checked; open item closed:** no condition-level DE (cell-level Wilcoxon marker testing only), no condition-associated contamination; tests FastCAR 0.1.0 with recommend.empty.cutoff(); simulates contamination with the empty-droplet profile (the same composition-match assumption as Phase 4).
- **Order (decided):** Phase 4b next, then Phase 5, then Phase 6 (a88df18).

### Phase 4b, Step 4b.1: draft design and feasibility checks

**Draft design** docs/phase4b5_design.md, marked "DRAFT - not agreed": sections 0 (shared rules, RNG layers), A FastCAR, B equal contamination, C composition mismatch, D truth-calibrated recovery at matched realized FDP, E data-derived clusters, F wording ("prospectively held-out internal stress testing, not external validation"), G compute / open decisions / order of work, P Phase 5 headings only. Nothing implemented beyond the checks below; no grid runs, no scenario generation.

**FastCAR source.** github.com/LungCellAtlas/FastCAR HEAD = 37444a2 (2020-06-08), DESCRIPTION 0.1.0; its README installs from git.web.rug.nl/P278949/FastCAR, HEAD 42b2d34 (2021-11-01), also 0.1.0. The GitHub R code is byte-identical to RUG f4b6748 (2020-06-08); RUG a620b4e (2021-11-01) fixes a Biobase rowMax clash (qlcMatrix::rowMax), drops determine.background.to.remove()'s unused cellMatrix argument, adds profiling functions and attaches pheatmap / ggplot2 / gridExtra (not in DESCRIPTION). Not on CRAN. Proposed pin: RUG 42b2d34 (decision open). Imports Matrix, Seurat (in 0.3: Seurat 5.5.1), qlcMatrix (CRAN 0.9.9, needs slam, sparsesvd). recommend.empty.cutoff() = first cutoff on the describe() grid with the most genes above the contamination-chance threshold; with the README grid (10-500 by 10) it cannot exceed 500. remove.background() loops over corrected genes and scans all non-zeros per gene (runtime risk, measured by 04u).

**Proposed image ambient-r:0.4 (not built; awaiting approval).** Diff to containers/r-env/Dockerfile: header line "0.4 = + qlcMatrix, FastCAR (Phase 4b, Step 4b.1)"; one new RUN: install.packages("qlcMatrix") with a 0.9.9 version check; clone the RUG repo, checkout 42b2d340c53e5bf9fb1a4e1a9a4c4905199ad432, test the SHA, R CMD INSTALL; FastCAR 0.1.0 version check.

**Check 04u (FastCAR feasibility)** written, not run (needs 0.4): per sample, both variants (recommended cutoff; oracle-informed peak window, via the full matrix restricted to >= lo and cutoff hi + 1), outcome category, cutoff vs peak window, barcodes / UMIs / called cells in range, time per part.

**Check 04s (composition mismatch classes, seed 1, no counts; results/checks/04s_mismatch_classes/).** The first run failed twice on script bugs (table() over scalar + vector: "all arguments must have the same length"; Inf - Inf in the w = 0.5 self-check gave NA); both fixed before any result was read. Self-check passed: at w_cell = 0.5 the scenario-truth r, class B and C-pool equal the plan's. Group B mean exposure (cell-added vs empty-added soup) at w_cell 0 / 0.25 / 0.5 / 0.75 / 1: cosine 0.822 / 0.965 / 1 / 0.983 / 0.951, JSD 0.027 / 0.005 / 0 / 0.005 / 0.024 bits, top-100 overlap 91 / 96 / 100 / 97 / 94 (per sample cosine 0.77-0.93 at w_cell 0). Classes summed over 4 types: class B truth 375 / 383 / 391 / 329 / 329 vs anchor 391, in both 229 / 309 / 391 / 269 / 217; C-pool unplanted truth 179 / 112 / 53 / 88 / 136 (anchor 53); planted A in the truth A band 338 / 373 / 400 / 391 / 379 of 400; planted C in the truth C band 58 / 96 / 140 / 84 / 69 of 140. Classes do not depend on f (class B uses the fixed f = 0.10 reference).

**Check 04t (data-derived clustering, seed 1 f0; results/checks/04t_cluster_feasibility/).** Seurat 5.5.1 (in 0.3), all colData cells, LogNormalize, vst 2,000 genes, 30 PCs, k 20, Louvain resolution 0.8, rng_seed(seed, 63, sample). Sample 29 (7,569 cells): 27 clusters vs 28 atlas labels, ARI 0.54 (all) / 0.73 (clean), 14 s, peak 2.44 GiB. Sample 37 (4,011 cells): 19 clusters vs 29 labels, ARI 0.42 / 0.60, 8 s, peak 1.67 GiB. [Later: the "19 clusters" was found to be a misquote; 04t's own output gives 26 clusters, 19 being the smallest cluster size (2026-10-12).]

**Estimates** (Phase 4 grid logs: ~65 s generation, ~48 s 04k, ~175 s methods per sample x scenario unit; DE ~9 min per seed): B 66 generated units, 77 method units, ~6.3 h, 11.4 GB; C 168 units, ~14.1 h, 29 GB; E 251 units, ~11.3 h; D ~2 h; FastCAR pending 04u (~33 h at 2 min per unit and variant). Total without FastCAR ~37 h compute, ~41 GB disk.

**Open decisions** (design section G): FastCAR source; FastCAR in S1-S5; remove.background() speed after 04u; "all-null FDP" definition and the common-profile trigger (B); data clusters on 4b scenarios (E).

### Phase 4b, Step 4b.1: decisions applied; Phase 5 text (section P) inserted

Applied to docs/phase4b5_design.md (still DRAFT):
1. **Image ambient-r:0.4 approved**, FastCAR pinned to git.web.rug.nl/P278949/FastCAR @ 42b2d34. Recorded: GitHub LungCellAtlas/FastCAR @ 37444a2 = RUG f4b6748 R code, lacks the rowMax fix; both labelled 0.1.0 (the version Nie et al. report). Regression after the build: seed 1 c6_f0.10 sample 33 methods step rerun in 0.4 must be identical to 0.3; any difference stops. The 500 grid cap of recommend.empty.cutoff() stays (README grid); how often it binds is reported.
2. **FastCAR and S1-S5:** Phase 4 verdicts stay on the original method set. FastCAR statements fixed (c = 6, per-seed counts): F1 class B excess (without Hb) <= 10% of None's AND <= 5 genes at every f > 0 in >= 3 of n seeds [Later: corrected to OR at the design freeze (2026-10-11).]; F2 class C recovery vs SoupX auto and vs None at f 0.10 / 0.20; F3 sign of class C fold-change bias per f. Same for the oracle-informed variant, labelled. Runtime rule: primary variant runs everything; oracle-informed runs the full grid if 04u projects total FastCAR time <= 40 h, else c = 6 (+ f0) and all 4b scenarios only, labelled "restricted".
3. **B null:** "all-null FDP" dropped. Primary: share of split x type runs with any call and false calls per run, per method; planted version uses the usual FDP. New: an f = 0 null for every method (same 10 splits x 4 types, base data), each correction compared with its own f = 0 null.
4. **Common-profile trigger:** any correction with >= 3 of 40 equal-contamination null runs with a call AND more such runs than in its own f = 0 null.
5. **E:** data-cluster runs on the primary grid AND all 4b scenarios, for SoupX automatic, DecontX and SoupX marker-guided (Hb as user-supplied markers, default range). G updated (~24 h for 496 units).
6. **C:** planted status never changes; under scenario-truth scoring planted genes leave their bands at extreme w_cell (58 of 140 planted C remain C at w_cell 0); recovery reported on both scoring sets.
7. **Section P (Phase 5) inserted as supplied by the author** (P1-P15), fixed before any 4b result or any seed 4-5 Phase 5 output is read.

Next: build 0.4, regression, check 04u.

### Phase 4b, Step 4b.1: image ambient-r:0.4 built; regression identical

**Build** (containers/r-env/Dockerfile, approved): 0.3 layers from cache + one RUN: qlcMatrix 0.9.9 (CRAN via p3m; with slam 0.1-56, sparsesvd 0.2-3), FastCAR from git.web.rug.nl/P278949/FastCAR at 42b2d340c53e5bf9fb1a4e1a9a4c4905199ad432 (SHA tested), R CMD INSTALL, FastCAR 0.1.0 version check. The first build exited 0 but printed "getcwd() failed" (the step removed its clone directory while inside it; the checks still ran and passed); fixed with `cd /` before R CMD INSTALL and rebuilt (image d87f1d9ac7cf, no getcwd messages). Installed packages 0.3 vs 0.4: identical except the four additions (FastCAR, qlcMatrix, slam, sparsesvd); SoupX 1.6.2, celda 1.28.0, Seurat 5.5.1, edgeR 4.10.5 unchanged.

**Regression:** seed 1, c6_f0.10, sample 33 (04_methods_sample.R: OSCA profile, SoupX auto, SoupX marker-guided, DecontX) rerun in 0.4 (185 s, peak 4.21 GiB) after backing up the 0.3 output: the saved object is identical() to the 0.3 one, whole and per component; the CSV differs only in `seconds` (179 -> 183); soupx_auto_same_as_previous = TRUE. Passed. Current image now ambient-r:0.4 (project rules, README.md, run_steps.sh default).

### Phase 4b, Step 4b.1: check 04u (FastCAR feasibility) STOPPED on an out-of-memory kill

**Run** (IMAGE=ambient-r:0.4; results/checks/04u_fastcar_feasibility/ steps.txt + steps_test.txt, logs/): f0 x 11 samples and seed 1 group B at c6_f0.10 (6) completed (exit 0); **fc_c1_f0.10_33 exit 137 (killed at the 10 GiB cap, peak anon 9.93 GiB, 139 s); the runner stopped; the other 5 c1_f0.10 steps did not run.** The R log is empty (04u prints only at the end); the memory trace rises from a ~3.7 GiB plateau to 9.8 GiB in the last ~60 s, so the failing part (describe, determine, remove, or the wrapper's copies) was not identified. Sizes (sample 33): noncell 551,671 barcodes, nnz 38M at c6_f0.10 / 75M at c1_f0.10 (0.84 GiB as dgCMatrix), cells nnz 19M; oracle window [1012, 4039] at c1_f0.10 holds 50,172 barcodes with 52M non-zeros. The wrapper holds noncell + full (cbind) + the oracle subset, and determine.background.to.remove() subsets again and builds a `!= 0` copy. Not fixed; options put to the author.

**Results so far (17 sample x scenario units, 2 variants each).**
- Primary (recommended cutoff): f0 recommendation unavailable in samples 28 and 35 (no grid cutoff has any gene above the 0.05 threshold); c6_f0.10 sample 28: FastCAR's profile is NA at cutoffs 10 and 20 (no barcode below them), max() is NA and match() returns the first row, so recommend gives 10 with 0 barcodes in range -> classed "range too small" by 04u. The 500 cap binds in 4 of 14 runs with a recommendation (f0 33, 34, 36; c6_f0.10 17) [Later: 5 of 14; c6_f0.10 24 had been missed (2026-10-11).]; 5 more at 470-490. Cutoffs mostly lie far above the peak window at f0 (e.g. sample 17: cutoff 410 vs window [22, 86]); pool 24 at c6_f0.10: 470 inside [382, 1525]. Barcodes in range 0.48-0.58M; 1-143 genes corrected (1 for pool 24 at c6_f0.10).
- Oracle-informed: completes everywhere so far; 73-2,320 genes corrected; counts removed 1.6M-46M per sample (pool 24 at c6_f0.10: 42-46M).
- Called cells in range: 0 in every run.
- Time per step (both variants, incl. load): f0 37-191 s (mean 93 s), c6_f0.10 153-363 s (mean 242 s); remove.background() up to 290 s (oracle, pool 24). Peak 1.9-6.0 GiB (completed steps).

**Provisional projection** (both variants, one process per unit): 55 f0 units x 93 s + 196 grid group B units x 242 s + 4b (11 base null x 93 s + 234 contaminated units x 242 s) ~ 1.4 + 13.2 + 16.0 = ~31 h, below the 40 h rule; not final (c1_f0.10 unmeasured and failing; c6_f0.20 and c1 are heavier). Design G marked provisional.

## 2026-10-10/11

### Phase 4b, Step 4b.1: 04u OOM diagnosed; wrapper fix FAILED the identity check (stopped)

**Diagnostic (approved).** 04u got progress + memory marks (R heap in use and max since the previous mark, gc(reset = TRUE), to stderr). Rerun of c1_f0.10 sample 33 (logs_diag/): load 1.95, assembly 2.37, primary describe 3.36, determine 4.09, remove 3.92 GiB max; oracle subset 3.52; **killed inside the oracle determine.background.to.remove() call**, entered with 3.29 GiB held by the wrapper (sample, non-cell, full = cbind, oracle subset). Isolated (window-only matrix, 52M non-zeros, everything else freed, 0.72 GiB held): the peak is in qlcMatrix::rowMax() (FastCAR's dependency): as.simple_triplet_matrix 5.10 GiB, slam::rollup(max) 6.07 GiB; the `!= 0` occurrences 1.11 GiB. FastCAR's own call needs ~5.4 GiB above what it is given at c1_f0.10 pool 24; the wrapper's 3.3 GiB pushed it over the cap.

**Wrapper fix tried: FastCAR given only the barcodes it uses** (total < 500 for primary; the window for oracle) and the large objects freed. **Identity check FAILED** (old vs new logic, seed 1 c6_f0.10 sample 33): primary cutoff 470 -> 500, genes corrected 1 -> 14,637, counts removed 76,202 -> 37.4M; oracle 2,161 -> 17,607 genes, 41.9M -> 54.4M; profiles and corrected matrices not identical. Peak memory fell (oracle determine 6.38 -> 4.72 GiB) but remove.background() took 33 + 18 min. **Cause:** FastCAR counts empty droplets as table((colSums < cutoff) & (colSums > 0))[2]; with a restricted input every column is TRUE, the table has one level, [2] is NA, the 0.05 threshold (backGroundMax[prob < 0.05] = 0) never applies, and every gene seen in the empties is corrected. describe() has the same construct (NA at the cutoff equal to the input's maximum). The earlier claim that restricted inputs give identical outputs was wrong. Work stopped per the project rule (if a step fails, stop); fix not used.
- The new-logic run of f0 sample 29 was still running after ~22 h (inflated gene loop) and was stopped (no files deleted).
- The new-logic c6_f0.10 sample 33 run had overwritten 04u's stored CSV and profile; the old-logic rerun reproduces the original exactly (columns 1-17; f0 29 CSV and profile identical too), so the originals were restored from the backup and the old-logic profile.
- analysis/checks/04v_fastcar_no_recommendation.R written, not run: it uses the same restricted input and would hit the same bug.

**Proposed fix (awaiting approval):** keep the restricted inputs but append one all-zero column (it is "< cutoff" but not "> 0", so the table regains its FALSE level, while per-gene maxima, occurrences and nEmpty are unchanged); rerun the identity check on both samples first. (Not approved; see 2026-10-11.)

## 2026-10-11

### Phase 4b, Step 4b.1: FastCAR source verified from the pin; variant proposal; wrapper-only memory fix passes identity

**Source verification** (done inside ambient-r:0.4 against the 42b2d34 clone): the four installed functions are identical (deparse) to R/FastCAR_Base.R at 42b2d34 (261 lines; remove.background 28-49, determine.background.to.remove 52-69, describe.ambient.RNA.sequence 194-215, recommend.empty.cutoff 247-251); helper qlcMatrix::rowMax from the qlcMatrix 0.9.9 tarball, R/utils.R 121-142 (as.simple_triplet_matrix(drop0(X)) + slam::rollup(Y, 2, FUN = max)). Toy tests in 0.4: (a) without a FALSE level table(...)[2] is NA and every gene seen in the empties is corrected; (d) a 0-UMI column falls in the FALSE level and restores the normal output; (e) recommend.empty.cutoff() returns the first grid cutoff (10) when all counts are 0, and the first NA row when the profile has NA.

**Version:** DESCRIPTION 0.1.0 at 42b2d34 (last changed 2020-03-26). README changelog "v0.2" (since 2020-04-27): writer still commented out (lines 175-189); per-cell readout describe.correction.effect() (added a620b4e) calls determine with 4 arguments and errors ("unused argument (contaminationChanceCutoff)"); only input check = remove.background's dgCMatrix check (29-33).

**README conflict:** at 42b2d34 the settings code block is emptyDropletCutoff = 150, contaminationChanceCutoff = 0.005 (lines 98-101; changed from 100 / 0.05 in 42b2d34 itself); prose line 80 still says "100 works fine"; describe example uses 0.05 (line 45); README line 105 calls determine with 4 arguments (errors at this commit). Proposal (fixed 100 / 0.05 primary; recommended secondary; oracle-informed) added to the design as PROPOSED with this conflict marked [decide]. Outcome labels kept (c6_f0.10 sample 28 "range too small"; cause noted in the design).

**Memory fix, wrapper only:** 04u again gives FastCAR exactly the first version's matrices (`full`; full[, n_full >= lo] for oracle); only the wrapper's copies are freed (sample and non-cell matrix after `full` is built; `full` before the oracle call). Variants renamed recommended (former "primary" rows) / fixed_100 (new, cutoff 100, 0.05) / oracle_informed. 04v changed to the full matrix too (it had the same restricted-input bug; not yet run).

**Identity check PASSED** (logs_ident/; c6_f0.10 sample 33 218 s, peak 5.59 GiB; f0 sample 29 176 s, 2.90 GiB): against the old-logic outputs, recommended and oracle-informed profiles and corrected matrices identical(), genes corrected and counts removed equal; every CSV field and both describe profiles identical. fixed_100 corrected 0 genes in both samples. Then started (logs_v2/): c1_f0.10 x 6 (sample 33 first), c6_f0.20 sample 34, reruns of the other 15 completed units (adds fixed_100; recommended / oracle checked against the backed-up CSVs), 04v on f0 28 and 35.

### Phase 4b, Step 4b.1: 04u completed (three variants, 24 units), 04v, FastCAR projection

**Author clarification (2026-10-11):** the approved memory plan is the wrapper-only one (FastCAR's inputs exactly as in the original 04u); the zero-column fix is NOT approved (never applied; fallback only if the wrapper-only fix does not fit). The wrapper-only fix (a63d4e7) is that plan; identity passed (entry above).

**Runs** (logs_v2/; all exit 0): c1_f0.10 x 6, c6_f0.20 sample 34, reruns of 15 completed units, 04v x 2. c1_f0.10 sample 33 rerun fits: poller peak 8.63 GiB, but R's own max-used during the oracle determine reached 10.24 GiB (not all allocated pages resident); c1_f0.10 sample 28 peaked at 9.93 GiB (poller), at the cap. Reruns vs backed-up CSVs: 30 variant rows (15 units, recommended + oracle) and 18 describe profiles identical.

**Results (seed 1, 24 units):**
- recommended: 17 completed, 2 recommendation unavailable (f0 28, 35), 5 range too small (c6_f0.10 28; c1_f0.10 17, 24, 28, 37: no barcode below 10 / 20 UMIs at high k, NA profile, cutoff 10). Cap (= 500) binds in 5 of 22 runs with a cutoff (f0 33, 34, 36; c6_f0.10 17, 24; the earlier "4 of 14" missed c6_f0.10 24, so it was 5 of 14); 470-490 in 5 more.
- fixed_100: 23 completed (7 with 0 genes corrected: f0 28, 29, 33, 34, 35; c6_f0.10 33, 34), 1 range too small (c1_f0.10 28: no barcode < 100).
- oracle-informed: 24 completed; 73-4,256 genes, up to 61.9M counts removed per sample.
- Called cells in range: 0 everywhere.
- Mean step (all three variants): f0 95 s, c6_f0.10 198 s, c1_f0.10 412 s, c6_f0.20 269 s; peaks 1.3-3.9 / 4.0-5.6 / 6.1-9.9 / 6.0 GiB.

**04v** (results/checks/04v_fastcar_no_recommendation/): f0 samples 28 and 35, determine at all 50 grid cutoffs: 0 genes corrected at every cutoff (max occurrence share 0.0454 / 0.0470 < 0.05). Proposal in the design: "completed, 0 genes corrected" (passes uncorrected, flagged; not a failure). If counted as failures instead (recommended): >= 33 of 40 grid units fail (f0 in all seeds; seeds 1, 3, 4, 5 entirely via group A reuse; seed 2 depends on contaminated 28 / 35), no f0 baseline anywhere; 4b f = 0 null all 40 runs, mismatch 24 of 30 units. Not decided.

**Projection** (496 units, conservative mapping, design G): all three variants ~29.8 h (recommended 7.2, fixed-100 1.3, oracle 18.6 h of FastCAR calls; per unit ~16-21 s load / assembly); <= 40 h, so the oracle-informed variant would run the full grid under the rule. Design G updated (method runs ~66 h total).

### Phase 4b, Step 4b.1: FastCAR decisions applied; per-variant processes; re-timed at 0.005

**Decisions (author, 2026-10-11), applied to the DRAFT design (section A):** primary fixed 150 / 0.005 (README code block at 42b2d34, the FastCAR authors' last explicit settings; 0.005 x 1,000 cells = 5 cells = "2-3 cells per group", README lines 84-87); secondary fixed 100 / 0.05 (README prose line 80); recommended at 0.005 (describe and determine); oracle-informed at 0.005. README lines 80, 89-91, 98-101 quoted. F1-F3 judged on the primary; others reported alongside, labelled. Outcome labels follow FastCAR's code: a returned cutoff (incl. the fallback 10) is a recommendation, fallbacks flagged; "recommendation unavailable" only on an error or NA; "completed, 0 genes corrected" for every variant (not a failure); "range too small" stays a failure.

**04u rewritten: one variant of one sample per R process** (VARIANT, CUTOFF, CC; outputs results/checks/04u_fastcar_feasibility/v2/); inputs unchanged (full; oracle full[, >= lo]); `full` also freed before remove.background().

**Identity (logs_v3/):** c1_f0.10 samples 33 and 28, recommended / fixed 100 / oracle at 0.05 in separate processes: all CSV fields and both describe profiles identical to the stored combined runs. Peak did not drop for the oracle-informed variant: 9.76 GiB (33; combined 8.63) and 9.91 GiB (28; combined 9.93); the peak is inside FastCAR's own rowMax on the window input, which process separation cannot change. Recommended 2.95-6.21 GiB, fixed 100 2.85-5.19 GiB.

**Relabelled stored 0.05 results (24 units):** recommended 17 completed, 2 completed with 0 genes (f0 28 and 35: rerun under the new rules, fallback cutoff 10, 461k / 490k barcodes in range, 0 genes), 5 range too small (c6_f0.10 28; c1_f0.10 17, 24, 28, 37), 0 unavailable; 7 fallbacks flagged. fixed 100: 16 completed, 7 completed with 0 genes, 1 range too small. oracle: 24 completed.

**Re-timed at 0.005** (process seconds / peak GiB / genes): c1_f0.10 33 fixed 150 79 / 2.85 / 453, recommended 129 / 2.95 / 491 (cutoff 470), oracle 618 / 9.76 / 9,419; c6_f0.20 34: 65 / 2.28 / 267, 99 / 2.46 / 291 (cutoff 490), 588 / 5.77 / 8,296; c6_f0.10 34: 46 / 1.84 / 187, 81 / 2.27 / 235 (cutoff 500, cap), 504 / 5.01 / 7,522. All completed.

**Projection** (design G): all four variants on the full grid ~96 h (conservative) / ~68 h (scaled) > 40 h -> oracle-informed restricted (f0 + c = 6 + 4b): 58.3 / 31.8 h; FastCAR total ~82 / ~54 h; method runs total ~90-118 h.

### Phase 4b design rewritten to the final specification (DRAFT, awaiting freeze)

The author's final specification supersedes all earlier Phase 4b / Phase 5 instructions where they conflict. Phase 5 and Phase 6 are deferred. Nothing runs until the freeze is approved.

**File:** docs/phase4b5_design.md renamed to docs/phase4b_design.md (git mv) and rewritten: 0 scope; A FastCAR; B equal contamination; C composition mismatch; D data-derived clusters (primary grid only); E matched-error recovery; F statements and rules; G order, compute, disk; "Deferred: Phase 5". Section P (Phase 5) removed; Phase 5 will use freshly generated held-out data (new seeds from never-used splits, plus at least one scenario family not seen in 4b), because 4b results will have been read. Removed as Phase-5-only: data-cluster runs on 4b scenarios, the Phase 5 ordering, Phase 5 feature rationale.

**Decisions recorded (from the specification):**
- FastCAR grid variants: PRIMARY fixed 150 / 0.005, SECONDARY fixed 100 / 0.05, RECOMMENDED (recommend.empty.cutoff() at 0.005). README lines 80, 89-91, 98-101 quoted.
- **Oracle-informed (peak-window) cutoff removed from the grid.** Reason: FastCAR subtracts each gene's maximum among the empty droplets below the cutoff, and the README (lines 81-82) warns that a higher cutoff raises that maximum and risks over-correction; at 0.005 the peak window corrected 7,522-9,419 genes vs 187-491 for the other variants on the same units (04u), so it is not a best case. Kept only as a "cutoff sensitivity demonstration (not a best case)": seed 1, f0 + the four c = 6 scenarios at 0.005, plus the existing 04u 0.05 results; excluded from every statement and summary table. The 40 h runtime rule is dropped.
- **FastCAR's inputs are never modified** (failed restricted-input attempt and cause: this log, 2026-10-10/11). Each variant in its own R process.
- Outcome labels as decided 2026-10-11, plus "tool failure (memory cap 10 GiB)".
- B: one contamination draw per sample (rng_seed(0, 9, sample)), independent of split and group, stored as an added layer and reused by the null and planted versions; f = 0 null for every method incl. the FastCAR variants; common-profile control only if E1 fails.
- C: k_j and added totals identical to the anchor by construction (the anchor's non-cell matrix and per-cell A_c are reused; only Multinomial(A_c, q_cell) is drawn), with a composition-only check.
- Statements F1-F3, E1, E2, M1, M2, D1 (D2 descriptive); holds = seed mean AND >= 3 of n seeds; E1 judged on the 40 null runs; M1 operationalised per side of the anchor (to confirm at freeze).
- Known exceptions: Phase 4 allowance rules, cap 2 across 4b. Robust version of every main table. Atomic writes + one 0.4 DE identity check as safeguards before any run.
- Compute (design G): ~3.8 h generation, ~3.9 h checks, ~51-52 h method runs, ~7 h DE / analysis; ~43 GB disk.

### Phase 4b design FROZEN (docs/phase4b_design.md, AGREED)

Freeze-review edits (author), applied before marking AGREED:
1. **F1 uses OR**, as S2 in Phase 4: FastCAR PRIMARY class B excess (without Hb) <= 10% of None's OR <= 5 genes at every c = 6 f > 0. The earlier AND (in the author's 2026-10-10 decision and in the drafts) was an error by the author, corrected here.
2. **M1 replaced** by M1a (w_cell 0.5 -> 0.25 -> 0 at c6 f0.10: SoupX marker-guided class B excess without Hb rises at each step; judged on the scenario-truth set, anchor reported) and M1b (0.5 -> 0.75 -> 1: its class C fold-change bias becomes more negative at each step; judged on scenario truth, both sets reported). Rationale: cells with less Hb than the soup -> Hb-guided rho underestimated -> under-correction; more Hb -> over-correction. Each step checked separately; the statement holds if both steps hold, fails if either fails.
3. **Verdicts:** holds = seed mean AND >= 3 of n seeds support; fails = seed mean AND >= 3 of n against; otherwise inconclusive; < 3 seeds not assessable. E1 keeps its 40-run definition (difference < 3 holds, >= 3 fails).
4. Judged: F1, E1, E2, M1a, M1b, M2, D1. Descriptive: F2, F3, D2.
5. Matched-error refits re-estimated (~2.9 h refits + ~0.5 h analysis; G total DE / analysis ~8.4 h).
6. Atomic writes through one shared helper save_atomic() (temp file + rename), identity-checked on one rerun unit per script type (generator, 04k, methods, FastCAR, DE, summary).

**Frozen:** docs/phase4b_design.md marked AGREED 2026-10-11. Next: step 2 (safeguards), then stop before the long runs.

### Phase 4b step 2 (safeguards) done: save_atomic(), identity checks, 0.4 DE check

Status at commit 4110c54: Phase 4b in progress (design frozen), Phase 5 / 6 deferred (fresh held-out data later).

**save_atomic()** (analysis/sim_helpers.R): writer(x, tmp, ...) to a temporary file in the target folder (name keeps the extension), then file.rename onto the target; on any error the temp file is removed and the old target is untouched. Unit test: a writer that writes a partial file and then errors leaves the old file identical and no temp file; rds, csv and writeLines round-trips correct. Every output write on the run path now uses it (34 sites): 04_sim_generate.R (3), checks/04k_sim_checks.R (5, via H$save_atomic: 04k sources the helpers into its own environment), 04_methods_sample.R (2), checks/04u_fastcar_feasibility.R (3), 04_methods_de.R (9), 04_grid_summary.R (8, incl. ggsave PNG / PDF via a wrapper), 04_sens_compare.R (4). No direct saveRDS / write.csv / writeLines / ggsave left in these scripts.

**Identity checks** (results/checks/safeguards/steps.txt, logs/; image ambient-r:0.4; references backed up first; all exit 0):
- generator (seed 1, c6_f0.10, sample 37, OUT_FILE): rds byte-identical to the stored scenario file (40 s, 1.90 GiB);
- 04k (same unit): CSV identical except `seconds`;
- methods (04_methods_sample.R, same unit): rds byte-identical; CSV identical except `seconds`;
- FastCAR (04u, c6_f0.10 sample 34, fixed 150 / 0.005): CSV identical except remove_s / total_s;
- summary (04_grid_summary.R, SET=regress_default): every CSV byte-identical (count_check, failures, rho_f0_vs_implied, primary and robust stats / per_seed); summary.txt differs only in the timestamp header and run-time line;
- compare (04_sens_compare.R, SET=legacy): diffs / statements byte-identical; compare.txt identical except the timestamp line;
- no .tmp* files left in results/ or data/intermediate/.

**0.4 DE check** (04_methods_de.R in 0.4 with save_atomic, seed 1, SCENARIOS=f0,c6_f0.10, all 7 methods, SET=safeguard_de04 -> results/04_sens/safeguard_de04/seed1; 170 s, 1.12 GiB) vs the stored 0.3 primary results (rows of f0 and c6_f0.10): scores.csv (14 rows), scores_by_type.csv (56), planted_genes.csv (7,560), rho.csv (6), rho_no_pool24.csv (3), rho_per_sample.csv (18), rho_f0_vs_implied.csv (11) all identical; failures.csv empty for these scenarios in both (the stored file's 5 rows are c1_f0.10). Passed. Step 2 complete; stopped before step 3 (long runs).

### Phase 4b step 3 (FastCAR on the primary grid) started

**Approved with conditions** (author): order PRIMARY -> SECONDARY -> RECOMMENDED -> oracle demonstration; record-and-continue on the defined outcome labels (range too small, completed 0 genes, fallback flagged, memory-cap failure), stop on anything else; resume only from final atomic outputs; the three 0.005 04u units must reproduce genes corrected and counts removed; checkpoint after seed 1 (all three variants), then seeds 2-5 unless something is unexpected; memory poller on every step; disk checked.

**Code:**
- analysis/04b_fastcar_sample.R (new): one variant of one sample per R process; FastCAR logic and inputs as 04u; saves the pseudo-bulk of the corrected counts (pb_sample) + FastCAR profile (rds) and a one-row CSV written last (save_atomic); guards: group A at f > 0 stops; oracle only seed 1, f0 / c = 6; determine / remove errors are not caught.
- scripts/run_steps.sh: opt-in ALLOW_EXIT=137 (memory-cap kill logged "MEMCAP" = tool failure, list continues; other non-zero exits still stop) and per-step DONE_FILE (skip only if that final file exists).
- scripts/make_fastcar_steps.sh (new): results/04b_fastcar/steps/3a_seed1.txt (159 = 53 units x 3 variants), 3b_seeds2to5.txt (594; per variant 53 + 46 + 46 + 53), 3c_oracle.txt (35). 251 units per grid variant. Seed 1 runs all three variants first (checkpoint), then seeds 2-5 PRIMARY, then SECONDARY, then RECOMMENDED, then the oracle demonstration.

## 2026-10-12

### Phase 4b step 3a (seed 1, three variants) done; checkpoint passed; 3b + 3c launched

**3a run** (results/04b_fastcar/steps/3a_seed1.txt, logs/3a/; image ambient-r:0.4, ALLOW_EXIT=137): 2026-10-11 13:45-16:44 UTC, 159 steps, all exit 0, ALL STEPS DONE; ~3.0 h of process time; no MEMCAP; max peak anon 6.40 GiB (recommended c1_f0.10 sample 28). All 53 units per variant have the final CSV and the rds; no temp files.

**Outcome labels** (all within the defined set; nothing stopped):

| Variant | completed | completed, 0 genes | range too small | fallback |
|---|---|---|---|---|
| primary (150 / 0.005) | 53 | 0 | 0 | 0 |
| secondary (100 / 0.05) | 41 | 11 | 1 (c1_f0.10 28) | 0 |
| recommended (0.005) | 37 | 0 | 16 | 16 |

Secondary 0-gene units: f0 28, 29, 33, 34, 35; c6_f0.02 / f0.05 / f0.10 samples 33, 34.

**Per variant** (genes corrected over units with a value; run time and peak anon from logs/3a/steps_summary.txt):

| Variant | genes corrected min / median / max (n) | seconds min-max (total) | peak GiB min-max |
|---|---|---|---|
| primary | 128 / 412 / 2,768 (53) | 30-336 (1.25 h) | 1.16-6.37 |
| secondary | 0 / 17.5 / 194 (52) | 10-55 (0.37 h) | 1.16-5.18 |
| recommended | 193 / 344 / 1,377 (37) | 49-165 (1.37 h) | 1.27-6.40 |

**04u reproduction** (approval condition): the three 0.005 units (c1_f0.10 33, c6_f0.20 34, c6_f0.10 34) give identical cutoff, genes corrected and counts removed to 04u v2, primary and recommended (453 / 8,339,787 and 470 / 491 / 10,499,558; 267 / 6,094,940 and 490 / 291 / 7,897,813; 187 / 4,549,203 and 500 / 235 / 7,809,565). Passed.

**Recommended variant: interpretation (author, 2026-10-12; not unexpected, both are recommend.empty.cutoff() mechanisms seen in 04u, at grid scale):**
- **16 range too small (fallback to cutoff 10)**, all group B at f > 0 (c1_f0.02 24, 28; c1_f0.05 17, 24, 28, 37; c1_f0.10 17, 24, 28, 37; c6_f0.05 28; c6_f0.10 28; c6_f0.20 17, 24, 28, 37): no barcodes below the lowest grid cutoffs in contaminated group B samples -> nEmpty NA -> describe profile NA -> max() without na.rm is NA -> match() takes the first row (10). A finding about the tool's recommendation under high ambient RNA (the FastCAR counterpart of the SoupX default-range failure).
- **28 of 53 cutoffs at 500** (others: 490 x5, 470 x2, 480, 450; 10 x16): at 0.005 the correctable-gene count tends to rise up to the grid maximum, so the "first maximum" is the README grid's upper limit. To report: the recommended variant at 0.005 is largely grid-bound.
- **Descriptive check** (stored describe profiles, sample<N>_profile.csv, column genesContaminating over cutoffs 10-500): of the 28 units at 500, 28 / 28 are non-decreasing over the grid, and in all 28 the maximum is unique at 500 (still rising at the grid's end). Count at 10 -> 500 ranges from 85 -> 280 to 252 -> 1,373. No decision rests on this.

**Checkpoint passed** (author approved 2026-10-12): continue to seeds 2-5.

**Launched** (detached; one chain, same stop rules; 3c starts only if 3b ends ALL STEPS DONE / exit 0): 3b_seeds2to5.txt (594 steps; PRIMARY s2-s5 = 198, then SECONDARY 198, then RECOMMENDED 198), logs results/04b_fastcar/logs/3b/; then 3c_oracle.txt (35 steps, oracle-informed cutoff demonstration, seed 1, f0 + c = 6; not a best case), logs logs/3c/. Runner output: results/04b_fastcar/logs_3b3c.out.

### Phase 4b step 3 (FastCAR grid 3b + oracle demonstration 3c) done; step-3 summary

**Runs** (ambient-r:0.4, ALLOW_EXIT=137, one variant of one sample per R process, poller on every step): 3b 594 steps (~01:09-12:55 UTC, logs/3b/) and 3c 35 steps (12:55-17:01 UTC, logs/3c/): both ALL STEPS DONE, every step exit 0, no MEMCAP, nothing STOPPED; no temp files. With 3a: 788 units (251 per grid variant + 35 oracle), each with its final CSV. Numbers from analysis/checks/04w_fastcar_step3_summary.py (plain Python; reads per-unit CSVs, describe profiles and steps_summary.txt files; output results/04b_fastcar/step3_summary.txt).

**Outcomes per variant (all 5 seeds; 251 units = 53 + 53 + 46 + 46 + 53):**

| Variant | completed | completed, 0 genes | range too small (failure) | fallback flagged |
|---|---|---|---|---|
| primary (150 / 0.005) | 251 | 0 | 0 | 0 |
| secondary (100 / 0.05) | 202 | 46 | 3 | 0 |
| recommended (0.005) | 175 | 0 | 76 | 76 |
| oracle demo (seed 1, f0 + c = 6) | 35 / 35 | 0 | 0 | - |

No "recommendation unavailable" and no memory-cap failure anywhere.

**Failures ("range too small"):**
- primary: none.
- secondary: c1_f0.10 sample 28 in seeds 1, 2, 5 (no barcode below 100; the seeds where sample 28 is in group B and the Phase 4 SoupX default range is empty).
- recommended (all fallback to cutoff 10 via the NA describe profile), per seed s1-s5: c1_f0.02 2 / 3 / 2 / 1 / 2 (10); c1_f0.05 4 / 4 / 4 / 3 / 5 (20); c1_f0.10 4 / 5 / 4 / 3 / 5 (21); c6_f0.05 1 / 1 / 0 / 0 / 1 (3); c6_f0.10 1 / 2 / 1 / 0 / 2 (6); c6_f0.20 4 / 3 / 3 / 2 / 4 (16); f0 and c6_f0.02 0; per seed 16 / 18 / 14 / 9 / 19 (76). Group B units per scenario at f > 0: 6 / 6 / 5 / 5 / 6. All 76 are group B at f > 0; recurring samples 16, 17, 24, 28, 36, 37 (25, 29 once each). At c1_f0.10 3-5 of 5-6 group B samples fail per seed.
- Secondary 0-gene units (not failures): f0 samples 28, 29, 33, 34, 35 in every seed (25), and pool 24 group B samples (33 / 34 / 35) at c6_f0.02, f0.05 and f0.10 (21); never at c = 1 or c6_f0.20.

**Genes corrected** (units with a value):

| Variant | all seeds min / median / max (n) | f0 max | group B f > 0 median | per-seed medians s1-s5 |
|---|---|---|---|---|
| primary | 128 / 451 / 2,777 (251) | 339 | 599 | 412 / 460 / 467 / 338 / 490 |
| secondary | 0 / 32 / 195 (248) | 5 | 48 | 17.5 / 36 / 35 / 5.5 / 37.5 |
| recommended | 193 / 479 / 1,387 (175) | 731 | 552.5 | 344 / 529 / 496 / 344 / 520 |
| oracle demo | 712 / 5,128 / 8,296 (35) | 6,641 | 6,063.5 | - |

Group A at f > 0 reuses f0 (not rerun), so "f0 max" covers every group A unit.

**Recommended cutoffs** (251 units): 10 x 76 (all fallbacks), 500 x 134, 490 x 23, 480 x 7, 450 x 5, 460 x 2, 470 x 2, 440 x 1, 430 x 1. Of the 175 non-fallback cutoffs, 134 (77%) are at the grid maximum 500; at 500 per seed 28 / 26 / 25 / 29 / 26. All 134 units at 500 have a non-decreasing genesContaminating profile over 10-500 and are still rising from 490 to 500. The recommended variant at 0.005 is grid-bound when it does not fall back.

**Time and peak memory** (per step, all seeds incl. 3a):

| Variant | seconds min / median / max | total process time | peak GiB min / median / max (max unit) |
|---|---|---|---|
| primary | 30 / 77 / 336 | 6.13 h | 1.16 / 2.20 / 6.37 (s2 c1_f0.10 24) |
| secondary | 10 / 20 / 65 | 1.76 h | 1.16 / 1.98 / 5.18 (s1 c1_f0.05 24) |
| recommended | 46 / 91 / 286 | 6.85 h | 1.25 / 2.52 / 6.40 (s2, s5 c1_f0.10 28) |
| oracle demo | 134 / 400 / 979 | 4.10 h | 1.13 / 2.82 / 5.95 (c6_f0.20 33) |

Total 18.8 h of process time (3b 11.8 h, 3c 4.1 h wall clock). Max peak 6.40 GiB, 3.6 GiB under the cap.

**Oracle-informed cutoff demonstration** (seed 1, f0 + c6 f 0.02-0.20 at 0.005; not a best case, excluded from every statement and summary table): 35 / 35 completed; cutoffs 43-2,396 (rising with f: f0 43-1,170, c6_f0.20 1,114-2,396); genes corrected 712-8,296, 3.6-51.9x the primary on the same unit (largest ratios at f0); up to 65.0M counts removed per sample (c6_f0.20). Confirms the reason it was removed from the grid (README lines 81-82).

**Units with > 1,000 genes corrected** (oracle excluded): 94 units, all group B at f > 0; none at f0, none in group A, none in secondary. Primary: 63 (cutoff 150 throughout), at c1_f0.02 / f0.05 / f0.10, c6_f0.10 and c6_f0.20, maximum sample 28 at c1_f0.10 (2,763-2,777). Recommended: 31 (cutoff 500 in every case), at c1_f0.02, c1_f0.05, c6_f0.10 and c6_f0.20, maximum 1,377-1,387 (sample 17, c1_f0.02). Selected rows only; full per-unit list with counts removed, barcodes and UMIs in range in results/04b_fastcar/step3_summary.txt (generated by `analysis/checks/04w_fastcar_step3_summary.py`).

**Why (as far as clear from the outputs):**
- Contamination in the empties, not the seed: every unit is a contaminated group B sample, and the list repeats by sample x scenario across seeds with near-identical counts. For the fixed cutoffs the barcodes and UMIs in range are identical across seeds for the same sample x scenario (empty-droplet totals are deterministic, round(k_j n), phase4_design.md line 321); only the cell side differs by seed.
- Added soup in the empties: they gain k_j x their count, so more genes pass FastCAR's occurrence threshold (0.005 of empties below the cutoff). Primary group B median rises with f (c6 407 -> 440 -> 603 -> 1,124; c1 644 -> 1,323 -> 1,856). c = 1 needs a larger k_j to reach the same f, so the empties carry more soup at c = 1 than at c = 6 for the same f; hence most > 1,000 units are at c = 1.
- Sample 28 is the extreme (2,768-2,777 at c1_f0.10, with only 158k barcodes left below 150): its empties are pushed above the low cutoffs most; the same sample whose range is too small for the secondary and recommended variants and whose SoupX default range was empty in Phase 4.
- Recommended: all 31 are at the grid maximum 500 (a higher cutoff includes more and richer empties). They appear at c1_f0.02 and c6_f0.10, not at higher f, because at higher f the same samples fall back to cutoff 10 (range too small); that is also why the recommended group B medians are not monotone in f (c6_f0.10 1,283, c6_f0.20 293 over units that completed).
- No anomaly found: all > 1,000 units have outcome "completed" and ok TRUE. Whether these corrections cost class A / C genes is a step-8 (DE and scoring) question.

Step 3 complete. Stopped before step 4.

### Phase 4b step 4 (data-derived clusters on the primary grid) started

**Approved with conditions** (author): (1) regression first: atlas setting byte-identical to the stored Phase 4 result (seed 1, c6_f0.10, sample 37, all three tools), any difference stops; (2) seed 1 f0 samples 29 and 37 reproduce 04t's cluster counts and ARI exactly, and one rerun unit gives identical clusters and outputs; (3) frozen rules: clusters per scenario on each sample's own data, rng_seed(seed, 63, sample), group A reuses f0, default soup ranges (default-range failures recorded, not stops), stop on anything else; (4) seed 1 first, checkpoint summary, then seeds 2-5; (5) detached, ALLOW_EXIT=137, poller.

**Code:**
- analysis/04_method_helpers.R: data_clusters() (04t's Seurat code and settings verbatim; returns labels, n, sizes, ARI all / clean vs atlas, rng, seconds, Seurat version).
- analysis/04_methods_sample.R: opt-in CLUSTERS=data (default atlas, unchanged outputs); outputs to data/intermediate/04b_datacl/ and results/04b_datacl/; rds gains `clusters` (no timing, so reruns can be byte-compared), CSV gains clusters / ari_all / ari_clean / cluster_s; group A at f > 0 stops; any tool failure other than the default-range "undefined soup profile" writes <csv>_UNEXPECTED.csv, no final outputs, exit 1. OUT_DIR / RES_DIR override the output roots (checks only).
- analysis/checks/04x_datacl_checks.R: MODE=regress (md5 of the rds; CSV except seconds / soupx_auto_same_as_previous), repro (04t counts, smallest / largest cluster, ARI as written by write.csv, cluster x atlas table), determinism (two reruns: rds md5, labels, CSV except timings); exits 1 on any FAIL.
- scripts/make_datacl_steps.sh: results/04b_datacl/steps/4_checks.txt (8), 4a_seed1.txt (53; f0 29 / 37 already run by the checks, skipped via DONE_FILE), 4b_seeds2to5.txt (198). 251 grid units.

**Launched** (detached): 4_checks then, only if it ends ALL STEPS DONE, 4a_seed1; 4b waits for the seed-1 checkpoint. Logs results/04b_datacl/logs/{4_checks,4a}/, runner output results/04b_datacl/logs_4.out.

**Checks passed** (results/checks/04b_datacl/{regress,repro,determinism}.txt; all 8 steps exit 0, 17:28-17:43 UTC):
- regress: atlas-mode rerun of seed 1, c6_f0.10, sample 37 (all three tools): rds byte-identical to the stored Phase 4 result (md5 027b73e0...); CSV identical except seconds / same_as_previous.
- repro: seed 1 f0 sample 29: 27 clusters, smallest / largest 35 / 675, ARI 0.541520786754775 / 0.728707339291571; sample 37: 26 clusters, 19 / 372, ARI 0.423462245590748 / 0.599689357152702; rng, Seurat 5.5.1 and the full cluster x atlas tables identical to 04t. Note: design section D says "sample 37 ... 19 clusters"; 04t's own CSV says 26 clusters (19 is the smallest cluster size), so the design text misquotes 04t. Not edited (design frozen); reproduction is against 04t's file.
- determinism: two data-mode reruns of seed 1, c6_f0.10, sample 37: rds byte-identical (md5 96f376a3...), labels identical, CSV identical except timings.
- Unit time ~126-214 s, peak 3.5-5.9 GiB (f0 29: 5.88 GiB).

4a_seed1 started 17:44 UTC (51 steps to run).

## 2026-10-13

### Phase 4b step 4a (seed 1, data clusters) done; seed-1 checkpoint summary

**Run:** results/04b_datacl/logs/4a/steps_summary.txt ends ALL STEPS DONE (17:44-19:57 UTC, 2 h 13 min); 51 steps exit 0, f0 29 / 37 skipped as planned. No MEMCAP, no STOPPED, no `_UNEXPECTED` file under results/ or data/intermediate/04b_datacl/. 53 per-sample CSVs = all seed-1 units (f0 x 11, then 6 group B samples x 7 f > 0 scenarios).

**Per tool (53 units):** SoupX automatic 52 ok, 1 failed; SoupX marker-guided 52 ok, 1 failed; DecontX 53 ok. The one failure, both SoupX: c1_f0.10, sample 28 (group B), "undefined soup profile (no UMIs in 0 < UMIs < 100)" (OSCA range 0 bc / 0 UMIs); DecontX ran (rho 0.139). A default-range failure, recorded not stopped (frozen rule). Identical to Phase 4 seed 1 (results/04_methods/seed1: same unit, same error, same two tools, DecontX ok, nothing else failed). Expected in seeds 2 and 5 too (sample 28 in group B in seeds 1, 2, 5).

**Clusters** (Seurat 5.5.1, per scenario on each sample's own data): 18-27 per unit (median 20). Per sample (range over scenarios): 16: 21; 17: 20-23; 24: 19-22; 25: 22; 28: 18-20; 29: 27; 33: 18-20; 34: 18-21; 35: 21; 36: 27; 37: 24-27 (group A samples have f0 only). **ARI vs atlas:** all cells 0.341-0.542, clean 0.553-0.729 (highest sample 29, lowest 33 / 36).

**Rho (range over units; Phase 4 atlas-cluster range on the same units):**
- SoupX automatic 0.017-0.256 (Phase 4 0.016-0.240); data - atlas per unit -0.014 to +0.016, median |diff| 0.003.
- SoupX marker-guided 0.019-0.369 (0.019-0.379); -0.029 to +0.014, median |diff| 0.004.
- DecontX 0.041-0.285 (0.040-0.295); -0.044 to +0.003, median |diff| 0.016 (data clusters give DecontX lower rho almost everywhere; largest at c1 / c6 f 0.02-0.10 upper ends, e.g. c1_f0.02 max 0.100 vs 0.136). Descriptive only; scored in the datacl set later.

**Time / memory** (53 units incl. f0 29 / 37 from the checks): 93-214 s per unit, mean 157 s, total 2.32 h; peak anon 3.44-6.74 GiB (max c1_f0.10 sample 28, the failed-SoupX unit; next 5.95 GiB c1_f0.10 sample 24); margin to the 10 GiB cap >= 3.2 GiB.

**Checkpoint:** nothing unexpected; failures match Phase 4. Launched 4b (4b_seeds2to5.txt, 198 steps: s2 53, s3 46, s4 46, s5 53; detached, ALLOW_EXIT=137, poller), logs results/04b_datacl/logs/4b/, runner output results/04b_datacl/logs_4b.out. Projected ~8.7 h at 157 s / unit.

**Design erratum** (docs/phase4b_design.md section D, dated line added): sample 37 has 26 clusters in 04t (19 was the smallest cluster's size); rules unchanged. The design is otherwise untouched.

### Phase 4b step 4b (data clusters, seeds 2-5) interrupted; resumed

**Interruption:** the run was interrupted and resumed. The runner died with no STOPPED line; no run_steps.sh, poller or container was left running. Up to that point results/04b_datacl/logs/4b/steps_summary.txt had 131 / 198 lines, all exit=0, no MEMCAP / STOPPED; the last line was dc_s4_c6_f0.05_33 (10:49 UTC).

**Interrupted unit:** dc_s4_c6_f0.05_34 (step 132; seed 4, c6_f0.05, sample 34), started 10:49:09 UTC. Its log holds only startup lines (no error); the poller's last sample was 10:50:34 at 3.27 GiB (about 85 s into a ~160 s unit). It left no final output (no data/intermediate/04b_datacl/seed4/c6_f0.05/sample34.rds, no results/04b_datacl/seed4/c6_f0.05/sample34.csv) and no temporary file: no `.tmp*` files anywhere under results/ or data/intermediate/, and no `_UNEXPECTED` file under 04b_datacl. Partial logs copied to results/04b_datacl/logs/4b/interrupted_2026-10-13/ before the rerun overwrote them.

**Completed units verified:** the 131 summary tags match the first 131 steps of the list, in order. Each has its final rds and a two-line CSV (seed 2-4 trees: 131 CSV, 131 rds, no extras), and every rds passes `gzip -t`. Nothing is rerun, because save_atomic() means an existing final file is complete.

**Resumed** 10:59:59 UTC with the original command (`ALLOW_EXIT=137 ... bash scripts/run_steps.sh results/04b_datacl/steps/4b_seeds2to5.txt results/04b_datacl/logs/4b`; finished units skipped through DONE_FILE). The only change is appending (`>>`) to results/04b_datacl/logs_4b.out instead of overwriting, so the first run's runner output is kept (a "=== RESUMED ..." separator line added). The summary now has 131 "skipped (output exists)" lines after the original 131. dc_s4_c6_f0.05_34 reruns from scratch; 67 units remain after it (68 in all), projected ~3 h at ~160 s / unit. Nothing in the code, step list or design changed.

## 2026-10-14

### Phase 4b step 4 (data clusters, primary grid) done; step-4 summary (seeds 1-5)

**Run:** results/04b_datacl/logs/4b/steps_summary.txt ends ALL STEPS DONE: 198 exit= lines, all exit=0, plus 131 "skipped (output exists)" lines from the 2026-10-13 resume (ignored). No MEMCAP, no STOPPED, no `_UNEXPECTED` file and no `.tmp*` file under results/ or data/intermediate/. 251 per-sample CSVs (seed 1 53, seed 2 53, seed 3 46, seed 4 46, seed 5 53), one row each; 251 rds under data/intermediate/04b_datacl/, all pass `gzip -t`. All 251 units have a runner line, all exit 0.

**Rerun of dc_s4_c6_f0.05_34** (the unit interrupted on 2026-10-13): completed normally on the resume, exit 0, 176 s, peak 4.28 GiB; SoupX auto rho 0.1080, SoupX Hb rho 0.2565, DecontX rho 0.1415; rds (gzip ok) and CSV written.

**Interruptions (timing only, no effect on outputs):** the run was interrupted twice and resumed, and one unit's start time was recorded on a wrong system clock:
- dc_s5_c1_f0.10_33: R timer 7,293 s, runner 7,299 s; active time about 157 s.
- dc_s5_c6_f0.20_37 (the last unit): R 31,616 s, runner 31,621 s; active about 140 s; finished normally after the resume (all three tools ok).
- dc_s5_c6_f0.05_16: runner 7,398 s, but R says 167 s and the memory poller spans 172 s with no gaps (clock stepping after a resume).

These three are excluded from the time statistics. Each unit is deterministic and was shown byte-identical on rerun (04x determinism), and each wrote its outputs through save_atomic(), so they are not rerun.

**Per tool (251 units):**

| Tool | ok | failed | failed units |
|---|---|---|---|
| SoupX automatic | 248 | 3 | c1_f0.10, sample 28, seeds 1, 2, 5 |
| SoupX marker-guided | 248 | 3 | c1_f0.10, sample 28, seeds 1, 2, 5 |
| DecontX | 251 | 0 | - |

All three failures are "undefined soup profile (no UMIs in 0 < UMIs < 100)" (OSCA range 0 bc / 0 UMIs): default-range failures recorded, not stopped (frozen rule). Seeds 3 and 4 have no failures (sample 28 in group A). **Identical to Phase 4's default-range failures unit by unit:** for every tool, the set of units with ok = FALSE is the same in results/04b_datacl and results/04_methods (251 / 251); DecontX ran on all three units, as in Phase 4.

**Clusters** (Seurat 5.5.1, per scenario on each sample's own data): 18-29 per unit, median 21 (per-seed medians 20-21). Per sample (range over its units; f0 range over seeds): 16: 18-21 (19-21); 17: 20-24 (20-23); 24: 18-22 (20-22); 25: 21-23 (22-23); 28: 18-21 (19-21); 29: 24-29 (27-29); 33: 18-20 (19-20); 34: 18-21 (20-21); 35: 18-21 (20-21); 36: 24-28 (27-28); 37: 24-27 (26). The f0 count of a sample varies across seeds, so the planted thinning alone shifts Louvain by a few clusters.

**ARI vs atlas:** all cells 0.324-0.542 (median 0.409), clean 0.551-0.744 (median 0.613). Per-seed medians all-cell 0.369-0.415, clean 0.607-0.624. Highest all-cell: 29 (0.481-0.542) and 17 (0.492-0.517); lowest: 36 (0.324-0.351) and pool 24 (33-35: 0.339-0.381).

**Rho** (range over ok units; Phase 4 atlas-cluster range over the same units; per-unit difference data - atlas):

| Tool | Data clusters | Atlas (Phase 4) | data - atlas | median \|diff\| | median diff | units with diff < 0 |
|---|---|---|---|---|---|---|
| SoupX automatic | 0.017-0.256 | 0.016-0.243 | -0.020 to +0.025 | 0.004 | +0.004 | 36 / 248 |
| SoupX marker-guided | 0.019-0.372 | 0.019-0.385 | -0.029 to +0.020 | 0.003 | +0.000 | 102 / 248 |
| DecontX | 0.039-0.285 | 0.040-0.297 | -0.050 to +0.006 | 0.022 | -0.022 | 233 / 251 |

- Per seed the pattern is the same: SoupX automatic median diff +0.002 to +0.005; marker-guided -0.001 to +0.002; DecontX -0.016 (s1) to -0.027 (s3).
- DecontX median diff by scenario: f0 -0.018; c1 f 0.02 / 0.05 / 0.10: -0.031 / -0.027 / -0.021; c6 f 0.02 / 0.05 / 0.10 / 0.20: -0.032 / -0.028 / -0.023 / -0.008. Largest |diff|: SoupX automatic and marker-guided at c6_f0.20 (+0.025 / -0.029), DecontX at c6_f0.02 (-0.050). Data clusters give DecontX lower rho in 93% of units, smallest effect at c6_f0.20.
- No corrected value above input in any unit.
- Descriptive only; scored in the datacl set at step 8.
- Correction to the seed-1 checkpoint (2026-10-13): on the same 53 units, DecontX's data-cluster minimum is 0.0405 (written 0.041) and its atlas maximum 0.2945 (written 0.295); rounding only.

**Time / memory** (248 units, without the three above): 90-247 s per unit, mean 166 s, total 11.4 h of step time (design projection ~12 h). Per-seed means 157 / 175 / 165 / 167 / 163 s. R's own timer agrees with the runner within 7 s. Peak anon 3.33-6.82 GiB over all 251; highest are c1_f0.10 sample 28 in seeds 2 / 1 / 5 (6.82 / 6.74 / 6.68, the failed-SoupX units) and c1_f0.10 sample 29 seed 2 (6.62); margin to the 10 GiB cap >= 3.1 GiB.

**Step 4 done:** nothing unexpected; failures match Phase 4 exactly. Stopped before step 5 (loader / generator refactor + regression); code changes and regression plan proposed to the author for approval.

### Phase 4b step 5 (loader / generator refactor) approved; R0 records taken

**Approved** (author, 2026-10-14) with:
1. An explicit `rng_layer` column in SIM$scenarios. Implementation detail serving the frozen design, which pins the new RNG layers (9 for equal contamination, 10-15 for mismatch), so a scenario's layer can no longer be its row index. Not a design change; existing rows keep layers 1-8.
2. ALL new scenario rows now (eq_c6_f0.05, eq_null_c6_f0.05, the six mm_*) with loader / method_file handling, so there is one refactor and one full regression. The mismatch generator is NOT written now (step 7, with its own small regression: one existing scenario file per seed regenerated to a separate path, byte-identical).
3. The equal-contamination generator is written now and run only in step 6, where its 04k-style checks run before any method touches the data.

Conditions: R0 before any code change, committed as a check script; diff shown before R1; R1 as proposed plus new guard tests, and any difference stops; after R1, commit, log and stop before step 6.

**R0** (check analysis/checks/04y_refactor_regression.R, committed at **b43cd5a** before any code change; image ambient-r:0.4; step list results/checks/04b_refactor/steps/r0.txt, logs results/checks/04b_refactor/logs/r0/, ALL STEPS DONE):
- results/checks/04b_refactor/r0/files.csv: md5 + size of 279 files under data/intermediate/04_base and data/intermediate/04_sim.
- results/checks/04b_refactor/r0/null.csv: load_sim_sample(NA, "null", s), 11 samples.
- results/checks/04b_refactor/r0/seed{1..5}.csv: 88 rows each (8 Phase 4 scenarios x 11 samples): md5 of the loader output and of each element, group, scenario RNG seed, method_file() decision under 04_methods and 04b_datacl. 0 loader errors and 0 method_file errors; f0 reuse under 04_methods: 25 / 35 / 42 / 42 / 35 rows (seed 1's first pass stored 10 group A f > 0 results of its own).
- 811-1,033 s per seed; peak anon 5.35-7.61 GiB (seeds 1 / 2 / 5 with pool 24 / sample 28 loads), under the 10 GiB cap.

### Phase 4b step 5: three points settled before R1; code committed (f40473e); R1 launched

**1. Code committed before R1** (author): "Phase 4b step 5: refactor, pending R1" = **f40473ee253e5f917aabcfa216e73e57cdfbef35**. The SHA is at the top of the R1 log (results/checks/04b_refactor/logs/r1/commit.txt) and of the step list. If R1 fails, this commit is reverted.

**2. Equal contamination k_j from base libraries:** confirmed. `eq_added` uses shared.rds med_L (median library of the sample's clean base cells) and t_j, because the draw is one per sample and independent of seed. Planting effect measured read-only (planted vs base clean libraries, 5 seeds x 11 samples, mu = 0.05 / 0.95 x med_L): the realised median f in the planted versions is at most +0.00013 above 0.05 (range +0.000004 to +0.00013; groups A and B alike). Phase 4's own realised-minus-target at c6_f0.05 (28 group B rows, base L) is -0.00023 to +0.00018. Step 6 checks: realised median added fraction of clean cells per sample and seed (groups A and B) and in the null version against 0.05 +/- 0.002; outside it stops. The generator records it in each eq scenario file (`f_median_clean_realised_own_L`, on that version's own libraries). Design note added to docs/phase4b_design.md section B (dated, rules unchanged).

**Phase 4 design clarification** (docs/phase4_design.md section 6, dated note, no rule change): the design text says contamination "is sized to the library after planting", but the implementation sizes k_j from the base (unplanted) median library (sh$med_L), in the plans and in the realised-f checks. The measured effect of planting on the realised median f is at most +0.00013 (Phase 4 Poisson spread at c6_f0.05 +/- 0.00023). No Phase 4 result changes; the Phase 4b report addendum notes it in one line.

**3. Uncontaminated f = 0 null for every method:** it was not covered. "null" is a special loader name outside SIM$scenarios, so method_file() and 04_methods_sample.R reject it. The methods and FastCAR scripts always read a seed's plan, so they could not have run eq_null either (missed in the first diff), and FastCAR took k from the plan, so it would have failed on non-primary rows at f > 0. Added before the commit (extra diff approved):
- row 17 `null_f0` (c NA, f 0, groups both, source base, family null, no RNG layer; the loader returns the base data, identical to "null", with seed = NA);
- SEED=0 for the null versions (null_f0, eq_null_c6_f0.05) in 04_methods_sample.R and 04b_fastcar_sample.R (no plan, group NA, method RNG rng_seed(0, 60-62, s), outputs under seed0/, data clusters refused; SEED=0 rejected for any other scenario);
- FastCAR k from the scenario file's meta for non-primary rows (Phase 4 rows keep the plan's k), oracle restricted to primary rows;
- 04p cases 13-14; 04y guard cases (null_f0 row, no RNG seed, seed given stops, identical to "null"; generator and method-script refusals via subprocess); R1 smoke units on the new path (methods + FastCAR primary, null_f0, SEED=0, sample 37).

**R1 launched** (detached, with memory poller): step list results/checks/04b_refactor/steps/r1.txt (39 steps), logs results/checks/04b_refactor/logs/r1/. Backups taken first: results/checks/04b_refactor/r1/04k_backup/seed1 (110 files), r1/04p_backup/seed2.csv.

### Phase 4b step 5 R1 STOPPED at r1_units (3 FAILs, all from R tempdir paths in check outputs); f40473e not yet reverted

**R1** (code f40473e; results/checks/04b_refactor/logs/r1/): 37 of 38 run steps exit 0; r1_units exit 1, "STOPPED at r1_units".

Passed (results/checks/04b_refactor/compare.txt, units.txt, guards_seed{1,2}.csv):
- 04y compare: files.csv (279), null.csv (11), seed1-5.csv (88 each) identical to R0 (every loader hash, method_file() decision and scenario RNG seed).
- Guards seeds 1 and 2: all cases pass.
- Plans seeds 1-5 byte-identical; generator 10 files (planted + one scenario per seed) byte-identical; atlas methods unit rds md5 027b73e0... = stored; FastCAR primary rds = stored; DE seed 1 (f0, c6_f0.10) 8 CSVs identical; 04k loader_guard 16, c6_f0.10 37, both reproduce rows, storage.csv identical except seconds; 04p seeds 1, 3-5 all 14 cases pass; null_f0 smoke (methods + FastCAR, SEED=0, sample 37): seed 0, group NA, "none" pseudo-bulk = shared.rds, all tools ok, FastCAR completed.

**FAIL (3):** 04k loader_guard_sample33.csv, 04k summary.txt, 04p seed2.csv cases 1-8. The only differing text, apart from the already-excluded seconds values, is R's per-process temporary folder inside error messages (/tmp/Rtmp<random>). It is random in every R process, so these lines can never be byte-equal; the 04y units rule did not mask it (an oversight when writing the rule). A read-only re-comparison masking only /tmp/Rtmp[A-Za-z0-9]+ -> /tmp/RtmpX gives all three identical (and 04p seed 2: all 14 cases pass). The rule says any difference stops, so the work is stopped. The commit is not yet reverted; the author decides between reverting and fixing the comparison rule.

### Phase 4b step 5 R1 complete (check fix 6446340; code f40473e unchanged); step 5 done

**Cause of the r1_units failure** (entry above): R's random per-process tempdir() (/tmp/Rtmp<random>) inside the 04k / 04p guards' error messages, compared byte for byte by 04y units. A check bug, not a regression. Classified (b) with the author; fixed in the check only.

**Fix** (6446340, "04y: mask R tempdir paths in 04k/04p text comparisons"): mask_tmp() replaces /tmp/Rtmp[A-Za-z0-9]+ with /tmp/RtmpX on both sides, only in the 04k CSV / summary.txt and 04p comparisons; md5 / exact comparisons (plans, generator, methods, FastCAR, DE) untouched. Read-only test before the change: with the mask, the three comparisons are identical. Negative controls stay DIFFERENT with the mask: sample number in the message, file name after the tempdir, pass flipped, errored flipped, loader_guard 16 vs 33, 04p case 2 wording. The pattern matched only the 4 R tempdirs in those files.

**Rerun of r1_units only** (step list results/checks/04b_refactor/steps/r1_units_rerun.txt, same log folder; the failed log, steps_summary.txt and units.txt were first copied to results/checks/04b_refactor/logs/r1/failed_2026-10-14/): exit 0, 5 s; units.txt 42 PASS, 0 FAIL.

**R1 result (code f40473e):** compare.txt 7 / 7 identical to R0 (files 279, null 11, seeds 1-5 x 88: loader hashes, method_file() decisions, scenario RNG seeds); guards seeds 1 and 2, 31 / 31 cases each; plans 5 / 5 byte-identical; generator 10 / 10 byte-identical; atlas methods unit and FastCAR primary unit rds byte-identical (CSVs identical except timings); DE seed 1 8 / 8 CSVs identical; 04k seed 1 reruns and summary identical (except seconds / tempdir); 04p seeds 1-5, 14 / 14 cases; null_f0 smoke (methods + FastCAR, SEED=0) passed. No eq / null folders under 04_sim and no .tmp files. Time 1 h 33 min (records 13-15 min per seed); peak 7.69 GiB (r1_seed1).

**Step 5 done.** Stopped before step 6; the step-6 run plan was sent to the author for approval.

### Phase 4b step 6a + 6b (equal-contamination generation and 04z checks) done; accidental rerun cleaned up; 6b rerun identical

**First pass** (code d3cb151; detached; output results/04b_eq/logs_6ab.out; image ambient-r:0.4):
- 6a (results/04b_eq/steps/6a_generate.txt, 77 steps: 11 added layers, 5 seeds x 11 eq_c6_f0.05 scenario files, 11 eq_null_c6_f0.05): all exit 0, ALL STEPS DONE. Step time 2,489 s; peak anon 3.15 GiB. Data 7.2 GB under data/intermediate/04_sim (added 0.49 GB, each seed 1.2 GB, null 1.2 GB).
- 6b (steps/6b_checks.txt, 86 steps: qref, 11 added, 55 eq, 11 eq_null, 7 reproduce, summary): all exit 0, ALL STEPS DONE. Step time 2,513 s; peak anon 3.71 GiB. results/checks/04z_eq_checks/summary.txt: 84 / 84 rows present, 0 failing, ALL CHECKS PASS.

**Accident:** old terminal output pasted into the shell (a) reran 6a in the foreground: all 77 steps skipped via DONE_FILE (no data touched), but 77 "skipped" lines and a second ALL STEPS DONE were appended to logs/6a/steps_summary.txt; (b) reran 6b in the foreground into logs/6b: qref, added x 11 and eq seed 1 samples 16, 33, 34 and 35 ran again (exit 0) and overwrote their outputs in results/checks/04z_eq_checks (q_own.rds, added_sample*.csv, eq_seed1_sample{16,33,34,35}.csv) and their per-step and memory logs in logs/6b; interrupted during eqchk_s1_24 (exit 1, STOPPED). No commit was made.

**Cleanup:**
- Nothing running; no .tmp* (save_atomic) or tmp_R_cache_* files anywhere; git clean at d3cb151, no later commits. eqchk_s1_24 left no output (eq_seed1_sample24.csv was still the first-pass file).
- Archived to results/04b_eq/logs/accidental_rerun_2026-10-14/: 6a_steps_summary.txt (the polluted 6a summary), 6b/ (the whole polluted 6b log folder, 173 files) and 04z_outputs_before_rerun/ (copy of all 88 files in results/checks/04z_eq_checks before the rerun: 71 first-pass files plus the 17 overwritten by the accident).
- Clean 6a summary rebuilt: logs/6a/steps_summary.txt = the first 78 lines of the old file (77 exit=0 lines + the first ALL STEPS DONE), verified byte-identical to the 6a block of logs_6ab.out (which the foreground reruns never wrote to). The 6a per-step logs were not touched (skipped steps start no container).
- Limitation: the first-pass versions of the 17 overwritten 04z outputs are gone. They are covered indirectly: the first-pass summary.txt and realised_f.csv (built from the first-pass rows of those units) are unchanged by the rerun below.

**6b rerun** (full list, 86 steps, fresh logs/6b, detached with the poller; output results/04b_eq/logs_6b_rerun.out): 86 / 86 exit 0, ALL STEPS DONE; step time 2,494 s; peak anon 3.70 GiB. summary.txt: 84 / 84 rows, 0 failing, ALL CHECKS PASS. Comparison with 04z_outputs_before_rerun (masking only the `seconds` column, the summary timestamp and the regeneration-table seconds; tested first with negative controls: a flipped TRUE and a changed summary line were reported DIFFERENT): 88 / 88 files identical, 51 byte-identical (including q_own.rds, realised_f.csv, reproduce_list.txt) and 37 identical except timing; summary.txt identical except timing. No .tmp files and no container left after the run.

**6a + 6b results** (from summary.txt): added layers (RNG layer 9, seeds 20270019-20270040 = own formula), k 0.22 (pool 24) to 9.32 (sample 28); cell totals vs Poisson(k c t): mean ratio 0.99942-1.00053 (tolerances 0.0015-0.0022), variance / mean 0.9779-1.0374 (all within tolerance; mean 1.0040, 5 above / 6 below 1, sign test p = 1.0, no lean); composition max |z| non-cell 3.61-4.05 (threshold 5.28-5.36), cells 3.36-3.95 (5.20-5.25); non-cell totals exact; soup range ok in all 11. Realised median added fraction of clean cells: all 77 versions (55 eq, 11 eq_null, 11 added) within -0.000180 to +0.000281 of 0.05 (tolerance +- 0.002). All 66 scenario files: identity (source + added layer), matching layer meta, group = plan, loader checks pass. Regeneration: 7 / 7 identical() and md5 identical. **Step 6a + 6b done; stopped for the author's OK before 6c + 6d.**

## 2026-10-15

### Phase 4b step 6c done; 6d interrupted; resumed

**6c** (results/04b_eq/steps/6c_methods.txt, 77 units; launched with 6d in one chain from code ae34114, ALLOW_EXIT=137, output results/04b_eq/logs_6cd.out): ALL STEPS DONE, every step exit 0. Its summary is given with 6d's at the end of step 6.

**6d interruption:** logs/6d/steps_summary.txt had 51 step lines: 50 exit=0 (fc_primary seeds 1-5, the first 50 steps of 6d_fastcar.txt, in order), then `fc_primary_s5_eq_c6_f0.05_28 exit=125 secs=108` and STOPPED. The run was interrupted externally and resumed; not caused by the code or data. Exit 125 is the container runtime's own error code, not R's. The unit's R log holds only the runtime error; that is normal, since this script prints only at the end and the s4 run of the same sample took 136 s. The memory poller has one sample per second with no gaps, at 1.4-2.1 GiB anon (peak 2.75), far from the cap.

**State checked before resuming:** no ambient-run container and no runner or poller left. Interrupted unit: no sample28.csv under results/04b_fastcar/primary/seed5/eq_c6_f0.05/ and no sample28.rds under data/intermediate/04b_fastcar/primary/seed5/eq_c6_f0.05/. No `.tmp*` (save_atomic) file anywhere under results/ or data/intermediate/, no tmp_R_cache_* and no `_UNEXPECTED` file. The 50 finished units each have a two-line CSV and an rds that passes `gzip -t`. The eq output trees hold exactly 50 CSVs and 50 rds, all primary.

**Archived** to results/04b_eq/logs/6d/interrupted_2026-10-14/: steps_summary_at_stop.txt, logs_6cd_at_stop.out and the interrupted unit's log and memory log (the rerun overwrites both). One "=== RESUMED ... ===" line was appended to logs/6d/steps_summary.txt and to logs_6cd.out, marking the lines above it as the interrupted run. The 04w-style parser matches only `fc_... exit=` lines, and a later line for the same unit replaces the earlier one.

**Resumed** with the original 6d command (finished units skipped via DONE_FILE), detached, poller on every step: `ALLOW_EXIT=137 setsid nohup bash scripts/run_steps.sh results/04b_eq/steps/6d_fastcar.txt results/04b_eq/logs/6d >> results/04b_eq/logs_6cd.out 2>&1 < /dev/null &`. 50 lines say "skipped (output exists)". fc_primary_s5_eq_c6_f0.05_28 reruns from scratch; 181 units remain counting it (27 primary, 77 secondary, 77 recommended). Projected time ~3 h, from 6d primary so far (mean 71 s) and step 3 (secondary median 20 s, recommended 91 s). No change to code, step list or design.

### Expectation recorded before E1 scoring

Recorded while 6d runs, before any step-8 DE or scoring (no step-8 output exists). In the equal-contamination data, SoupX marker-guided rho for pool 24 samples is ~0.26 (Hb-poor native soup + Hb-rich added soup, the Phase 4 / 04o mechanism), so its group B - A rho differs by up to ~0.05 depending on pool 24's 2:1 allocation, while without pool 24 the difference is <= 0.007.

**Expectation:** SoupX marker-guided is the correction most likely to exceed its f = 0 null any-call rate in E1, and any excess should track pool 24's allocation. This is a prediction from an existing mechanism, not a result; E1's rule is unchanged (design: d = equal-contamination null runs with any call - own f = 0 null runs with any call, 40 runs; d < 3 holds, d >= 3 fails).

**Source of the numbers** (6c per-unit CSVs, via analysis/checks/04za_eq_step6cd_summary.py): eq_c6_f0.05, seeds 1-5. Marker-guided rho per sample is the same in every seed: 33 / 34 / 35 0.262 / 0.264 / 0.265, other samples 0.058-0.083. Pool 24 (33, 34, 35) group per seed: s1 B B A, s2 A A B, s3 A B A, s4 B B A, s5 B A A. Group B - A mean rho per seed s1-s5: +0.021 / -0.045 / -0.026 / +0.045 / -0.049 with all samples, and -0.007 / +0.000 / -0.001 / -0.001 / -0.004 without pool 24. eq_null_c6_f0.05 has the same per-sample range (0.058-0.265). E1 itself is judged on that null, where pool 24's allocation varies by split (10 splits x 4 types), so "track the allocation" means per split there.

### Phase 4b step 6 (6c + 6d, equal-contamination method runs) done; step-6 summary

**Runs** (image ambient-r:0.4, code ae34114, ALLOW_EXIT=137, one unit per R process, poller on every step; runner output results/04b_eq/logs_6cd.out):
- 6c (6c_methods.txt, 77 units): all exit 0, ALL STEPS DONE.
- 6d (6d_fastcar.txt, 231 = 77 x 3 variants): 50 units, then interrupted (entry above), resumed; ALL STEPS DONE. Since the resume: 50 "skipped (output exists)" + 181 exit 0, no MEMCAP, no STOPPED. The only non-zero line in the whole summary is the archived interrupted attempt (exit 125). Rerun of fc_primary_s5_eq_c6_f0.05_28: exit 0, 130 s, peak 2.77 GiB, genes 914 (equal to the same sample in seeds 1-4).
- Final state: 77 CSV + 77 rds per FastCAR variant and 77 method CSVs; no `.tmp*` or `_UNEXPECTED` file; no container or runner left. Runner seconds minus R's own total_s = 1.1-5.5 s on all 231 FastCAR units, so no further interruption during 6d.

Numbers below are from analysis/checks/04za_eq_step6cd_summary.py (plain Python, reads the per-unit CSVs and steps_summary.txt files; output in results/04b_eq/step6cd_summary.txt). Units: eq_c6_f0.05 seeds 1-5 x 11 samples (27 group A, 28 group B; no f0 reuse), eq_null_c6_f0.05 x 11 and null_f0 x 11 (seed 0). Descriptive only; scoring is step 8.

**6c, per tool (77 units):** OSCA range (none, OSCA 10% filter, control-gene, subtraction), SoupX automatic, SoupX marker-guided and DecontX: 77 ok, 0 failed each. No failures (as 04z predicted: every default soup range ok; STOP_ON_FAIL never triggered). No corrected value above input in any unit.

**6c rho** (min / median / max):

| Tool | eq group A | eq group B | eq_null | null_f0 |
|---|---|---|---|---|
| SoupX automatic | 0.068 / 0.081 / 0.116 | 0.068 / 0.081 / 0.115 | 0.068 / 0.081 / 0.114 | 0.016 / 0.019 / 0.076 |
| SoupX marker-guided | 0.058 / 0.071 / 0.265 | 0.058 / 0.071 / 0.265 | 0.058 / 0.071 / 0.265 | 0.019 / 0.030 / 0.052 |
| DecontX | 0.092 / 0.139 / 0.180 | 0.092 / 0.138 / 0.186 | 0.093 / 0.139 / 0.183 | 0.041 / 0.078 / 0.138 |

- Rho is a property of the sample: per sample across seeds it varies by <= 0.001 (SoupX) and <= 0.009 (DecontX, pool 24).
- Group B - A mean rho per seed s1-s5: SoupX automatic -0.007 to +0.003; DecontX -0.012 to +0.009; marker-guided +0.021 / -0.045 / -0.026 / +0.045 / -0.049, driven by pool 24 (rho 0.262-0.265 vs 0.058-0.083 elsewhere). Without pool 24: SoupX automatic -0.008 to +0.005, marker-guided -0.007 to +0.000, DecontX -0.016 to +0.018 (see the expectation entry above).
- Fraction of counts removed (min / median / max): SoupX 0.016 / 0.076 / 0.116; DecontX 0.043 / 0.114 / 0.163.
- Time 128 / 172 / 215 s per unit, 3.70 h in total. Peak anon 3.47 / 4.40 / 6.15 GiB (max s2 eq sample 29), 3.85 GiB under the cap.

**6d, outcomes per variant (77 units each):**

| Variant | completed | completed, 0 genes | range too small (failure) | fallback flagged |
|---|---|---|---|---|
| primary (150 / 0.005) | 77 | 0 | 0 | 0 |
| secondary (100 / 0.05) | 54 | 23 | 0 | 0 |
| recommended (0.005) | 71 | 0 | 6 | 6 |

- Recommended failures: sample 28 in every eq unit (seeds 1-5 and eq_null; it has the largest added k, 9.32), fallback to cutoff 10. Not at null_f0.
- Secondary 0-gene units: pool 24 (33, 34, 35) in every eq unit (18), and null_f0 samples 28, 29, 33, 34, 35 (5), the same f0 list as step 3.
- No "recommendation unavailable", no memory-cap failure, no unit > 1,000 genes.

**6d, genes corrected** (min / median / max; failures excluded):

| Variant | eq group A | eq group B | eq_null | null_f0 |
|---|---|---|---|---|
| primary | 150 / 406 / 914 | 150 / 439 / 914 | 150 / 406 / 914 | 128 / 190 / 339 |
| secondary | 0 / 16 / 98 | 0 / 21 / 98 | 0 / 16 / 98 | 0 / 1 / 5 |
| recommended | 215 / 859 / 981 | 215 / 891 / 981 | 215 / 875 / 981 | 193 / 280 / 731 |

- Genes corrected is **identical per sample** in all five seeds and eq_null (e.g. primary: 16 636, 17 406, 24 537, 25 473, 28 914, 29 285, 33 151, 34 157, 35 150, 36 321, 37 476). FastCAR's gene set and cutoff depend only on the empties, which are the same per sample in every eq scenario. Only counts removed differ slightly, through the planted cells (sample 28 primary 11.796-11.798M). So group A / B differences are purely allocation.
- Recommended cutoffs: 500 x 60, 490 x 9 (sample 17 in all 6 eq units + 3 null_f0), 480 x 1, 450 x 1, 10 x 6 (fallbacks). Grid-bound at 500 in 60 / 77, as in step 3.
- Counts removed (M, median group A / B / eq_null / null_f0): primary 8.01 / 8.56 / 8.01 / 5.76; secondary 0.42 / 0.70 / 0.42 / 0.05; recommended 18.15 / 19.74 / 18.95 / 11.11.

**6d, time and peak memory** (runner seconds min / median / max, total; peak anon GiB min / median / max):
- primary: 30 / 57 / 144 s, 1.42 h; 1.25 / 1.90 / 3.18 (eq_null 28).
- secondary: 9 / 17 / 31 s, 0.40 h; 1.27 / 1.62 / 2.81 (s1 eq 28).
- recommended: 44 / 103 / 205 s, 2.43 h; 1.23 / 2.56 / 3.32 (s2 eq 29).

Total 4.25 h of FastCAR process time (plus 108 s for the interrupted attempt). Max peak 3.32 GiB.

**Step 6 done:** nothing unexpected apart from the interruption, which did not touch any output. Stopped before step 7 (composition mismatch).

### Step 6 accepted; Phase 4b step 7 (composition mismatch) approved; 7.0 code

**Step 6 accepted** by the author. **Note for the report:** FastCAR recommended fails ("range too small", fallback cutoff 10) on sample 28 in every eq unit (seeds 1-5 and eq_null), so it has no usable eq / eq_null DE results. It is a descriptive variant; nothing depends on it.

**Step 7 approved** (plan as proposed, with two changes from the author):
1. **cell_added.** In the anchor files, `cell_added` holds only the per-cell totals table (A_c, expected_total, f_c, rho_c); the per-gene additions exist only inside `cells`. The mm file therefore copies the anchor's `cell_added` unchanged (totals) and also stores its own per-cell additions as `cells_added` (genes x cells), so that cells - planted == cells_added exactly. 04zb checks both: cells identical() to planted + cells_added, colSums(cells_added) == anchor A_c (and the anchor's own added totals == A_c). The loader ignores the extra element (unchanged).
2. **7c without STOP_ON_FAIL.** Tool failures (tool errors, empty ranges; plausible case SoupX automatic at w_cell = 1) are recorded with their messages in the unit's CSV and the run continues (frozen failure rule). It stops only on unexpected script errors, missing inputs or guard violations (non-zero exit). Runner ALLOW_EXIT=137 as in step 6 (a memory kill is logged MEMCAP and reported).

Agreed: full copy of the anchor's non-cell matrix in each mm file (loader unchanged; ~21 GB); no per-unit 04zb rows for group A (the summary checks that the mm folders hold exactly the group B files).

**7.0 code** (this commit):
- `analysis/04_sim_generate.R`: LAYER=mm_* branch (replaces the step-7 stop). Group A exits with a note. Group B: q_cell,j = (1 - w_cell) s_j / sum(s_j) + w_cell e from shared.rds (the plan's formula; stops unless w = 0.5 reproduces plan q_j to 1e-12); anchor (SIM$scenarios$anchor) meta must match seed / sample / scenario; RNG scenario_rng_seed(seed, layer, s) (layers 10-15); cells_added = Multinomial(A_c, q_cell,j) onto a zero matrix with add_multinom_blocks(); saves cells = planted + cells_added, noncell = anchor's, cell_added = anchor's, cells_added, meta (anchor meta with scenario / rng_seed replaced + w_cell, anchor, anchor_rng_seed, anchor_file_md5, cosine / JSD bits / top-100 overlap of q_cell,j vs q_j); results CSV unless OUT_FILE. Existing branches untouched.
- `analysis/checks/04zb_mm_checks.R`: qref (own s_j, e; w = 0.5 equals 04z q_own.rds), mm units, reproduce, summary (header lists every check; the seed-1 exposure must reproduce 04s exposure.csv to 1e-9).
- `scripts/make_mm_steps.sh`: 7a 168, 7b 176 (qref + 168 + 6 reproduce + summary), 7c 168, 7d 504 steps; DONE_FILE on generation, methods and FastCAR; writes 04zb's reproduce_list.txt (one regeneration per scenario: s1 33, s2 35, s3 24, s4 17, s5 36, s1 37).
- Smoke: both R files parse; generator on a group A sample (seed 1, 16) prints the note and writes nothing.

### Step 7.0 small regression STOPPED at 04y guards (4 stale expectations); 7a not started

Run: step list results/04b_mm/regression/steps.txt (code 44122df, image ambient-r:0.4), logs in results/04b_mm/regression/logs.
- **Generator regeneration: 6 / 6 md5-identical** to the stored files (OUT_FILE into results/04b_mm/regression/regen/): planted s1 16, c6_f0.10 s1 33, c6_f0.05 s2 35, eq_added 28, eq_c6_f0.05 s3 24, eq_null 28. 22-45 s each, peak 2.95 GiB.
- **Pre-7a md5 list:** results/04b_mm/regression/md5_pre7a.txt, 356 files (04_base + 04_sim). Retaken after the regression: identical; no file under data/intermediate or results/04_sim newer than the run start.
- **04y MODE=guards SEED=1: exit 1.** 27 of 31 cases pass. With R's tempdir name masked, cases 1-20 and 26-30 are identical to the stored step-5 file. 24 and 25 still pass; only the generator's error text differs (the 7.0 edit added "or a mismatch scenario (mm_*)"). Failing:
  - 21 "LAYER=mm stops (step 7)": the mm branch now exists; the generator ran seed 1, sample 33, w_cell 0 into the guard's temporary OUT_FILE (exit 0, rng 20371036, cosine 0.7692 / JSD 0.0405 bits = 04s sample 33 at w_cell 0; 33 s).
  - 22, 23 "eq / eq_null without its added layer stops": the added layers exist since step 6a, so the generator built the file into the temporary OUT_FILE (exit 0).
  - 31 "nothing written": false because of 21-23's temporary output file and because the eq_c6_f0.05 and null folders exist since step 6a.

  Every generator call in this guard uses OUT_FILE inside the container's tempdir, so nothing under data/ was written (md5 list above). The four cases encode the pre-step-6 state (step 5), not loader or generator behaviour that step 7.0 broke. The new output was kept as results/04b_mm/regression/guards_seed1_after_7.0.csv; the step-5 results/checks/04b_refactor/guards_seed1.csv was restored byte-identical.
- Stopped for the author's decision before 7a (the approved criterion was "04y guards unchanged").

### 04y guards addition (author option B); guards seeds 1-2 rerun passes; 7a + 7b launched

**Decision (author):** option B, as an addition, not a rewrite. Check change committed on its own:
- Cases 21-23 and 31 of 04y MODE=guards are marked **state-dependent: superseded after step 6a (eq/added data now exist; mm branch now implemented)**. They still run and are recorded with unchanged text, but no longer decide the exit status (STATE_DEPENDENT in the check). The step-5 records results/checks/04b_refactor/guards_seed{1,2}.csv are kept unchanged (seed 1 restored byte-identical earlier the same day).
- New cases 32-36 (current state): 32 mm on a group A sample prints the note and writes nothing; 33 mm with its anchor (c6_f0.10) path redirected to a missing file stops ("Missing anchor file <path>"); 34 / 35 eq_c6_f0.05 / eq_null_c6_f0.05 with the added-layer path redirected to a missing file stop ("Missing <path>; run LAYER=eq_added first"); 36 the new cases' temporary OUT_FILE is absent and a snapshot (name, size, mtime) of every file under 04_base, 04_sim and results/04_sim is identical before and after the guards run. The redirect reaches the generator subprocess by wrapping source() (after the generator sources sim_helpers.R, layer_file() for the anchor scenario only, or eq_added_file(), is replaced); the expected error must contain the missing path, so a redirect that did not take effect would fail.
- TAG=<t> writes guards_seed<k>_<t>.csv (default name unchanged).

**Rerun** (TAG=s7; results/04b_mm/regression/logs_guards2): seeds 1 and 2 exit 0 (152 / 173 s, peak 3.05 / 3.50 GiB). Against the step-5 records, tempdir masked: cases 1-20 and 26-30 identical; 24-25 differ only in the generator's message text (now "... or a mismatch scenario (mm_*)"), still pass; 21-23 and 31 FALSE (state-dependent, as above); 32-36 pass in both seeds.

**Small regression complete:** generator 6 / 6 md5-identical; guards as above; pre-7a md5 list results/04b_mm/regression/md5_pre7a.txt (356 files). 7a + 7b launched as approved (detached chain, image ambient-r:0.4, stop on any non-zero exit; output results/04b_mm/logs_7ab.out).

### Step 7b STOPPED at one 04zb composition row (seed 4, mm_w0.25_c6_f0.10, sample 24); diagnosed as chance; rest of 7b run separately; awaiting the author's decision

**State:** 7a ALL STEPS DONE (168 / 168 mm files). 7b (results/04b_mm/logs/7b) stopped at step 111 of 176, mmchk_s4_mm_w0.25_c6_f0.10_24, exit 1 after 31 s. The stopped chain (its logs, logs_7ab.out, step lists, 04zb outputs, mm data) was not changed, regenerated or rerun: an md5 snapshot of 845 files taken before any run (results/04b_mm/diag/md5_before_diag.txt, including all 168 mm data files) is unchanged after everything below.

**The failing check.** Only one component of the row fails: composition of the cells' additions vs 04zb's own q_cell (= 0.75 s_j + 0.25 e). comp_max_z 5.30 vs comp_thr 5.29 (unrounded 5.3028 vs 5.2865; threshold qnorm(1 - 0.001 / (2m)), m = 8,019 genes with expected >= 50, N = 9,780,504 added counts, family-wise 0.001 per row). Every other component passes (non-cell / cell_added = anchor, totals = A_c, cells = planted + additions, RNG 20672027, meta, exposure, loader). One gene drives it: **Zfp410 (ENSMUSG00000042472), 418 added vs 322.7 expected** (q 3.30e-05; s_j part 3.64e-05, e part 2.28e-05), z +5.30. Next genes: Golgb1 -3.52 (138 vs 186.0), 2700060E02Rik -3.34, Ppp1r8 +3.32, Zfpm1 +3.30. Over all 8,019 genes: mean z -0.0002, SD 1.0008; |z| > 3: 14 (expected 21.6); |z| > 4: 1 (0.51). The same additions vs q_j: max |z| 230.73 (the test separates the two compositions).

**Classification: (b) chance, not (a) data / generator, not (c) 04zb bug.** Evidence from a new read-only check analysis/checks/04zc_mm_comp_diag.R (uses 04zb's q_parts.rds and z_comp() exactly, adds exact binomial tails; output results/checks/04zc_mm_comp_diag/; logs results/04b_mm/logs/diag_04zc_run2; the first 04zc run in logs/diag_04zc stopped on a bug in 04zc itself, the base matrices have no rownames, fixed by taking row IDs from shared$genes$ensembl with a length guard, before any result was used):
- **Reproduces byte-identically.** The generator run for this unit into a separate file (OUT_FILE results/04b_mm/diag/regen/seed4_mm_w0.25_c6_f0.10_sample24.rds; 44 s): cmp identical, md5 10a439fba64e9bcc5611789998c575a1 = stored file.
- **Isolated.** 04zc scanned all 168 mm files; its max |z|, threshold, gene count and pass / fail agree with 04zb on all 168 rows. Only this row fails (with 04zb's 2-dp rounding and unrounded). Next highest max |z| / threshold: s2 mm_w0.00_c6_f0.10 sample 35, 5.17 vs 5.27 (Limd1); ratio range 0.650-1.003, median 0.738.
- **No pattern in the gene.** Zfp410's z in sample 24's other 23 mm files (seeds 1-4, all 6 scenarios): -1.71 to +1.54 (seed 4: w0.00 +1.48, w0.75 -0.63, w1.00 +0.82, w0.25_f0.05 +1.54, w0.75_f0.05 +0.24). In mm_w0.25_c6_f0.10 for the other 24 group B rows (all seeds): -2.65 to +1.27. In this sample's seed-4 anchors (cells - planted vs q_j): c6_f0.10 -0.91, c6_f0.05 +0.67. Not an Hb gene, not near the top of q.
- **Pooled z** over all 1,116,460 tested gene x file values: mean 0.0010, SD 0.9997; |z| > 4: 57 (expected 70.7); |z| > 5: 3 (expected 0.64, heavier than normal, the known binomial-tail effect below).
- **Not a 04zb bug.** z is computed as specified; the generator draws with the same add_multinom_blocks() as every earlier layer. 04zb rounds max |z| and threshold to 2 dp before comparing; this changes no pass / fail on any of the 168 rows (unrounded failing rows: 1, the same one). No check-only fix proposed.

**Tests of this check and chance probability.** 04zb composition (cells' additions vs q_cell): 168 rows, family-wise 0.001 each. In 4b the same test also ran 22 times in 04z (11 added layers x non-cell and cells, all passed), 190 in total.
- Nominal (normal approximation at face value): P(>= 1 failing row in 168) = 1 - 0.999^168 = 0.155 (expected 0.168); over 190: 0.173.
- Exact (binomial tails per gene: the check's real per-row false-failure rate under its normal-approximation rule, genes treated as independent): 0.00232-0.00287 per row (median 0.00256; this row 0.00257), so P(>= 1 failing row in 168) = 0.350 (expected 0.430). (The 22 04z rows were not rescanned; no exact figure over 190.)
- This row alone: Zfp410 exact one-sided binomial P 2.18e-07 vs normal 5.70e-08 (3.8x). Under an exact two-sided binomial test with Bonferroni over its 8,019 genes the adjusted P is 0.0035, so it would pass at the same 0.001 level (0 of 168 rows fail that version). As in Phase 4 (decision 31) this is information only; switching the test after the failure would move the goalposts, so no change is proposed.
- Same check type as Phase 4 exception 2 (5.28 vs 5.26, also driven by one low-count gene).

**Remaining 65 steps of 7b run separately** (results/04b_mm/diag/steps_7b_remaining.txt = the lines after the failing step, unchanged; each line its own scripts/run_steps.sh call via results/04b_mm/diag/run_each.sh so a failure would not stop the rest; logs results/04b_mm/logs/7b_remaining, output results/04b_mm/logs_7b_remaining.out; RUN_NAME ambient-run-7brem; 2,032 s; peak 3.11 GiB). Outputs went to the normal 04zb folder (the failing unit's CSV was not rewritten). Results:
- 58 mm units: all exit 0, pass.
- 6 reproduce: all regenerated identical() and md5 identical.
- Summary: exit 1, only because of the one failing row. 174 / 174 rows present, failing 1 (mm_w0.25_c6_f0.10_seed4_sample24.csv); mm folders 168 files = 168 expected group B, no extra / absent; identity checks 168 / 168 on every component; seed-1 04s exposure reproduction identical within 1e-9 (28 / 28); composition max |z| / threshold 0.651-1.002 (median 0.738); file size 83-173 MB, 21.2 GB.

No `.tmp*`, tmp_R_cache_* or `_UNEXPECTED` file; no container left.

**Not listed as a known exception.** The decision is the author's (frozen 4b policy: Phase 4 allowance rules, cap 2 across 4b, 0 used). Options: list it (it meets the allowance: reproduces identically, isolated, plausible as chance), or regenerate / other. 7c / 7d not started.

### Decision: 04zb row s4 mm_w0.25_c6_f0.10 / 24 listed as Phase 4b known exception 1 of 2; 04zb summary passes with it

**Decision (author):** list seed 4, mm_w0.25_c6_f0.10, sample 24 (04zb composition of the cells' additions vs q_cell, max |z| 5.3028 vs 5.2865, stored 5.30 vs 5.29; Zfp410, 418 vs 322.7 expected) as **Phase 4b known exception 1 of 2**. Reason: regenerates byte-identically; isolated (only failing row of 168; no Zfp410 pattern across samples, scenarios or seeds); plausible as chance (exact P(>= 1 failing row of 168) = 0.35, nominal 0.155; the normal-approximation limitation as in Phase 4 exception 2). **No test change after the failure.** Evidence in the entry above (04zc).

**Test counts:** this check 168 rows (04zb); the same composition test 190 times across 4b (168 + 22 in 04z, all 22 passed). Nominal P(>= 1 in 190) = 0.173.

**Cap status: 1 of 2 used** (Phase 4's two exceptions do not count). Any further failure stops the work and is reported; only the author can list a second one.

**Robust version (author):** every main table in step 8 is also reported without the seed 4 x mm_w0.25_c6_f0.10 cell (the whole scenario x seed cell, as Phase 4's robust version did for its two exceptions).

**Implementation** (check code only; no data, generator or step list changed):
- New file analysis/checks/04b_known_exceptions.csv (columns script, seed, layer, sample, check, value, limit, reason, date; script = 04zb for this row; usable by later 4b checks). Listed value 5.3 = the row's stored comp_max_z (as 04k lists the stored, rounded value); the unrounded 5.3028 vs 5.2865 are in `limit`.
- analysis/checks/04zb_mm_checks.R, summary only: the same strict matching as 04k. A pass = FALSE mm row is KNOWN EXCEPTION (never PASS) only if it is listed for 04zb (seed, layer, sample), the listed check is the row's only failing component (recomputed from the row's 17 pass components, as the unit's pass rule) and the stored value equals the listed value (all.equal, 1e-9). Reproduce rows cannot be listed; any other failure still exits 1. Final line "ALL OTHER CHECKS PASS; n KNOWN EXCEPTION(S)". Per-unit rows and their exit status unchanged. OUT_DIR / EXC_FILE env overrides (defaults = the real folder and file) exist only for the negative tests.
- **Negative tests** (scratch copies of the 04zb folder, deleted after): value changed 5.31 -> exit 1; listed row with a second failing component (rng_match FALSE) -> exit 1; another unlisted row failing (s2 mm_w0.00_c6_f0.10 / 35) -> exit 1 with the listed row still matched; exceptions file naming seed 3 -> exit 1; empty exceptions file (old behaviour) -> exit 1; listed row now passing -> exit 0, ALL CHECKS PASS, "1 listed row(s) not matched". After the tests, only the "not matched" message text was reworded (it said "not failing", misleading when the row fails differently).
- **Only the 04zb summary was rerun** (logs results/04b_mm/logs/7b_summary_exc): exit 0, 3 s. "Rows expected 174 ... failing 0"; "Known exceptions (...): 1 listed, 1 matched"; "ALL OTHER CHECKS PASS; 1 KNOWN EXCEPTION(S)". Diff against the previous summary (the 7b_remaining log): only the timestamp, the failing count, the two known-exception lines and the final verdict differ.

**Step 7b done** with 1 known exception.

### Predictions recorded before 7c + 7d (composition mismatch method runs)

Recorded before any 7c / 7d output exists (0 files under results/04_methods, results/04b_fastcar or data/intermediate/04b_fastcar match mm_*). Basis: each mm file has the anchor's non-cell matrix (identical(), 04zb 168 / 168) and the anchor's per-cell added totals A_c; only the composition of the cells' additions changes (q_cell = (1 - w_cell) s_j + w_cell e vs the anchor's w = 0.5). Anchor = the same seed / sample in c6_f0.10 (w0.00, w0.25, w0.75, w1.00) or c6_f0.05 (w0.25_f0.05, w0.75_f0.05); every one of the 168 units has its anchor row in results/04_methods and in all three FastCAR variants. Checked unit by unit in step 8 (or a 7c/7d summary) against the anchor rows; a miss is reported, not explained away.
1. **FastCAR (7d), each variant:** gene set, cutoff (recommended variant included), fallback and outcome (completed / 0 genes / range too small) identical to the anchor unit by unit; columns cutoff, fallback, range_lo, bc_in_range, umis_in_range, genes_corrected, outcome. FastCAR picks genes and cutoffs from the empties only. (cells_in_range and counts_removed may differ: they involve the cells.)
2. **Soup ranges (7c):** the tools' soup-range counts identical to the anchor: soupx_bc, soupx_umis, osca_bc, osca_umis (non-cell droplets only).
3. **No method failure in 7c:** osca_ok, soupx_ok, soupx_hb_ok, decontx_ok TRUE in all 168 units (the anchors had none at c = 6). The 7.0 entry named SoupX automatic at w_cell = 1 as the plausible case for a tool failure; the prediction is that it does not fail.
4. **SoupX marker-guided rho vs the anchor:** below the anchor's soupx_hb_rho at w_cell < 0.5 (w0.00, w0.25 at f 0.10; w0.25 at f 0.05) and above it at w_cell > 0.5 (w0.75, w1.00 at f 0.10; w0.75 at f 0.05), unit by unit. Mechanism: the soup (and its Hb share) is the anchor's, while the cells' added Hb scales with w_cell.

These are predictions from the construction, not results. Nothing in the run, the step lists or the scoring depends on them.

## 2026-10-16

### Phase 4b step 7 (7c + 7d, composition-mismatch method runs) done; step-7 summary; predictions checked

**Runs** (image ambient-r:0.4, code 9761c83, ALLOW_EXIT=137, no STOP_ON_FAIL, one unit per R process, poller on every step; runner output results/04b_mm/logs_7cd.out):
- 7c (7c_methods.txt, 168 units): 2026-10-15 13:40-21:46 UTC, all exit 0, ALL STEPS DONE.
- 7d (7d_fastcar.txt, 504 = 168 x 3 variants): 21:46-08:30 UTC (2026-10-16), all exit 0, ALL STEPS DONE. No MEMCAP, no STOPPED, no skipped line. Wall time equals the sum of runner seconds (7c 8.11 h, 7d 10.73 h), so the runs were not interrupted.
- Outputs complete: 168 / 168 method CSV + rds; 168 / 168 CSV + rds per FastCAR variant, 168 recommended _profile.csv; no missing or extra unit against the 7c step list. No `.tmp*`, `_UNEXPECTED` or tmp_R_cache_* file anywhere under results/, data/intermediate/ or the project root. No container left from the run.

Numbers below come from **analysis/checks/04zd_mm_step7cd_summary.py** (new; plain Python, reads the per-unit CSVs and step summaries; output results/04b_mm/step7cd_summary.txt) and **analysis/checks/04ze_mm_fastcar_profile_identity.R** (new, read-only; compares the stored FastCAR per-gene background `profile` of every mm unit with its anchor unit; output results/checks/04ze_mm_fastcar_profile/profile_identity.csv; log results/04b_mm/logs/7_summary/04ze.log; exit 0). Units: 6 mm scenarios x 5 seeds x group B (28 per scenario). Descriptive only; scoring is step 8.

**7c, per tool (168 units):** OSCA range (none, OSCA 10% filter, control-gene, subtraction) 168 ok; SoupX automatic 168 ok; SoupX marker-guided 161 ok, 7 failed; DecontX 168 ok.
- **SoupX marker-guided failures (7):** every pool 24 unit at mm_w1.00_c6_f0.10: s1 33, s1 34, s2 35, s3 34, s4 33, s4 34, s5 33. SoupX message: "Extremely high contamination estimated (0.54-0.63). This likely represents a failure in estimating the contamination fraction. Set forceAccept=TRUE to proceed with this value." Recorded in the units' CSVs (soupx_hb_ok FALSE, soupx_hb_error); the run continued as approved. Same samples: anchor (c6_f0.10) rho 0.305-0.312, w0.75 0.448-0.464. Every seed has at least one such unit in group B, so under the frozen failure rule SoupX marker-guided has **no mm_w1.00_c6_f0.10 result in any seed**.
- SoupX automatic at w_cell = 1 (named in the 7.0 entry as the plausible failure) did not fail (rho 0.023-0.082).
- No corrected value above input in any unit. SoupX warning in all 168: 'giveCsparse' is deprecated (as before).
- Soup-range counts identical to the anchor (prediction 2).

**7c rho**, mm unit (min / median / max) and mm - anchor (same seed / sample):

| Scenario | SoupX auto | - anchor | SoupX marker-guided | - anchor | DecontX | - anchor |
|---|---|---|---|---|---|---|
| w0.00 f0.10 | 0.010 / 0.015 / 0.056 | -0.146 / -0.106 / -0.068 | 0.008 / 0.024 / 0.068 | -0.289 / -0.098 / -0.053 | 0.038 / 0.100 / 0.169 | -0.117 / -0.086 / -0.030 |
| w0.25 f0.10 | 0.064 / 0.162 / 0.181 | -0.060 / +0.022 / +0.053 | 0.058 / 0.085 / 0.175 | -0.152 / -0.049 / -0.026 | 0.095 / 0.162 / 0.218 | -0.055 / -0.023 / +0.001 |
| w0.75 f0.10 | 0.075 / 0.084 / 0.122 | -0.049 / -0.044 / -0.034 | 0.148 / 0.158 / 0.464 | +0.026 / +0.049 / +0.151 | 0.164 / 0.195 / 0.211 | -0.021 / +0.017 / +0.042 |
| w1.00 f0.10 | 0.023 / 0.030 / 0.082 | -0.106 / -0.094 / -0.074 | 0.174 / 0.204 / 0.229 (n 21) | +0.054 / +0.095 / +0.102 | 0.160 / 0.174 / 0.214 | -0.052 / +0.002 / +0.065 |
| w0.25 f0.05 | 0.037 / 0.089 / 0.129 | -0.035 / +0.010 / +0.027 | 0.032 / 0.055 / 0.139 | -0.129 / -0.026 / -0.014 | 0.060 / 0.124 / 0.185 | -0.042 / -0.013 / +0.012 |
| w0.75 f0.05 | 0.051 / 0.062 / 0.098 | -0.023 / -0.016 / +0.006 | 0.084 / 0.090 / 0.392 | +0.014 / +0.026 / +0.127 | 0.107 / 0.145 / 0.170 | -0.010 / +0.011 / +0.024 |

- SoupX automatic moves away from the anchor in both directions of w_cell (lower at w0.00, w0.75, w1.00; mixed at w0.25); its rho is not monotone in w_cell. Descriptive; no statement is about it.
- Without pool 24 (21 units per scenario), marker-guided mm - anchor is -0.102 to -0.053 (w0.00), -0.051 to -0.026 (w0.25), +0.026 to +0.051 (w0.75), +0.054 to +0.102 (w1.00), -0.029 to -0.014 (w0.25 f0.05), +0.014 to +0.029 (w0.75 f0.05).
- Fraction of counts removed: SoupX 0.010 / 0.074 / 0.181; DecontX 0.035 / 0.145 / 0.197.
- Time 127 / 173 / 245 s per unit, 8.11 h total. Peak anon 3.37 / 4.38 / 6.31 GiB (max s2 mm_w0.25_c6_f0.10 sample 29), 3.69 GiB under the cap.

**7d, outcomes per variant (168 units each):** primary (150 / 0.005) 168 completed; secondary (100 / 0.05) 126 completed, 42 completed with 0 genes; recommended (0.005) 138 completed, 30 "range too small" failures, all 30 fallback-flagged.
- Recommended failures (fallback cutoff 10): sample 28 in every mm unit of seeds 1, 2, 5 (18) and sample 16 at the four f0.10 scenarios in seeds 2, 3, 5 (12). Identical to the anchor units (prediction 1).
- Secondary 0-gene units: every pool 24 unit (42). Identical to the anchor.
- No "recommendation unavailable", no memory-cap failure.
- Genes corrected (min / median / max): primary 174 / 603 / 1,483 at f0.10 and 150 / 439 / 915 at f0.05; secondary 0 / 63 / 138 and 0 / 21 / 98; recommended 222 / 1,283 / 1,339 (n 22 per f0.10 scenario) and 215 / 893 / 980 (n 25). Identical across w_cell for the same seed / sample. Units > 1,000 genes: primary 12 (sample 28 at f0.10, 1,477-1,483), recommended 60; as in the anchors.
- Recommended cutoffs: 500 x 136, 490 x 2, 10 x 30 (fallbacks).
- Counts removed differ from the anchor (they involve the cells): primary median 10.84-10.92 M at f0.10, 8.46-8.47 M at f0.05.
- Time (runner s, min / median / max; total) and peak anon GiB: primary 39 / 82 / 179, 4.10 h, 1.61 / 2.36 / 4.48 (s1 w0.00 28); secondary 15 / 23 / 44, 1.16 h, 1.45 / 2.05 / 3.72 (s1 w0.00 28); recommended 46 / 123 / 314, 5.47 h, 1.79 / 2.64 / 4.97 (s4 w0.00 24). Total 10.73 h; max peak 4.97 GiB.

**Predictions recorded before 7c + 7d (2026-10-15), checked unit by unit against the anchor:**
1. **FastCAR identical to the anchor: HELD.** All 3 x 168 units: cutoff, fallback, range_lo, bc_in_range, umis_in_range, genes_corrected and outcome identical (04zd); gene set and per-gene background identical() in 504 / 504 (04ze). cells_in_range also identical; counts_removed differs in every completed unit with genes (as expected).
2. **Soup-range counts identical to the anchor: HELD.** soupx_bc, soupx_umis, osca_bc, osca_umis identical in 168 / 168.
3. **No method failure in 7c: DID NOT HOLD.** 665 / 672 ok flags TRUE. SoupX marker-guided failed in the 7 pool 24 units at w_cell = 1 (rho estimate > 0.5, SoupX's own refusal). The case named as plausible (SoupX automatic at w_cell = 1) did not fail. Not explained away: the prediction missed that pool 24's anchor marker-guided rho (~0.31, the Phase 4 / 04o overshoot) leaves little room before SoupX's 0.5 limit.
4. **Marker-guided rho below / above the anchor: HELD in every assessable unit (161 / 161); not assessable in 7.** Below at w0.00, w0.25 (f0.10) and w0.25 (f0.05): 28 / 28 each; above at w0.75 (f0.10) and w0.75 (f0.05): 28 / 28 each; above at w1.00: 21 / 21, the 7 failed units having no rho. Read strictly ("unit by unit"), P4 is not fully confirmed because 7 units cannot be checked.

**Consequence for step 8 (not decided here):** with SoupX marker-guided failed at mm_w1.00_c6_f0.10 in all 5 seeds, the frozen rules give it no score there: M1b's second step (0.75 -> 1) has 0 contributing seeds, and M2 for marker-guided at w_cell = 1 has none. How M1b is read when one of its two steps is not assessable is not spelled out in design F; raised with the author before any step-8 run.

Step 7 done; stopped before step 8.

### Step 7 accepted; step-8 decisions recorded before 8.0 (no step-8 score exists)

**Step 7 accepted** by the author. State when recorded: no step-8 DE or score file exists (results/04_methods/seed1-5/scores.csv are the Phase 4 files of 2026-10-05; no scores*.csv newer than step 7a anywhere under results/). Decisions (author), applied as written in step 8:
1. **M1b: frozen rule applied literally.** Step 0.75 -> 1 is not assessable (SoupX marker-guided failed at mm_w1.00_c6_f0.10 in all 5 seeds: pool 24, "Extremely high contamination estimated (0.54-0.63)"). M1b = **fails** if step 0.5 -> 0.75 fails, otherwise **inconclusive** with that reason. No without-pool-24 version. The w1.00 failures are reported descriptively (units, messages, the anchor / w0.75 rho of the same samples).
2. **M2: per correction, Phase 4's S2 set only:** OSCA 10% filter, OSCA control genes, OSCA subtraction, SoupX automatic, SoupX marker-guided, DecontX (each with the design F verdict rule over its contributing seeds; marker-guided at w1.00 not assessable). **Overall M2: fails if any correction fails; holds only if all six hold; otherwise inconclusive.** FastCAR on mm is descriptive (its judged statement is F1, on the grid).
3. **Prediction 3 ("no method failure in 7c") is recorded as NOT held.** The marker-guided failure at w_cell = 1 is a finding, not a problem; nothing is rerun or forced (no forceAccept).
4. **Added to the step-8 plan:** if E1 fails for any correction, step 8 pauses after the verdict table (8.3). Then the common-profile control (frozen design B: every sample q = 0.5 s-bar + 0.5 e, s-bar = mean peak-window soup over the 11 samples, same k_j, its own draw, RNG layer 16) is generated, checked (04z-style), run (7 methods + 3 FastCAR variants, equal-contamination null version only, 11 units) and scored (null scorer, 40 runs per method, against the same null_f0) before step 9. Estimate (from step 6 rates): code + small regression ~1 h; 11 added layers + 11 null files ~0.2 h; checks ~0.2 h; methods 11 x ~172 s ~0.55 h; FastCAR 11 x (57 + 17 + 103 s) ~0.55 h; null DE ~0.3-0.5 h; about 3 h compute in total, ~1.7 GB disk.

Then 8.0 as proposed: diffs shown first; regression (all 5 seeds byte-identical to the stored Phase 4 DE; stored null "none" reproduced); if it passes, 8.1 + 8.2, stop at the verdict table (8.3). E (8.4): the dated note is shown to the author before any refit.

### Scenario-truth scoring set: planted genes re-binned by truth r (before any step-8 score)

**Decision (author), recorded before any step-8 DE or score exists.** In the scenario-truth set (design C) the classes follow the plan's class rule with q_B replaced by the group B mean of q_cell,j = (1 - w_cell) s_j / sum(s_j) + w_cell e, for **every** gene, planted ones included:
- non-planted genes: class B (r >= 10 and the f = 0.10 added reference >= 10), C-pool unplanted (expressed, 3 <= r < 10), null otherwise, as in 04s;
- **planted genes are re-binned by their scenario-truth r:** truth class A = planted with r <= 1; truth class C = planted with 3 <= r < 10; planted genes in neither band (1 < r < 3 or r >= 10) form "planted, other band". **Planted status never changes:** every planted gene is a real change in both sets (a call with the planted sign is never false, the FDP definition is unchanged; recovery denominators are the re-binned class sizes).
- M1b (class C fold-change bias, judged on scenario truth) uses truth class C; the anchor set (plan classes) is reported alongside.
- At w_cell = 0.5 (c6_f0.10, c6_f0.05) the truth classes equal the plan's, checked in code (stop otherwise).

**Reason:** design C defines scenario truth as "the plan's class rule with q_B replaced by the group B mean of q_cell,j"; its "recovery is reported on both sets" and 04s's "at w_cell = 0 only 58 of 140 planted C genes stay in the C band" only make sense if planted genes are re-binned (with planted classes fixed, recovery would be identical in both sets).

### Step-8 verdict mechanics fixed (author accepted; before any step-8 score)

Recorded before any step-8 DE or score exists. Design F's rule per check is unchanged (holds = seed mean AND >= 3 of n contributing seeds support; fails = seed mean AND >= 3 of n against; otherwise inconclusive; n < 3 not assessable; E1 its own 40-run rule). Added (author accepted as proposed):
1. **Combining parts:** F1 over c = 6 f 0.02 / 0.05 / 0.10 / 0.20; D1 per tool over the four c = 6 f and over both tools; M2 per correction over all 6 mm scenarios (and overall over the six corrections, as decided earlier the same day); E2 per correction over its class A and class C parts; E1 / E2 overall over the judged corrections: **holds iff every part holds; fails if any part fails; otherwise inconclusive; all parts not assessable -> not assessable.** (M1a / M1b keep design F's two-step rule, which is the same rule.)
2. **E1 and E2 judge** the 6 S2 corrections (OSCA 10% filter, OSCA control genes, OSCA subtraction, SoupX automatic, SoupX marker-guided, DecontX) **and FastCAR PRIMARY**; FastCAR secondary / recommended and None are reported, labelled, not judged (as design A).
3. **E2:** per seed |recovery(eq_c6_f0.05) - recovery(f0)| <= 0.05; seed mean |mean eq - mean f0| <= 0.05; class A and class C separately.
4. **M1a "rises"** = strictly greater; **M1b "more negative"** = strictly lower (per seed and for the seed mean).

Other definitions as in Phase 4: S2 support per seed = excess (without Hb) <= 10% of None's at the same scenario and seed OR <= 5 genes; seed mean the same on the means. Class C fold-change bias per seed = median (estimated - planted log2FC) over kept class C genes (04_grid_summary.R). Recovery = recovered (planted sign) / class size over the 4 tested types. Robust version: without the seed 4 x mm_w0.25_c6_f0.10 cell.

### Step 8.0 regression: DE 5 / 5 seeds pass; null_f0 regression STOPPED (row names only); 04zg Set-line rule with negative controls

**Code** 987e5b2 (step-8 code, before any run): 04_methods_de.R opt-in FastCAR methods / CLUSTERS=data / CLASSES=scenario_truth / eq LOGFC_SHIFT / RES_ROOT, RES_DIR (defaults unchanged); scenario_truth_classes() (04_method_helpers.R); new 04b_null_de.R, 04b_statements.R, checks/04zf_step8_de_completeness.py. Step lists results/04b_de/steps/8_0_regression.txt, 8_1_de.txt (not started).

**Run** (image ambient-r:0.4; logs results/04b_de/logs/8_0, output results/04b_de/logs_8_0.out): reg_s1-s5 exit 0 (561-647 s, peak <= 1.97 GiB); reg_null exit 1 after 5 s -> STOPPED.

**DE regression (04zg, results/04b_de/regression/compare.txt): seeds 1-5 pass.** All 40 CSVs byte-identical to results/04_methods/seed<k>; summary.txt identical after masking the timestamp and run-time lines and dropping one line on the regression side: "Set: primary | ...". That line is printed since Step 4.6 (d1d1081, 2026-10-06); the stored Phase 4 summaries were written 2026-10-05; the Step 4.6 regression summary (pre-8.0 code, results/04_sens/regress_default/seed1) is identical to the new one except for the set name. **04zg rule (author):** on the regression side only a line starting exactly with "Set: <SET_NAME> |" (literal prefix, SET_NAME primary) is dropped, at most one per file (two or more fail); any other difference fails. **Negative controls** (scratch copies of the regression folder; REG_ROOT override; null line absent in all three, so overall FAIL in all, per-seed lines decisive): base copy -> seed 1 summary identical (1 Set line dropped); one other line altered ("Group B:" -> "Group B (altered):") -> seed 1 summary.txt DIFFERS; Set line duplicated -> "has 2 'Set: primary |' lines" and DIFFERS.

**Null regression STOPPED** (04b_null_de.R, SCENARIO=null_f0 METHODS=none): "Regression: null_f0 none, split 1, Paraxial mesoderm differs from the stored 04_null.R table". Read-only diagnosis: the 11 pseudo-bulk values are equal; all 7 columns of the DE table (gene_index, tested, logFC, logCPM, F, PValue, FDR) are identical(); all.equal reports only "row.names: 29452 string mismatches": the method files' pseudo-bulks carry Ensembl IDs as row names (04_null.R's have none), so the new table has Ensembl row names, the stored one 1..29452. A check artefact, not a data or DE difference. Nothing written by the null step (it stops before any output). 8.1 not started; awaiting the author's decision on the fix.

### Step 8.0 review (independent re-check): DE seeds 1-5 pass re-confirmed; reg_null classified (c), all 40 tables; check-only fix proposed, not applied; 04zg Set-line rule re-tested

Read-only review; no results/ or data/ file changed, reg_null not rerun, 8.1 not started.

**reg_null log** (results/04b_de/logs/8_0/reg_null.log, complete): "calcNormFactors has been renamed to normLibSizes" / "Error: Regression: null_f0 none, split 1, Paraxial mesoderm differs from the stored 04_null.R table" / "Execution halted"; exit 1, 5 s, peak 0.36 GiB.

**DE seeds 1-5:** 04zg rerun to stdout gives output identical to results/04b_de/regression/compare.txt: per seed 8 / 8 CSVs cmp-identical (failures, planted_genes, rho, rho_f0_vs_implied, rho_no_pool24, rho_per_sample, scores, scores_by_type); summary.txt identical after masking line 1 (timestamp) and the "<n> s" line, with exactly one "Set: primary |" line dropped. Overall FAIL only from the missing null line.

**reg_null classified (c), wrong expectation in the comparison**, now shown on all 40 tables, not only the first (new checks/04zh_step8_null_rownames_diag.R, project mounted :ro): all 40 rebuilt "none" tables have the stored column names and every column identical(); all.equal() reports only "row.names: 29452 string mismatches" in all 40. Cause: pb_mat() (vapply) takes the per-sample pseudo-bulks' Ensembl row names, filterByExpr's keep is named, so de_pseudobulk()'s data.frame gets Ensembl row names; 04_null.R's pseudo-bulks had none and its stored tables carry character row names "1".."29452" (not automatic row names: resetting the new row names to NULL does not reproduce them; the first attempt of the check failed its positive control for that reason).

**Proposed check-only fix (not applied; awaiting the author):** in 04b_null_de.R's regression block, require rownames(tab) identical to genes$ensembl and rownames(ref) identical to as.character(1:n), then compare a copy of tab with row names set to rownames(ref) by identical(); tab itself (used for calls downstream) unchanged. Everything else (column names and order, all 7 columns, class, other attributes) still compared exactly. 04zh: 40 / 40 pass the proposed rule. Controls (split 1, Paraxial mesoderm), all as expected: logFC + 1e-12 on one gene, one tested flag flipped, row names rotated by one, one FDR set NA, extra attribute, new row names NULL -> all FAIL; stored table given Ensembl row names (positive) -> PASS.

**04zg Set-line rule re-tested** (scratch copies of the 5 seed folders, REG_ROOT; seed 1 summary edited; per-seed lines decisive): unedited -> identical; another line altered ("Group A" -> "Group A (altered)") -> DIFFERS; Set line duplicated -> "has 2 'Set: primary |' lines" + DIFFERS; "Set: secondary |" -> DIFFERS; leading space -> DIFFERS; "Set: primary," (no " |") -> DIFFERS; extra line after it -> DIFFERS. Two behaviours within the rule as written, flagged to the author: a changed field inside the Set line ("legacy: TRUE") passes (the whole line is dropped by prefix), and a missing Set line passes (0 dropped). The "<n> s" mask applies to any such line on both sides (one per stored summary).

### Step 8.0: row-name rule added to 04b_null_de.R's null_f0 regression (author approved)

**Decision (author):** apply the check-only fix proposed in the previous entry. 04b_null_de.R regression block: stop ("unexpected row names") unless rownames(tab) is identical to genes$ensembl and rownames(ref) to as.character(1:n); then a copy of tab with rownames(ref) put in must be identical() to ref (stop otherwise, message unchanged). tab itself, used for calls and logFC shifts, is unchanged; nothing else in the script changed apart from the header comment.

**Controls** (checks/04zh_step8_null_rownames_diag.R, its rule now the same steps as the script's; it finds 04b_null_de.R's setup block by its first and last lines instead of fixed line numbers, which the header comment shifted; project mounted :ro, image ambient-r:0.4): 40 / 40 rebuilt "none" tables pass; split 1 Paraxial mesoderm controls: logFC + 1e-12 on one gene, one tested flag flipped, row names rotated by one, one FDR set NA, extra attribute, new row names NULL -> all FAIL; stored table with Ensembl row names (positive) -> PASS. reg_null not yet rerun.

### Step 8.0: 04zg Set-line rule tightened to the exact full line (author decision)

**Decision (author):** replace the prefix rule. The regression summary must contain exactly one line equal to SET_LINE = "Set: primary | samples: 11 | formula: primary | legacy: FALSE | SoupX variant: none (default range)" (grep -xF, exact string) and the stored summary no line starting "Set: "; that one line is dropped, everything else compared as before (line 1 and "<n> s" masked on both sides). SET_LINE = the Step 4.6 regression line (results/04_sens/regress_default/seed1/summary.txt line 4) with its set name regress_default -> primary; all 5 new regression summaries carry it once. The per-seed line now says "identical" only if the count checks also pass.

**Controls** (scratch copies, REG_ROOT / STORED_ROOT; seed 1 edited; the other seeds' 4 summaries and seed 1's 8 CSVs stay identical in every case): unchanged -> identical; Set content changed (legacy: TRUE), Set line missing, Set line duplicated, set name secondary, trailing space on the Set line -> "0 (or 2) lines equal to the expected Set line" + DIFFERS; other line altered ("Group A" -> "Group A (altered)") -> DIFFERS; stored summary given the Set line -> "stored summary.txt has 1 'Set: ' lines" + DIFFERS. On the real outputs seeds 1-5 all identical; overall still FAIL only on the missing null_f0 line (reg_null not yet rerun).

### Step 8.0 regression PASS (reg_null rerun, 04zg); step 8.1 launched

**reg_null rerun** (code 7be294a / 64e304e, image ambient-r:0.4; step list results/04b_de/steps/8_0_rerun_null.txt = the reg_null line of 8_0_regression.txt; logs results/04b_de/logs/8_0_rerun_null, so the 8.0 logs keep the first attempt): exit 0, 80 s, peak 0.51 GiB; summary "Regression: none reproduces the stored 04_null.R tables in 40 / 40 runs".

**04zg** (tightened rule) -> results/04b_de/regression/compare_after_fix.txt (compare.txt keeps the first comparison): 40 / 40 CSVs identical, 5 / 5 summaries identical with the expected Set line dropped, null_f0 40 / 40: **REGRESSION PASS**, exit 0.

**8.1 launched** 2026-10-16 15:12:39 UTC, code 64e304e, detached, results/04b_de/steps/8_1_de.txt, logs results/04b_de/logs/8_1, runner output results/04b_de/logs_8_1.out; no ALLOW_EXIT (no memory-cap exit is expected in DE, so any non-zero exit stops the chain). The list has 27 steps: 25 DE (fastcar, datacl, eq, mm_anchor, mm_truth x 5 seeds) + 2 null (null_f0, eq_null_c6_f0.05), not 27 DE + 2 null as written in the approval; run as committed. Next: 8.2 (04zf), 04b_statements.R, stop at the 8.3 verdict table.

### Step 8.1 STOPPED at null_f0 (step 16 / 27): osca_subtract loses column names in 04b_null_de.R; fix proposed, not applied

**Run** (launched 15:12:39 UTC, code 64e304e): steps 1-15 exit 0 - de_fastcar_s1-s5 (205-232 s, peak 1.58 GiB), de_datacl_s1-s5 (246-264 s, 1.17 GiB), de_eq_s1-s5 (210-215 s, 1.31 GiB); null_f0 exit 1 after 465 s (peak 1.19 GiB) -> STOPPED, runner exited, nothing else started (null_eq, de_mma_*, de_mmt_* not run).

**Error** (results/04b_de/logs/8_1/null_f0.log): "Error in de_pseudobulk(pb, cd) : de_pseudobulk: pb columns and coldata rows differ". 40 DE fits precede it (none; osca_filter / osca_control reuse none's), so it is the first osca_subtract DE. results/04b_null/null_f0/ is empty (the script writes only at the end).

**Cause (script error, class (a)):** osca_subtract() (04_method_helpers.R) returns dimnames(out) <- NULL; 04_methods_de.R resets colnames(pb) <- samples before every DE, 04b_null_de.R does not. reg_null (METHODS=none) never reached this code. The "50 or more warnings" line is not new: it is in the Phase 4 regression log reg_s1 and in all five de_eq logs.

**Proposed fix (not applied; awaiting the author):** 04b_null_de.R line 123: after osca_subtract(), colnames(pb) <- as.character(SIM$samples), as 04_methods_de.R does. Only the osca_subtract runs are affected; the null_f0 regression compares only method none, so what is compared is unchanged. Resume: rerun 8_1_de.txt with the same command; DONE_FILE skips the 15 finished steps (null_f0 has no summary.txt).

### 04b_null_de.R: osca_subtract keeps the matrix's own names; pre-output guard (author approved, with changes)

**Decision (author):** instead of assigning SIM$samples, save and restore the matrix's own names around osca_subtract() (cn <- colnames(pb); rn <- rownames(pb); ...; colnames(pb) <- cn; rownames(pb) <- rn), so no sample order is assumed (the osca_subtract DE tables now carry the Ensembl row names like the other methods'; no output writes row names). **Guard** before any output is written: every non-failed method has all 40 split x type runs, once each, and every run's DE matrix has column names identical() to the first run's (sample names; NULL fails); otherwise stop.

**Controls** (checks/04zi_step8_null_guard_controls.R, the guard block evaluated as in the script on synthetic run lists): complete -> pass; one run missing, one run duplicated, sample order reversed in one run, column names NULL in one run, NULL in the first run, a non-failed method with no runs -> stop; failed method absent -> pass. Next: relaunch 8.1 (15 finished steps skipped by DONE_FILE).

### Step 8.1 done; 8.2 completeness passes; 8.3 verdict table (as computed, no interpretation)

**8.1** (resumed 16:53:08 UTC on code a6ff217, DONE_FILE skipping the 15 finished steps; runner output results/04b_de/logs_8_1_resume.out): null_f0 exit 0 (991 s, 1.77 GiB), null_eq exit 0 (956 s, 1.76 GiB), de_mma_s1-s5 and de_mmt_s1-s5 exit 0 (818-904 s, <= 2.70 GiB); ALL STEPS DONE, 27 / 27.

**reg_null passed before 8.1:** rerun exit 0 at 15:12:16 UTC, "none reproduces the stored 04_null.R tables in 40 / 40 runs (identical())"; 04zg REGRESSION PASS 15:12:23; 8.1 launched 15:12:39. The same regression line is in 8.1's own null_f0 summary (code a6ff217), 40 / 40.

**8.2** (checks/04zf_step8_de_completeness.py -> results/04b_de/completeness.txt): ALL CHECKS PASS, exit 0. Every set x seed x scenario x method is scored (4 rows) or a failure listed in failures.csv, as derived from the unit CSVs; consistency 1,664 shared rows identical (Phase 4 rows, fastcar set); both nulls 40 runs per non-failed method. The failures are exactly the unit failures recorded in steps 3, 4, 6, 7: FastCAR recommended (step-3 76-unit pattern; eq all seeds and eq_null; mm sample 28 in seeds 1, 2, 5 and sample 16 at f0.10 in seeds 2, 3, 5); FastCAR secondary c1_f0.10 seeds 1, 2, 5; datacl SoupX automatic and marker-guided c1_f0.10 seeds 1, 2, 5; SoupX marker-guided mm_w1.00_c6_f0.10 all 5 seeds; null_f0 none.

**8.3** (analysis/04b_statements.R, unchanged since 987e5b2; image ambient-r:0.4; exit 0; outputs results/04b_de/statements/ verdicts.csv, parts.csv, seed_values.csv, e1_null.csv, descriptive.csv, summary.txt; log results/04b_de/statements_run.log). Robust = without seed 4 x mm_w0.25_c6_f0.10. sup / ag = seeds supporting / against; n = contributing seeds. Recorded as computed; no interpretation.

| Statement | Primary | Robust |
|---|---|---|
| F1 | fails | fails |
| E1 | fails | fails |
| E2 | fails | fails |
| M1a | holds | holds |
| M1b | inconclusive | inconclusive |
| M2 | fails | fails |
| D1 | holds | holds |

Parts (robust identical unless given):
- **F1** FastCAR primary vs None, class B excess without Hb: c6_f0.02 23.4 vs 43.4, 0 / 5 (5) fails; c6_f0.05 99.8 vs 155.0, 0 / 5 (5) fails; c6_f0.10 211.6 vs 314.6, 0 / 5 (5) fails; c6_f0.20 239.6 vs 363.8, 0 / 5 (5) fails.
- **E1** eq_null / null_f0 runs with any call (of 40), d: OSCA 10% filter 0 / 1, -1 holds; OSCA control genes 0 / 1, -1 holds; OSCA subtraction 3 / 1, 2 holds; SoupX automatic 1 / 1, 0 holds; SoupX marker-guided 6 / 1, 5 **fails**; DecontX 7 / 0, 7 **fails**; FastCAR primary 0 / 0, 0 holds. Not judged: None 1 / 1, 0; FastCAR secondary 1 / 1, 0; FastCAR recommended failed at eq_null, not assessable.
- **E2** recovery eq_c6_f0.05 vs own f0 (class A; class C; per correction): OSCA 10% filter 0.366 vs 0.784, 0 / 5 fails; 0.000 vs 0.209, 0 / 5 fails; fails. OSCA control genes 0.071 vs 0.709, 0 / 5 fails; 0.000 vs 0.123, 0 / 5 fails; fails. OSCA subtraction 0.759 vs 0.805, 3 / 2 holds; 0.466 vs 0.640, 0 / 5 fails; fails. SoupX automatic 0.791 vs 0.806, 5 / 0 holds; 0.724 vs 0.749, 5 / 0 holds; holds. SoupX marker-guided 0.746 vs 0.807, 0 / 5 fails; 0.457 vs 0.749, 0 / 5 fails; fails. DecontX 0.791 vs 0.804, 5 / 0 holds; 0.463 vs 0.520, 3 / 2 inconclusive; inconclusive. FastCAR primary 0.709 vs 0.776, 1 / 4 fails; 0.426 vs 0.656, 0 / 5 fails; fails. n = 5 in every part.
- **M1a** (SoupX marker-guided, scenario truth, class B excess): 0.5 -> 0.25 1.0 -> 40.2, 5 / 0 (5) holds [robust 1.0 -> 45.2, 4 / 0 (4) holds]; 0.25 -> 0 40.2 -> 241.6, 5 / 0 (5) holds [robust 45.2 -> 252.8, 4 / 0 (4) holds].
- **M1b** (class C log2FC bias, scenario truth): 0.5 -> 0.75 -0.131 -> -0.400, 5 / 0 (5) holds; 0.75 -> 1 not assessable (n 0: marker-guided failed at w1.00 in all seeds); statement inconclusive (rule of 2026-10-16, decision 1).
- **M2** (anchor set, excess mean vs None, sup / ag, n 5 unless given). None: w0.00 f.10 205.0; w0.25 f.10 285.0; w0.75 f.10 265.6; w1.00 f.10 195.0; w0.25 f.05 164.6; w0.75 f.05 145.6.
  - OSCA 10% filter: 0.0 5/0; 0.0 5/0; 0.0 5/0; 2.0 5/0; 0.0 5/0; 0.0 5/0; all hold -> holds.
  - OSCA control genes: 0.0 5/0 in all six -> holds.
  - OSCA subtraction: 164.6 0/5 F; 43.8 1/4 F; 1.0 5/0 H; 1.6 5/0 H; 3.2 5/0 H; 0.6 5/0 H -> fails.
  - SoupX automatic: 182.2 0/5 F; 13.4 5/0 H; 117.0 0/5 F; 187.6 0/5 F; 6.8 5/0 H; 27.8 0/5 F -> fails.
  - SoupX marker-guided: 159.8 0/5 F; 35.6 2/3 F; 1.2 5/0 H; not assessable (n 0); 4.6 5/0 H; 1.4 5/0 H -> fails.
  - DecontX: 167.8 0/5 F; 19.2 4/1 H; 4.4 5/0 H; 45.4 0/5 F; 1.0 5/0 H; 0.6 5/0 H -> fails.
  - Robust w0.25 f.10 (None 291.2, n 4): OSCA 10% filter 0.0 4/0 H; OSCA control genes 0.0 4/0 H; OSCA subtraction 51.2 0/4 F; SoupX automatic 14.0 4/0 H; SoupX marker-guided 40.5 1/3 F; DecontX 23.0 3/1 H. No verdict changes.
- **D1** (data clusters vs None; all 5 / 0 (5) holds): SoupX automatic 0.4 / 0.6 / 0.4 / 2.0, DecontX 0.2 / 0.2 / 0.0 / 1.0 vs None 43.4 / 155.0 / 314.6 / 363.8 at c6 f 0.02 / 0.05 / 0.10 / 0.20.

Descriptive (mean [min, max] (n)):
- **F2** class C recovery, FastCAR primary / SoupX automatic / None: c6_f0.10 0.334 [0.236, 0.521] / 0.686 [0.671, 0.707] / 0.613 [0.586, 0.650]; c6_f0.20 0.256 [0.193, 0.357] / 0.581 [0.564, 0.621] / 0.514 [0.507, 0.521]; n 5 each; FastCAR > SoupX automatic 0 of 5 seeds, > None 0 of 5, at both.
- **F3** FastCAR primary class C log2FC bias: c6 f 0.02 0.123 [0.077, 0.165]; 0.05 0.259 [0.241, 0.280]; 0.10 0.441 [0.362, 0.486]; 0.20 0.593 [0.520, 0.706]; n 5; < 0 in 0 of 5 seeds at each.
- **D2** class C recovery data - atlas clusters (f0 / c6 0.02 / 0.05 / 0.10 / 0.20; n 5): SoupX automatic +0.026 / +0.030 / +0.019 / +0.011 / +0.050; SoupX marker-guided +0.020 / +0.021 / +0.011 / -0.003 / +0.010; DecontX +0.053 / +0.051 / +0.056 / +0.036 / +0.013 (ranges in descriptive.csv).
- Alongside F1 (not judged), class B excess at c6 f 0.02 / 0.05 / 0.10 / 0.20: FastCAR secondary 43.4 / 155.0 / 313.2 / 363.4 (n 5); FastCAR recommended 15.8 (5) / 52.0 (2) / 154.0 (1) / NA (failed in all seeds).

**E1 failed**, so the common-profile control is required before step 9 (decision 4 of 2026-10-16). SoupX marker-guided d = 5: predicted (entry "Expectation recorded before E1 scoring", this log, 2026-10-15). DecontX d = 7: not predicted. Step 8 paused after 8.3.

## 2026-10-17

### Common-profile control approved (s-bar reading recorded before generation); E1 detail (post hoc, descriptive)

**Decision (author): common-profile control approved** as proposed (code diff and regression plan shown first; nothing generated yet). Scenario row 18 `eqcp_null_c6_f0.05` in SIM$scenarios (c 6, f 0.05, groups both, source base, family eq = seed slot 0, RNG layer 16; rows 1-17 unchanged); generator layers `eqcp_added` and `eqcp_null_c6_f0.05`; 04z PROFILE=common (results/checks/04z_eqcp_checks); 04y guards: case 2 (hard-coded 17 rows) marked state-dependent, new cases 37-42; 04b_null_de.R allow-list; 04zf WITH_CONTROL=1 (opt-in); new analysis/04b_e1_control.R (8.3 E1 table + control columns; recomputes eq_null and stops unless equal to the stored e1_null.csv; E1's d rule applied to the control labelled "control; not judged"); scripts/make_eqcp_steps.sh. Order: cp0 regression (6 generator regenerations md5-identical; 04y guards seeds 1-2; 04z default mode into a scratch OUT_DIR; eq_null null DE rerun into a scratch RES_DIR, identical to the stored CSVs; 04_base / 04_sim md5 list unchanged); if it passes, the chain cp_a (generate 22) -> cp_b (04z, 25 rows) -> cp_c (7 methods x 11, STOP_ON_FAIL) -> cp_d (FastCAR 3 x 11) -> cp_e (null DE, E1 table), then 04zf with and without WITH_CONTROL; stop on any failure.

**Reading of s-bar (author, before generation):** design B's "s-bar = mean peak-window soup over the 11 samples" = the mean of the normalised per-sample peak-window profiles, s-bar = mean_j(s_j / sum(s_j)) (shared.rds soup_peak), q = 0.5 s-bar + 0.5 e (eqcp_q(), sim_helpers.R). **Reason:** pooled raw counts (sum_j s_j / sum) would weight samples by their soup depth, so pool 24 (10-40x more ambient RNA per droplet) would dominate the common profile. With this reading the common q equals q_all, the equal-contamination soup the null scorer (04b_null_de.R) already uses for the ambient enrichment r of calls (checked: max |q - q_all| = 7e-18, sum 1), so the r of a control call is the exact enrichment of the added soup.

**E1 detail (post hoc, descriptive; no new statement).** Read-only from results/04b_null/<scenario>/calls.csv, runs.csv and the 10 stored Phase 4 null splits (data/intermediate/04_null/de_tables.rds). Pool 24 = samples 33, 34, 35; each split puts 2 of them in one group (A in splits 2, 3, 5, 7, 10; B in 1, 4, 6, 8, 9). eq_null_c6_f0.05, runs with calls (split, type: gene, direction in group B, r = q_all / p_T):
- SoupX marker-guided (6 runs, 8 calls): split 2 (2 pool-24 in A) PM Rhox5 up (16.52); split 3 (A) SE Rbp4 up (22.24), Acta1 up (0.88); split 7 (A) Mes Apoa1 up (22.69); split 8 (B) PM Rhox5 down (16.52); split 9 (B) PM Afp down (14.74), SE Rbp4 down (22.24), Acta1 down (0.88). r >= 10 in 6 of 8 calls; no Hb call.
- DecontX (7 runs, 7 calls): split 2 (A) Mes Epcam up (5.45); split 3 (A) Mes Cotl1 up (8.15); split 5 (A) PM S100a1 up (6.69), SE Ass1 up (7.74); split 8 (B) Mes Epcam down (5.45); split 9 (B) Mes Cotl1 down (8.15), SE Acta1 down (0.88). 3 <= r < 10 in 6 of 7; no Hb call.
- Own f = 0 null (null_f0): marker-guided 1 run (split 9 (B), SE Acta1 down, r 0.88); DecontX none.

**Observation:** every call by both methods is down in the group holding two pool 24 samples (up in the group holding one), with the sign flipping when the allocation flips (same genes recur with mirrored signs: Rhox5, Rbp4, Acta1, Epcam, Cotl1). The same holds for every call of every method in both eq_null_c6_f0.05 and null_f0 (calls.csv, up_in_pool24_heavy FALSE in all). For SoupX marker-guided this confirms the expectation recorded before scoring (2026-10-15: excess tracks pool 24's allocation); for DecontX the same pattern is observed but was not predicted. (Correction to an earlier report: split 9 Mes Cotl1 has logFC -7.38, r 8.15; an earlier table mixed the two.)

### Common-profile control: cp0 regression PASS; chain launched

**cp0 regression** (code f0b9a9d, image ambient-r:0.4; results/04b_eqcp/steps/cp0_regression.txt, logs results/04b_eqcp/regression/logs): 12 / 12 steps exit 0 (peak <= 3.59 GiB; null DE rerun 1,119 s). Comparison (analysis/checks/04zj_eqcp_regression_compare.py -> results/04b_eqcp/regression/compare.txt): **REGRESSION PASS**, 23 / 23 - generator 6 / 6 md5-identical (planted s1/16, c6_f0.10 s1/33, eq_added 28, eq s3/24, eq_null 28, mm_w0.25 s4/24); 04y guards seeds 1-2 (TAG=cp): cases 1, 3-20, 26-30, 32-36 identical to the s7 records (tempdir masked), 24-25 pass, case 2 FALSE as expected (state-dependent: 18 rows), new 37-42 pass; 04z default mode: q_own.rds md5-identical, added 28 and eq_null 24 rows identical except seconds; eq_null null DE: runs / calls / failures / logfc_shift byte-identical, summary identical except timestamp and seconds; 04_base + 04_sim md5 list (524 files) unchanged.

**Chain launched** (detached): cp_a_generate (22) -> cp_b_checks (26) -> cp_c_methods (11, STOP_ON_FAIL=1) -> cp_d_fastcar (33) -> cp_e_null (2); stops at the first failing list. Runner output results/04b_eqcp/logs_chain.out.

### M2 direction (post hoc, descriptive; no new statement)

Per correction x mm scenario x seed, the class B false calls (without Hb) of the step-8 mm sets split by direction in group B. Method: analysis/checks/04zk_m2_direction_posthoc.R sources the unchanged 04_methods_de.R (anchor classes; scenarios f0 + the 6 mm; None + the six S2 corrections; project mounted read-only, outputs in a scratch folder), then reads its in-memory calls and DE tables; truth classes from scenario_truth_classes(). **Check:** recomputed B_FP and B_FP_noHb equal the stored mm_anchor and mm_truth scores_by_type.csv in all 1,920 rows (5 seeds x 384); ~8.5 min per seed. Output results/04b_de/posthoc/m2_direction.csv.

Anchor set, seed mean (n 5) of calls up / down in group B, summed over the 4 types (totals; M2's excess subtracts f0's 0-0.4):

| Correction | w0.00 f.10 | w0.25 f.10 | w0.75 f.10 | w1.00 f.10 | w0.25 f.05 | w0.75 f.05 | f0 |
|---|---|---|---|---|---|---|---|
| None | 205.0 / 0 | 285.0 / 0 | 265.6 / 0 | 194.8 / 0.2 | 164.6 / 0 | 145.6 / 0 | 0 / 0 |
| OSCA 10% filter | 0 / 0 | 0 / 0 | 0 / 0 | 2.0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| OSCA control genes | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| OSCA subtraction | 164.8 / 0 | 43.8 / 0.2 | 0 / 1.2 | 0 / 1.8 | 3.4 / 0 | 0 / 0.8 | 0 / 0.2 |
| SoupX automatic | 182.6 / 0 | 12.0 / 1.8 | 117.0 / 0.4 | 187.4 / 0.6 | 7.0 / 0.2 | 28.0 / 0.2 | 0 / 0.4 |
| SoupX marker-guided | 160.0 / 0 | 35.4 / 0.4 | 0 / 1.4 | failed | 4.4 / 0.4 | 0 / 1.6 | 0 / 0.2 |
| DecontX | 167.8 / 0 | 17.0 / 2.2 | 4.4 / 0 | 45.4 / 0 | 0.6 / 0.4 | 0.6 / 0 | 0 / 0 |

Scenario-truth set: same direction pattern with higher counts at w0.00 (None 291.6; subtraction 249.4, SoupX automatic 264.8, marker-guided 241.8, DecontX 228.4; all up, 0 down) and w1.00 (None 256.8; OSCA 10% filter 14.6; SoupX automatic 231.2 / 0; DecontX 50.6 / 0); other columns within ~6 of the anchor values.

**Observation:** in every failing M2 cell (subtraction, both SoupX and DecontX at w0.00; SoupX automatic at w0.75 and w1.00 and f.05 w0.75; DecontX at w1.00; subtraction / marker-guided at w0.25 f.10) the class B calls are almost all up in group B (under-correction); calls down in B are at most ~2 per cell (seed mean), mainly subtraction and marker-guided at w0.75. Same on the scenario-truth set. An over-correction explanation of the M2 failures, suggested earlier in review, is not supported by these counts.

### E (matched-error recovery) fixed before any refit (exploratory, post hoc; read after the 8.3 results were known)

Approved by the author as drafted (items 7 and 8 as proposed). No refit has run.
1. **Status.** Descriptive only; no judged statement, no verdict; labelled post hoc in the step-9 addendum.
2. **Cells** (method x tested type x scenario x seed; nulls excluded, no planted genes): Phase 4 grid 8 scenarios x 5 seeds x 7 methods (OSCA filter / control = None's fit with genes removed); FastCAR 3 variants x 8 x 5; data clusters (SoupX automatic, SoupX marker-guided, DecontX) x 8 x 5; eq_c6_f0.05 x 5 seeds x 10 methods; mm 6 scenarios x 5 seeds x 10 methods. A failed method x scenario x seed has no value and is counted.
3. **Inputs (correction to design E).** The stored per-gene detail (04_report_de_detail.R) keeps only genes with FDR <= 0.10 (plus Hb and planted), and a matched-FDP prefix can extend beyond that, so **every cell is refitted** with full per-gene vectors (tested, OSCA keep mask, PValue, logFC): the unchanged 04_methods_de.R is sourced with each set's original settings (as in 8.1) and RES_DIR set to a refit folder; vectors are read from its DE cache; OSCA keep masks are recomputed with the same functions and must reproduce the calls at 0.05. **Verification before use:** each refit's scores_by_type.csv must be byte-identical to the stored one for that set and seed (Phase 4 grid: results/04_methods; 4b sets: results/04b_de), else stop. mm anchor and mm truth share one fit (only the classes differ).
4. **Ranking.** Untested or OSCA-removed genes cannot be called and are never ranked; the rest are ranked by PValue, tied p-values form one block, prefixes end only at block boundaries. Realised FDP of a prefix = (non-planted + wrong-sign planted) / prefix size. Planted status never changes: correct-sign planted genes of any band (including "planted, other band") are true.
5. **Targets 0.01, 0.05, 0.10.** The largest non-empty prefix with realised FDP <= target; none -> **unattainable** (never interpolated). Recovery of class A and C = correct-sign planted in the prefix / full class size (filtered = not found). Also reported: prefix size and the BH FDR at the prefix end.
6. **Classes.** Plan classes everywhere; for mm, recovery on both the anchor and scenario-truth sets, neither primary. FDP does not depend on the class set.
7. **Aggregation.** Per type is the unit. The 4-type pooled recovery (sum recovered / sum class size) only when all 4 types attain the target; otherwise "unattainable (k of 4 types)".
8. **Comparisons.** Paired within-seed differences, each method minus None (same scenario and seed), mean [min, max] over contributing seeds with n; all pairwise differences in the CSV.
9. **Robust version:** without seed 4 x mm_w0.25_c6_f0.10.
10. **Outputs:** vectors in data/intermediate/04b_matched/ (not tracked); tables in results/04b_matched/.
11. **Compute** (measured 8.1 / 8.0 DE times per seed): Phase 4 grid ~605 s x 5 ~50 min; FastCAR ~215 s x 5 ~18 min; data clusters ~253 s x 5 ~21 min; eq ~213 s x 5 ~18 min; mm ~845 s x 5 ~70 min (both class sets) -> **~3.0 h of refits** + ~0.5 h analysis (above design E's 2.9 h because f0 and c = 6 are refitted too); peak <= ~2.7 GiB; after the control chain, one R process per set x seed.
12. **Order:** note approved -> code diff shown -> seed 1 of one set as a check -> author's OK -> full refits.

### Common-profile control done; E1 table with control columns (control descriptive, not judged)

**Chain** (code f0b9a9d / 135a1d4, image ambient-r:0.4; results/04b_eqcp/run_chain.sh, logs results/04b_eqcp/logs/<list>, runner output results/04b_eqcp/logs_chain.out): 10:26-12:15 UTC, every step exit 0. cp_a 22 / 22 (generation); cp_b 26 / 26: 04z PROFILE=common **ALL CHECKS PASS** (results/checks/04z_eqcp_checks/summary.txt: 24 / 24 rows, 0 failing; realised median added fraction 0.05 -0.000061 to +0.000117, tolerance +-0.002; variance / mean 1.0067 [0.9562, 1.0346], no lean; reproduce added 28 and null 24 identical); cp_c 11 / 11 methods (150-211 s, peak <= 5.0 GiB; no method failure); cp_d 33 / 33 FastCAR units (recommended fails on sample 28, "range too small", as in eq_null); cp_e null DE (985 s, 40 runs per non-failed method) and 04b_e1_control.R (eq columns recomputed = stored e1_null.csv). **04zf** default: ALL CHECKS PASS; WITH_CONTROL=1 (results/04b_eqcp/completeness_with_control.txt): ALL CHECKS PASS, eqcp_null failures = expected (fastcar_recommended).

**E1 table** (results/04b_de/statements/e1_control.csv; runs with any call of 40; d = version - null_f0; control rule descriptive, the frozen design judges E1 on eq_null only):

| Method | null_f0 | eq_null | d_eq (8.3) | control | d_cp | control rule |
|---|---|---|---|---|---|---|
| None (not judged) | 1 | 1 | 0 | 1 | 0 | holds |
| OSCA 10% filter | 1 | 0 | -1 holds | 0 | -1 | holds |
| OSCA control genes | 1 | 0 | -1 holds | 0 | -1 | holds |
| OSCA subtraction | 1 | 3 | 2 holds | 2 | 1 | holds |
| SoupX automatic | 1 | 1 | 0 holds | 3 | 2 | holds |
| SoupX marker-guided | 1 | 6 | 5 **fails** | 3 | 2 | holds |
| DecontX | 0 | 7 | 7 **fails** | 2 | 2 | holds |
| FastCAR primary | 0 | 0 | 0 holds | 0 | 0 | holds |
| FastCAR secondary (not judged) | 1 | 1 | 0 | 1 | 0 | holds |
| FastCAR recommended (not judged) | 0 | failed | n/a | failed | n/a | not assessable |

Control calls (post hoc, descriptive; split, type, gene, direction in B, which group holds 2 pool 24 samples, r): marker-guided 5 calls - split 2 PhM Rhox5 up, Smim1 up (2 in A); split 8 PhM Rhox5 down, Smim1 down (2 in B); split 9 SE Acta1 down (2 in B; the same call as in its null_f0). DecontX 2 - split 7 Mes Cotl1 up (2 in A); split 9 SE Acta1 down (B). SoupX automatic 4 - split 3 SE Acta1 up (A); split 9 PM Lmo2 down, SE Lmo2 **up** (B), SE Acta1 down (B). Subtraction 3 - split 7 PM Ttr up, Rbp4 up (A); split 9 SE Acta1 down (B). None and FastCAR secondary: split 9 SE Acta1 down (B). All control calls are down in the group holding two pool 24 samples except SoupX automatic's split 9 SE Lmo2 (up in it). Recorded without interpretation.

### E seed-1 check (mm set) passes; full refits await the author's OK

Code 4e4510c (analysis/04b_matched_error.R), image ambient-r:0.4.

**MODE=refit SET=mm SEED=1** (log results/04b_matched/check_logs/refit_mm_s1.log; ~20 min, ~6 min above the 845 s DE estimate for the truth check and vector extraction): refit scores_by_type.csv md5-identical to results/04b_de/mm_anchor/seed1/scores_by_type.csv; truth-set scoring from the same fit equals the stored mm_truth rows; OSCA keep masks reproduce the 0.05 calls; 324 cells stored (data/intermediate/04b_matched/mm_seed1.rds, 58 MB).

**MODE=analyse SETS=mm SEEDS=1** into results/04b_matched/check_seed1 (4 s): 1,608 cell x class-set x target rows; unattainable per-type cells 74 / 74 / 66 of 536 at 0.01 / 0.05 / 0.10. Failures carried as no value (FastCAR recommended at every f > 0 scenario; marker-guided at w1.00).

**Consistency check** (the BH call set is a p-value prefix): in all 289 plan-class cells whose stored FDP at FDR 0.05 is <= the target, the matched prefix is attainable and at least as long as the call set (0 violations). Not interpreted. Revised refit estimate from this timing: ~3.5-4 h for the remaining 24 set x seed refits.

## 2026-10-21

### E (matched-error recovery) done; all Phase 4b computation complete (post hoc, descriptive; no statement, no verdict)

**Refits.** Code 4e4510c (analysis/04b_matched_error.R unchanged); image ambient-r:0.4; chain results/04b_matched/run_chain.sh, runner output results/04b_matched/logs_chain.out, logs results/04b_matched/logs/. e_refit 2026-10-17 14:17-18:15 UTC: 24 refits run, each exit 0 (212-1,593 s; peak anon <= 3.13 GiB); refit_mm_s1 skipped (DONE output from the seed-1 check, same code). e_analyse (MODE=analyse, all sets, seeds 1-5) exit 0, 31 s, 18:16 UTC. datacl seed 5 took 1,593 s (others 250-265 s): its memory log has a 1,271 s gap (16:10-16:31 UTC); the run was interrupted and resumed, finished and passed its checks.

**Identity checks, 25 / 25 pass** (each refit stops otherwise; logged per refit; the md5 of every refit scores_by_type.csv was re-compared against the stored one, 25 / 25 identical): phase4 seeds 1-5 vs results/04_methods/seed<k>; fastcar, datacl, eq vs results/04b_de/<set>/seed<k>; mm vs results/04b_de/mm_anchor/seed<k>, and the truth-set scoring from the same fit equals the stored mm_truth rows in all 5 seeds; OSCA filter / control keep masks reproduce the 0.05 calls in every cell (no stop). Cells stored per seed: phase4 204-224, fastcar 100-112, datacl 120-128, eq 76, mm 324-356 (data/intermediate/04b_matched/, 786 MB).

**Outputs** (results/04b_matched/): cells.csv (15,996 cell x class-set x target rows), pooled.csv, pairwise.csv, diff_vs_none.csv (primary and robust), summary.txt. Check: attainability and prefix size are identical between plan and truth rows of the same cell (3,276 truth rows, 0 differ; FDP does not depend on the class set).

**Unattainable per-type cells** (plan rows = unique method x type x scenario x seed cells; summary.txt also counts mm truth rows: 365 / 353 / 331):

| Set | cells per target | 0.01 | 0.05 | 0.10 |
|---|---|---|---|---|
| phase4 | 1,060 | 30 | 28 | 27 |
| fastcar | 520 | 83 | 80 | 78 |
| datacl | 616 | 28 | 26 | 25 |
| eq | 380 | 0 | 0 | 0 |
| mm | 1,664 | 192 | 185 | 173 |

By method (0.01 / 0.05 / 0.10): None 28 / 26 / 25 of 160 in each Phase 4 grid set (c6_f0.20 15 / 15 / 15 of 20; c6_f0.10 5 / 5 / 4; c1_f0.10 6 / 6 / 6) and 39 / 36 / 34 of 180 in mm (mm_w1.00 18 of 20, mm_w0.75_c6_f0.10 12 of 20 at each target); OSCA 10% filter and control genes 1 / 1 / 1 (c6_f0.20); FastCAR primary 31 / 30 / 29 (grid), 46 / 44 / 37 (mm); FastCAR secondary 24 / 24 / 24 (grid), 38 / 38 / 37 (mm); SoupX automatic mm 40 / 40 / 39 (mm_w0.00 12, mm_w0.75_c6_f0.10 9-8, mm_w1.00 19); DecontX mm 25 / 24 / 23 (mm_w0.00 17, mm_w1.00 7-5); OSCA subtraction mm 1 / 0 / 0; FastCAR recommended mm 3 of 64; all other methods 0. Pooled recovery (all 4 types attain) not attained, 0.01 / 0.05 / 0.10: phase4 15 / 13 / 13 of 265; fastcar 35 / 32 / 31 of 130; datacl 13 / 11 / 11 of 154; eq 0 of 95; mm plan 79 / 73 / 65 of 416, mm truth 67 / 63 / 56 of 273.

**No paired value vs None** (None's pooled recovery not attained in any seed): c6_f0.20 in every grid set (phase4, fastcar, datacl); mm_w0.75_c6_f0.10 and mm_w1.00_c6_f0.10 (both class sets). Also none for FastCAR primary at c6_f0.10 (None attains in seeds 1, 3; FastCAR primary in seed 2, and 5 at 0.10), SoupX automatic and DecontX at mm_w0.00_c6_f0.10 (0 of 5 seeds attain), FastCAR recommended at eq_c6_f0.05 (failed) and c6_f0.10. At c6_f0.10 n = 2 (None attains in seeds 1, 3 only).

**Main table** (primary; method minus None, pooled recovery, seed mean (n); None row = its absolute pooled recovery). Selected rows at FDP target 0.05, class A / class C; the full table (all three targets, all sets, ranges, f0 rows and c = 1) is in results/04b_matched/diff_vs_none.csv (generated by `analysis/04b_matched_error.R`, `MODE=analyse`).

| Set | Scenario | Method | A 0.05 | C 0.05 |
|---|---|---|---|---|
| phase4 | c6_f0.02 | None (absolute) | 0.587 (5) | 0.510 (5) |
| phase4 | c6_f0.02 | OSCA 10% filter | +0.162 (5) | -0.446 (5) |
| phase4 | c6_f0.02 | OSCA control genes | -0.142 (5) | -0.504 (5) |
| phase4 | c6_f0.02 | OSCA subtraction | +0.224 (5) | +0.013 (5) |
| phase4 | c6_f0.02 | SoupX automatic | +0.258 (5) | +0.261 (5) |
| phase4 | c6_f0.02 | SoupX marker-guided | +0.212 (5) | +0.031 (5) |
| phase4 | c6_f0.02 | DecontX | +0.257 (5) | +0.049 (5) |
| phase4 | c6_f0.05 | None (absolute) | 0.151 (5) | 0.100 (5) |
| phase4 | c6_f0.05 | OSCA 10% filter | +0.474 (5) | -0.097 (5) |
| phase4 | c6_f0.05 | OSCA control genes | +0.224 (5) | -0.099 (5) |
| phase4 | c6_f0.05 | OSCA subtraction | +0.676 (5) | +0.449 (5) |
| phase4 | c6_f0.05 | SoupX automatic | +0.692 (5) | +0.671 (5) |
| phase4 | c6_f0.05 | SoupX marker-guided | +0.664 (5) | +0.460 (5) |
| phase4 | c6_f0.05 | DecontX | +0.692 (5) | +0.444 (5) |
| phase4 | c6_f0.10 | None (absolute) | 0.015 (2) | 0.036 (2) |
| phase4 | c6_f0.10 | OSCA subtraction | +0.781 (2) | +0.471 (2) |
| phase4 | c6_f0.10 | SoupX automatic | +0.796 (2) | +0.689 (2) |
| phase4 | c6_f0.10 | DecontX | +0.814 (2) | +0.471 (2) |
| fastcar | c6_f0.02 | FastCAR primary | +0.072 (5) | -0.024 (5) |
| fastcar | c6_f0.02 | FastCAR secondary | +0.033 (5) | +0.039 (5) |
| fastcar | c6_f0.02 | FastCAR recommended | +0.011 (5) | -0.134 (5) |
| fastcar | c6_f0.05 | FastCAR primary | +0.102 (5) | +0.021 (5) |
| fastcar | c6_f0.05 | FastCAR secondary | -0.004 (5) | -0.003 (5) |
| fastcar | c6_f0.05 | FastCAR recommended | +0.210 (2) | +0.107 (2) |
| datacl | c6_f0.05 | SoupX automatic | +0.684 (5) | +0.673 (5) |
| datacl | c6_f0.05 | SoupX marker-guided | +0.667 (5) | +0.457 (5) |
| datacl | c6_f0.05 | DecontX | +0.684 (5) | +0.490 (5) |
| eq | eq_c6_f0.05 | None (absolute) | 0.828 (5) | 0.739 (5) |
| eq | eq_c6_f0.05 | OSCA 10% filter | -0.449 (5) | -0.739 (5) |
| eq | eq_c6_f0.05 | OSCA control genes | -0.762 (5) | -0.739 (5) |
| eq | eq_c6_f0.05 | OSCA subtraction | -0.022 (5) | -0.206 (5) |
| eq | eq_c6_f0.05 | SoupX automatic | +0.003 (5) | +0.017 (5) |
| eq | eq_c6_f0.05 | SoupX marker-guided | -0.035 (5) | -0.201 (5) |
| eq | eq_c6_f0.05 | DecontX | +0.007 (5) | -0.224 (5) |
| eq | eq_c6_f0.05 | FastCAR primary | -0.041 (5) | -0.247 (5) |
| eq | eq_c6_f0.05 | FastCAR secondary | +0.002 (5) | -0.004 (5) |
| mm truth | mm_w0.00_c6_f0.10 | None (absolute) | 0.157 (5) | 0.191 (5) |
| mm truth | mm_w0.00_c6_f0.10 | OSCA 10% filter | +0.547 (5) | -0.151 (5) |
| mm truth | mm_w0.00_c6_f0.10 | OSCA subtraction | -0.023 (5) | -0.118 (5) |
| mm truth | mm_w0.00_c6_f0.10 | SoupX marker-guided | -0.016 (5) | -0.111 (5) |
| mm truth | mm_w0.25_c6_f0.10 | None (absolute) | 0.083 (5) | 0.075 (5) |
| mm truth | mm_w0.25_c6_f0.10 | OSCA subtraction | +0.535 (5) | +0.344 (5) |
| mm truth | mm_w0.25_c6_f0.10 | SoupX automatic | +0.658 (5) | +0.339 (5) |
| mm truth | mm_w0.25_c6_f0.10 | SoupX marker-guided | +0.577 (5) | +0.389 (5) |
| mm truth | mm_w0.25_c6_f0.10 | DecontX | +0.592 (4) | +0.293 (4) |
| mm truth | mm_w0.25_c6_f0.05 | None (absolute) | 0.317 (5) | 0.222 (5) |
| mm truth | mm_w0.25_c6_f0.05 | SoupX automatic | +0.508 (5) | +0.468 (5) |
| mm truth | mm_w0.25_c6_f0.05 | DecontX | +0.509 (5) | +0.253 (5) |
| mm truth | mm_w0.75_c6_f0.05 | None (absolute) | 0.075 (4) | 0.065 (4) |
| mm truth | mm_w0.75_c6_f0.05 | OSCA subtraction | +0.661 (4) | +0.509 (4) |
| mm truth | mm_w0.75_c6_f0.05 | SoupX automatic | +0.514 (4) | +0.418 (4) |
| mm truth | mm_w0.75_c6_f0.05 | SoupX marker-guided | +0.654 (4) | +0.515 (4) |
| mm truth | mm_w0.75_c6_f0.05 | DecontX | +0.762 (4) | +0.583 (4) |

The fastcar and datacl sets share the phase4 None rows.

**Robust** (without seed 4 x mm_w0.25_c6_f0.10): 54 rows of diff_vs_none.csv differ from primary, all at mm_w0.25_c6_f0.10 (n drops by 1); every other row identical. E.g. plan classes at FDP 0.05, class A / C: SoupX automatic +0.626 / +0.316 (4) vs +0.648 / +0.343 (5); DecontX +0.518 / +0.281 (3) vs +0.581 / +0.327 (4); SoupX marker-guided +0.536 / +0.386 (4) vs +0.570 / +0.414 (5).

Recorded as computed; no interpretation. All Phase 4b computation is now done; next is step 9 (Phase 4 report addendum).

### Decision: Phase 5 revised after Phase 4b (new question; order of work)

**Decision (author).** Phase 5 is revised. New question: a "can the correction be trusted?" diagnostic. It should detect soup-composition mismatch (empty-droplet soup not representing what entered cells) and between-sample soup differences, first at the sample / comparison level and second at the gene level. This replaces the original question (a gene-level score compared with the OSCA filters).

**Rationale (author).** 4b showed that corrections work when the soup matches (S2, D1, E) and fail under mismatch (M2) and under between-sample soup differences (E1 + common-profile control).

**Kept from the earlier Phase 5 plan:** fresh held-out data, including a mismatch family not seen in 4b; freeze-first design; real-data features only; a numeric go / no-go; Tier 2 before any generality claims.

**Order:** step 9 (Phase 4 report addendum) first, then the Phase 5 design draft, which must be agreed before any code.

### Phase 4 review follow-ups (8 items; read-only, post hoc, descriptive; report not edited)

Image ambient-r:0.4. New check scripts: analysis/checks/04zl_soupx_prior_check.R, 04zm_dilution_tmm_check.R, 04zn_review_tables.py, 04zo_var_z_maxsim.R (outputs under results/checks/<name>/). No stored result changed.

**1. Count-check unit count** (report 5.7 "261 runs" vs 04q "251 / 251"). Both are right about different things. 251 = the primary grid's method units (group B samples at every f, plus all 11 samples at f0; group A at f > 0 reuses its f0 result). 261 = the rows of results/04_grid/summary/count_check.csv, which 04_grid_summary.R builds from every per-sample CSV under results/04_methods/seed<k>/<scenario>/ (63 / 53 / 46 / 46 / 53 per seed). The 10 extra rows are seed 1's group A samples (16, 25, 29, 35, 36) at c1_f0.10 and c6_f0.10, stored by the seed-1 small first pass (2026-10-04) and never used in scoring (group A reuses f0; this log, 2026-10-14). Within the 261 rows, SoupX automatic has no value in 3 (sample 28, c1_f0.10, seeds 1, 2, 5: tool failure). Over the 251 scored units: SoupX automatic checked in 248, DecontX in 251; 0 values above input in every row either way.

**2. SoupX automatic prior sensitivity** (04zl; autoEstCont rerun with the same soup profile route and clusters, no adjustCounts; 26 / 26 runs exit 0, peak <= 5.37 GiB; the default prior reproduces the stored rho in every run, else the script stops). SoupX 1.6.2: per-estimate posterior Gamma(k + obs, theta / (1 + theta exp)) with k, theta from priorRho 0.05 and priorRhoStdDev; as the sd grows, k -> 1 and theta -> Inf (flat prior); rho = argmax of the mean posterior on [0.01, 0.8] (contaminationRange). Runs: sd 0.10 (default), 0.30, 1, 10, plus the exact flat limit from the same fit table, on [0.01, 0.8] and unrestricted on [0, 1].

| Data | default rho (sd 0.10) | sd 1 / sd 10 / flat on [0.01, 0.8] | flat on [0, 1] |
|---|---|---|---|
| Tal1 1 (KO) | 0.049 | 0.049 | **0.004** |
| Tal1 2 (KO) | 0.047 | 0.047 | **0.005** |
| Tal1 3 (WT) | 0.036 | 0.036 | 0.036 |
| Tal1 4 (WT) | 0.037 | 0.037 | 0.037 |
| Phase 4 f0 seed 1, 11 samples | 0.016-0.076 | same within 0.003 (36: 0.019 -> 0.016; 28, 29, 37: -0.001) | same as flat on [0.01, 0.8] |
| null_f0 (base), 11 samples | 0.016-0.076 | same within 0.003 | same |

FWHM narrows slightly with a flat prior (e.g. Tal1 1 [0.010, 0.081] -> [0.010, 0.078]). Within contaminationRange the estimate does not move with the prior on any sample. Tal1 samples 1 and 2 (KO): with a flat prior the posterior maximum over [0, 1] is at 0.004 / 0.005, below the 0.01 floor of contaminationRange; the reported 0.049 / 0.047 is the maximum inside the range (a second mode). The Hb-guided rho of the same samples was 0.0050 / 0.0050 (Phase 3). Recorded without interpretation; the relative height of the two modes was not computed here.

**3. Dilution after TMM** (04zm; seed 1, c6_f0.20 vs f0, None; the four tested types; de_pseudobulk() reproduces the stored call counts, else stop). TMM factors computed with the steps de_pseudobulk() uses. Realised pseudo-bulk added fraction in group B 0.188-0.206 (type means). TMM shift, group B minus group A of dlog2(nf) (c6_f0.20 - f0): -0.027 to -0.033 log2, i.e. TMM raises group B's normalised expression by about 0.03 log2. Medians over non-planted null genes with r < 1 tested in both fits (n 6,459-7,018 per type):

| r band | expected, unnormalised (f 0.20) | expected after TMM | observed logFC c6_f0.20 | observed c6_f0.20 - f0 |
|---|---|---|---|---|
| [0, 0.1) (n 47-204; median r 0.06-0.08) | -0.294 to -0.300 | -0.250 to -0.279 | -0.297 to -0.336 | -0.252 to -0.280 |
| [0.1, 0.5) | -0.196 to -0.202 | -0.155 to -0.174 | -0.174 to -0.196 | -0.158 to -0.176 |
| [0.5, 1) | -0.065 to -0.071 | -0.034 to -0.040 | -0.041 to -0.051 | -0.037 to -0.044 |
| all r < 1 | -0.085 to -0.102 | -0.056 to -0.069 | -0.066 to -0.079 | -0.059 to -0.074 |

At r = 0 the formula gives -0.32 (the report's figure); TMM removes about 0.03 of it. Observed shifts (c6 - f0) agree with the TMM-adjusted expectation within 0.007 in every type and band. Calls among these genes at c6_f0.20: down 53 / 21 / 72 / 28, up 6 / 2 / 2 / 1 (PM / SE / Mes / PhM). Per-sample factors in norm_factors.csv.

**4. FastCAR primary at c = 1** (04zn; from results/04b_de/statements/seed_values.csv; mean [min, max] (n 5)):

| Scenario | B excess (no Hb): FastCAR / None | C recovery: FastCAR / None | C log2FC bias: FastCAR / None |
|---|---|---|---|
| f0 | 0 / 0 | 0.656 [0.607, 0.707] / 0.774 | -0.016 / +0.002 |
| c1_f0.02 | 6.0 [0, 14] / 43.4 | 0.343 [0.229, 0.557] / 0.743 | +0.020 [-0.018, +0.059] / +0.158 |
| c1_f0.05 | 23.4 [14, 32] / 157.2 | 0.206 [0.150, 0.307] / 0.694 | -0.524 [-0.887, -0.231] / +0.332 |
| c1_f0.10 | 95.2 [70, 146] / 312.0 | 0.180 [0.057, 0.407] / 0.607 | -0.895 [-1.108, -0.615] / +0.583 |

At c = 6 (8.3 F1-F3) the same variant had B excess 23.4-239.6, C recovery 0.579-0.256 and C bias +0.12 to +0.59 (positive at every f); at c = 1 its bias is negative from f 0.05.

**5. c1_f0.10 on the common seeds 3 and 4** (04zn; every method ran in both; mean of the two seeds; per-seed values and ranges in results/checks/04zn_review_tables/summary.md):

| Method | B excess (no Hb) | A recovery | C recovery | C bias | mean FDP |
|---|---|---|---|---|---|
| None | 299.0 | 0.816 | 0.600 | +0.566 | 0.500 |
| OSCA 10% filter | 0 | 0.528 | 0.000 | – | 0.064 |
| OSCA control genes | 0 | 0.491 | 0.000 | – | 0.059 |
| OSCA subtraction | 1.5 | 0.799 | 0.657 | +0.082 | 0.031 |
| SoupX automatic | 6.0 | 0.800 | 0.693 | -0.090 | 0.039 |
| SoupX marker-guided | 2.0 | 0.795 | 0.686 | +0.057 | 0.030 |
| DecontX | 4.5 | 0.801 | 0.600 | +0.149 | 0.048 |
| FastCAR primary | 127.5 | 0.693 | 0.307 | -0.862 | 0.755 |
| FastCAR secondary | 287.0 | 0.816 | 0.593 | +0.559 | 0.488 |
| FastCAR recommended | failed in both seeds | | | | |
| Data clusters: SoupX automatic / marker-guided / DecontX | 9.0 / 2.5 / 8.0 | 0.790 / 0.794 / 0.794 | 0.704 / 0.671 / 0.564 | +0.066 / +0.175 / +0.365 | 0.044 / 0.031 / 0.066 |

None over all 5 seeds: C recovery 0.607; DecontX over 5 seeds 0.573 (seeds 3-4: 0.600).

**6. OSCA subtraction as implemented** (04_method_helpers.R osca_subtract(), called in 04_methods_de.R on the None pseudo-bulks; source of DropletUtils 1.32.0 read in the image). Per tested type and sample j: ambient a_j = ambient_empty_split() = raw row sums over that sample's droplets with total <= 100 UMIs (cells and non-cell droplets; equivalent to ambientProfileEmpty(good.turing = FALSE, round = FALSE), check 04l); y_j = the sample's pseudo-bulk of clean cells of the type (method None). controlAmbience(y, a, features = Hb, mode = "profile") is ambientContribNegative(): with the 8 ^Hb[ab]- genes given as one feature set, scaling_j = sum_Hb y_j / sum_Hb a_j (ratio of summed Hb counts; with one set no min / second-max step applies), and the scaled ambient is a_j x scaling_j (raw counts, not a normalised profile). Then out = round(y - scaled), negatives set to 0, tested with the shared DE. So the estimate assumes every Hb count in the type's pseudo-bulk is ambient (the control-gene estimate), per sample and type, applied to all genes.

**7. Phase 4 exception 1, P(max |var_z| >= 4.28 over the 196 variance tests)** (04zo; the actual 04k statistic re-drawn for all 196 rows, (n, mu) from the stored rows: n 4,011-7,569, mu 256-5,313; 40,000 replicates, 4 chunks, RNG seeds 20261022-20261025; exceedance = unrounded >= 4.275):
- two-sided: simulated **0.0039** (157 / 40,000; 95% CI 0.0033-0.0046); normal approximation 0.0037; per-row chi-square approximation 0.0041;
- upper tail only: simulated 0.0027 (CI 0.0022-0.0032); normal 0.0019; chi-square 0.0030;
- simulated max |var_z| median 2.92, 95th / 99th percentiles 3.66 / 4.05;
- the sum(var_z^2) rule: simulated P(>= 218.5) 0.126 (chi-square 0.130).

The earlier figure (2026-10-05: P = 0.0003 for the single row) was per test, not over 196.

**8. Decision 33 relabelled** (numbered decisions, above): the var_z chi-square rule was written on 2026-10-05 in the entry that handled exception 1, after that exception was seen and before seeds 4-5 were checked (this log, 2026-10-05, "Seed 3 ... Pre-specified rule (before seeds 4-5 are checked)"). Decision 33 now says so. The phrase "Pre-specified var_z chi-square" remained in the published Phase 4 report; not changed at this point.

### Phase 4 review follow-ups, part 2 (Tal1 posterior peaks; project-summary wording)

**1. Tal1 SoupX automatic posterior over rho in [0, 1]** (read-only, post hoc; analysis/checks/04zp_tal1_posterior_peaks.R, image ambient-r:0.4; same soup route, clusters and settings as 04zl; 4 / 4 samples exit 0, peak <= 3.96 GiB; the default autoEstCont rho equals the stored Phase 3 value and the recomputed default-prior curve equals SoupX's own fit$posterior, else stop). Flat prior = mean over the marker-cluster estimates of Gamma(1 + obs, 1 / exp) on rho = 0, 0.001, ..., 1; mass by trapezoid, normalised over [0, 1]. Outputs results/checks/04zp_tal1_posterior/ (summary.txt, sample<s>_{peaks, mass, posterior}.csv, sample<s>_posterior.png).

| Sample | Peak below 0.01 (rho, height) | In-range peak (rho, height) | Ratio below / in-range | Higher peak | Mass below 0.01 / at or above |
|---|---|---|---|---|---|
| 1 (KO) | 0.004, 13.29 | 0.049, 7.31 | 1.82 | **below 0.01** (global maximum) | 0.105 / 0.895 |
| 2 (KO) | 0.005, 9.95 | 0.047, 7.17 | 1.39 | **below 0.01** (global maximum) | 0.086 / 0.914 |
| 3 (WT) | none | 0.036, 11.08 | – | in-range | 0.022 / 0.978 |
| 4 (WT) | 0.000, 1.81 (end point) | 0.037, 10.20 | 0.18 | in-range | 0.024 / 0.976 |

Other local peaks (minor): sample 3 at 0.711 (height 0.13); sample 4 at 0.274 (0.60) and 0.594 (0.22). With the **default prior** the same holds: the global maximum is at 0.004 / 0.005 in samples 1 / 2 (heights 13.27 / 10.11 vs 7.95 / 7.91 at 0.049 / 0.047; ratios 1.67 / 1.28), and in-range in samples 3 / 4. So for the KO samples it is SoupX's contaminationRange floor (0.01), not the prior, that excludes the higher peak; the reported 0.049 / 0.047 is the lower of two peaks, while most of the posterior mass (0.89 / 0.91) lies above 0.01. The low peak sits at the KO samples' Hb-guided rho (0.0050 / 0.0050, Phase 3). Recorded without interpretation.

**2. Project-summary wording** (author): "Pre-specified var_z chi-square" in the Phase 4 key-results section and the label of decision 33 now read "var_z chi-square rule, set on 2026-10-05 after exception 1 was seen and before seeds 4-5 were checked"; no other "pre-specified" label refers to that rule. Added to the Phase 4 notes: exception 1 P = 0.004 (simulated); SoupX's prior does not drive its estimates (flat prior moves them <= 0.003 within 0.01-0.8); TMM shifts the dilution by ~0.03 log2 only; FastCAR primary at c = 1 over-corrects (class C bias -0.52 / -0.90 at f 0.05 / 0.10).

## 2026-10-23

### Phase 5 design draft (DRAFT - not agreed) and feasibility checks 05a

**Draft.** docs/phase5_design.md written from the author's Phase 5 design (decision 43; content agreed by the author, write-up not yet reviewed), marked "DRAFT - not agreed", in the style of docs/phase4b_design.md. No development code, no test data. Ten open items (section 9) need a decision before the freeze. Step 9 (Phase 4 report addendum) is not logged here as done; it was drafted separately.

**Feasibility checks** (read-only or small; image ambient-r:0.4; outputs results/checks/05a_*/; reported, not developed):

1. *Inputs* (05a_inputs_check.R). Stored per unit: methods rds (pb per atlas tested type for none / SoupX auto / SoupX Hb / DecontX, ambient_osca, soupx rho / FWHM, soup_range counts) for primary grid, eq, eqcp, null_f0, mm; data-cluster rds (same + cluster labels) for the primary grid only (251 units); scenario files (cells + non-cell droplets). Not stored: SoupX fit tables (S1 needs autoEstCont re-run, ~10 s), corrected counts per data cluster (S2 needs the corrections re-run, ~160-175 s per unit), data clusters for eq / eqcp / mm (~10 s per unit), empty-droplet peak / depth on contaminated data (one pass over the non-cell droplets). Development S2 failures (seed_values.csv, f > 0, atlas clusters, mm set): SoupX auto 20 / 40, DecontX 11 / 40, OSCA subtraction 9 / 40, SoupX Hb 8 / 35, OSCA filters 0 / 80.
2. *S1 prototype* (05a_s1_posterior_check.R; seed 1 f0, samples 29 and 37 (the 04t pair), stored 4b data clusters). autoEstCont rho = stored data-cluster rho (0.033 / 0.021); recomputed default-prior posterior identical to fit$posterior and its in-range argmax = rho exactly; the flat-prior in-range argmax also equal here (04zl found differences up to 0.003 with atlas clusters on other samples: design OPEN 1). Three data-derived absent-gene sets (prototype rule: quickMarkers on data clusters, tfidf > 1, soup >= 0.9 quantile, no Hb, top 5 per cluster, 3 clusters with most markers) and Hb ran: 3-5 genes per set, 5-24 clusters passing. Runtime 30.2 / 22.9 s per sample (load + soup 5.5 / 4.3, autoEstCont 12.1 / 8.9, sets 10.4 / 8.2); peak 3.01 / 1.96 GiB. Whether S1 separates anything was not looked at.
3. *Test set* (05a_test_set_check.R; profiles only, no counts; 33 s, 1.2 GiB). Splits: permutation positions 1-10 used (seeds 1-5; null splits 6-10); 26 unused; proposed seeds 6-10 = positions 11-15 (split indices 26, 30, 19, 1, 34). tau_j (JSD at 4b w_cell 0.25) 0.0038-0.0068 bits per sample. 4b mismatch: w 0.10 / 0.90 >= tau_j in 11 / 11; 0.40 / 0.60 in 0 / 11; 0.75 in 2 / 11 (so most 4b mm_w0.75 units are "between"). Family (a): ExE endoderm proposed (in all 11 samples, >= 39 cells; 11.3% of profile in genes >= 10x the rest; Ttr Rbp4 Apoa1 Apoe Apom; erythroid profile reproduced exactly by the same pooling code); rule A1 (X in empties 0.5, cells w_cell) w 0.10 / 0.90 11 / 11 >= tau_j. Family (b) cross-sample: a random different-pool partner gives 51% of pairs >= tau_j at lambda 1 (0% at 0.5); with the farthest-soup different-pool partner, 5 / 11 at lambda 0.75 and 10 / 11 at 1.00 (sample 25 misses).
4. *Test size.* ~194 negative and ~206 positive sample units (4b-type 112, family a 56, family b ~38); Wilson at 0.80: n 206 [0.74, 0.85], n 28 [0.62, 0.91], n 11 [0.51, 0.94]; n >= 24 needed for a lower bound >= 0.60. Units share 11 physical samples (design OPEN 2). Comparison: 4 corrections x 13 scenarios x 5 seeds = 260 units, ~50 S2 failures expected from development rates.
5. *Tal1* (05a_tal1_inputs_check.R): filtered toc + meta (13,520-14,751 cells), Phase 3 SoupX corrected matrices (atlas clusters), contamination fractions, 04zp posteriors (atlas clusters); raw droplets cached (EH2961-EH2964). Needed: data clusters, S1 with data clusters, S3-S5 from raw droplets, SoupX re-run with data clusters for S2 (Phase 3 peak 8.86-9.35 GiB).
6. *Compute / disk* (design section 10): development ~5 h signals (+ ~22 h if S2 kept); Tier 1 ~8 h generation, ~6 h checks, ~22 h methods, ~5 h signals, ~1.5 h DE; ~58 GB, within available disk.

**Design points raised by the checks** (not decided; design section 9): S1 check wording; dependence and the CI; E1-pattern comparison label (S2 undefined without a dirtier group); which corrections are comparison units; family (a) rule A1 vs A2 and marker set; family (b) partner rule and levels; f0 among specificity negatives; fresh eq draw; Tier 1 known-exception cap; whether S2 is worth its re-run cost.

### Phase 5 open items decided (author); design AGREED and frozen

Decisions on docs/phase5_design.md section 9 (author), each with its reason, applied to the design before the freeze:

1. **S1 implementation check:** exact match to SoupX required for the default-prior posterior (curve and in-range maximum); the flat-prior in-range difference (<= 0.003 in 04zl) recorded, not required. Reason: the default-prior recomputation is what tests the code; the flat prior is a deliberate change and may legitimately move the maximum.
2. **CI:** primary = percentile cluster bootstrap over the 11 physical samples (>= 2,000 resamples, seeded); 7(a)'s 0.60 floor applies to its lower bound; naive Wilson reported alongside. Reason: units share the 11 samples across scenarios and seeds (05a), so a unit-level CI overstates precision.
3. **E1 pattern descriptive:** not in go / no-go; comparison truth (fails S2) applies to one-group scenarios only; S3 remains the sample-level signal for between-sample soup differences. Reason: S2 is undefined without a dirtier group.
4. **Judged comparison units:** SoupX automatic, SoupX marker-guided, DecontX (data clusters) and OSCA subtraction; FastCAR and the OSCA filters reported, not judged. Reason: the filters never fail S2 under mismatch; FastCAR fails S2 even when matched (F1).
5. **Family (a):** ExE endoderm, rule as proposed (empties 0.5 s + 0.5 e_X, cells (1 - w) s + w e_X); users of the diagnostic supply Hb markers only (as in development); data-derived marker sets carry S1. Reason: a user would not know which type lysed.
6. **Family (b):** partner = the sample with the most different soup (largest JSD); lambda 0.75 and full swap; units below tau_j excluded; stated in the design as the easiest partner choice. Reason: a random partner gives too few positives (51% at full swap, 05a). Checked 2026-10-23: the farthest partner is the same with or without excluding the sample's own pool (all 11 samples).
7. **f0:** f0 samples are negatives, but 7(a)/(b) specificity uses the contaminated matched negatives only (139 units); both reported. Reason: uncontaminated samples are easy negatives.
8. **Fresh equal-contamination draw** for Tier 1 (new RNG layer). Reason: the 4b eq layer is seed-independent and was used in development.
9. **Fresh known-exception cap of 2** for Tier 1, separate from 4b's.
10. **S2** restricted to SoupX automatic with data clusters; drop rule fixed now: if in development S2 adds < 0.05 sample-level sensitivity at 0.90 specificity over the other signals combined, it is dropped before the model / threshold freeze. Reason: S2 is the only signal needing re-runs; it must earn its cost.

Also decided: per-sample tau_j (0.0038-0.0068 bits) in the truth labels; the family (a) w = 0.50 anchor kept as extra negatives.

**Consequences written into the design (no conflict found):** (i) because the judged tools use data clusters, development needs SoupX automatic, marker-guided and DecontX with data clusters on the 168 mm units (~7.7 h + DE ~0.6 h; stored mm S2 status is atlas-cluster only); (ii) S2 in development = a SoupX automatic re-run with per-cluster output on the primary grid and eq (306 units, ~3.4 h, estimated ~40 s per unit, not timed); in Tier 1 the methods step writes that output, so no extra run; (iii) FastCAR primary is run in Tier 1 to be reported (~8 h); (iv) the section 10 total is now ~41 h of method runs, ~11 h signals, ~8 h generation, ~6.3 h checks, ~4 h DE / analysis, ~58 GB. The bootstrap CI's width is unknown until the test is read; with 11 clusters the 0.60 floor may bind even at a point estimate of 0.80.

**Freeze.** docs/phase5_design.md marked AGREED 2026-10-23 (frozen). Changes from here only by a dated entry with the reason. No development code and no test data exist. Next: Phase 5 order step 2 (development inputs), on the author's go.

### Phase 5 decisions before step 2 (author)

1. **FastCAR primary dropped from Tier 1.** Reason: it is neither a judged comparison unit nor a signal input; saves ~8 h. docs/phase5_design.md section 10 updated (Tier 1 methods ~22 h; total method runs ~33 h) and an "Amendments after the freeze" note added; FastCAR's "reported, not judged" status refers to the development (4b) results.
2. **Bootstrap floor.** During development the cluster-bootstrap CI width on development predictions is reported as information only. The 0.60 floor of criterion 7(a) stays unless the author decides otherwise, by a dated entry, before any Tier 1 data exists, and only if it proves structurally unreachable (not because a score is weak). Reason: with 11 clusters the floor may bind even at a point estimate of 0.80; whether it can be reached at all should be known before the test, without letting a weak score lower the bar.

### Phase 5 step 2 (development inputs): code, checks, first-5 timing; main list launched

**Code** (image ambient-r:0.4; no new package):
- `analysis/05_signal_helpers.R`: S1 posteriors (default-prior recomputation and exact check against SoupX; flat prior; features), candidate data-derived marker sets (every data cluster's top-5 set kept; 05a prototype pick recorded), set x cluster obs / exp table, S2 per-cluster pseudo-bulks, empty-droplet features (S3-S5).
- `analysis/05_signals_sample.R`: one unit per process; clusters = stored 04b_datacl labels, else computed with the 4b D settings and rng_seed(seed, 63, s) (eq units); S1 exact check stops on any mismatch; stored data-cluster rho must match; S2 (S2=1) re-runs SoupX automatic as soupx_auto_sample() and must reproduce the stored data-cluster pseudo-bulk and rho where stored; tool failures recorded, other errors stop.
- `analysis/04_methods_sample.R`: two opt-ins, defaults unchanged: S2_OUT=1 (adds `s2`, per-data-cluster pseudo-bulks of the cells and SoupX automatic's corrected counts) and RECORD_TOOL_FAILURES=1 (data mode records a tool failure as atlas mode does, instead of exiting 1; needed because SoupX marker-guided fails on pool 24 at w_cell 1, step 7). Both need CLUSTERS=data.
- `analysis/checks/05b_step2_checks.R`, `scripts/make_05_step2_steps.sh` (lists in results/05_dev/steps/: 2_checks 10 steps, 2_first5 5, 2_main 649 = 168 mm method units + 474 signal units + 5 DE + identity + summary).

**Checks (all pass):** atlas rerun md5-identical to Phase 4; data-mode rerun without the new options md5-identical to 04b_datacl; S2_OUT=1 RECORD_TOOL_FAILURES=1 rerun: every element except `s2` identical, `s2` clusters = stored, sums consistent, CSV identical except timing; signal script deterministic (two runs identical except timing); signal curves for seed 1 f0 sample 29 equal check 05a (auto default / flat, Hb, prototype sets cl20 / cl14 / cl12). One stop on the way: the regress_s2 check called sum() on a sparse matrix without Matrix attached (check-script bug; the two substantive comparisons had already passed); fixed by attaching Matrix in that mode and resumed from that check (results/05_dev/steps/2_checks_resume.txt).

**First 5 S2 units** (seed 1 f0 samples 16, 33, 34, 35, 24): S1 exact check, stored-rho match and S2 regression TRUE in all 5; flat-prior minus SoupX rho 0 in all 5. Seconds per unit 58-68 (container 63-73); parts: load + soup 4.8-6.9, S1 auto 8.8-11.4, marker sets 10.1-11.6, **S2 33.2-41.4** (estimate was ~40 s); peak anon 3.4-4.3 GiB. Updated estimates: 2a ~7.7 h (168 x ~165 s); 2b S2 units ~6.0 h (306 x ~70 s incl. clustering for eq), mm signal units ~1.6 h (168 x ~35 s); 2c ~0.5 h; total ~16 h (design section 10 had ~8.7 h of development signals + S2 re-runs, now ~7.6 h, plus 2a ~7.7 h + DE).

Main list launched detached (scripts/run_steps.sh, ALLOW_EXIT=137, DONE_FILE resume; logs results/05_dev/logs/2_main).

## 2026-10-24

### Phase 5 step 2 main list STOPPED at c2_chk_de (check-script bug); check-only fix proposed, not applied

**Stop.** results/05_dev/logs/2_main: 642 steps exit 0 (plus 5 first-5 units skipped, outputs present), then c2_chk_de (05b_step2_checks.R MODE=de_identity) exit 1 after 61 s: `Error in match.arg(method) : 'arg' must be of length 1` (`Calls: cmp ... [.data.frame -> do.call -> <Anonymous> -> match.arg`). No comparison was evaluated and no de_identity.txt was written.

**Classification: bug in the check.** The scores.csv files have no `celltype` column, so cmp()'s sort keys are `scenario, method`, and `do.call(order, x[keys])` calls `order(scenario = ..., method = ...)`: the `method` column binds to order()'s own `method` argument. It fails on the first cmp() call (seed 1). (scenario, method) is unique in all 15 input files, so the sort is well defined.

**Proposed fix (check only, not applied):** in analysis/checks/05b_step2_checks.R, `do.call(order, x[keys])` -> `do.call(order, unname(x[keys]))` (same for y). Scratch test (project read-only): the original cmp reproduces the error; the fixed sort is identical to `order(x$scenario, x$method)`; fixed cmp on seeds 1-5 = 10/10 PASS (none / osca_subtract vs 04b mm_truth: 18 rows; soupx_auto / soupx_hb / decontx at f0 / c6_f0.05 / c6_f0.10 vs 04b datacl: 9 rows; 24 common columns each). Negative controls (seed 1), all FAIL as required: B_FP + 1 in one row; one extra digit in mean_FDP; one row dropped; one row duplicated; two rows' scenario labels swapped; calls blanked in one row; empty tables. Positive controls PASS: rows shuffled; an extra column in the new file only. The comparison itself (identical() on all common columns) is unchanged.

**Seen, not a check issue:** soupx_hb has no mm_w1.00_c6_f0.10 row in mm_datacl seeds 1, 3, 4: recorded tool failures on sample 34 ("useToEst must not be all FALSE"); outside de_identity's soupx_hb comparison (f0 / c6 only).

**Completed steps:** all 647 have a non-empty DONE_FILE; 168 method units (CSV in results/04b_datacl, RDS in data/intermediate/04b_datacl) and 474 signal units all present; 5 DE dirs complete. No `.tmp*` files, no `_UNEXPECTED.csv`. Remaining after c2_chk_de: c2_summary only. Next, on the author's OK: apply the fix, rerun c2_chk_de, then c2_summary.

### 05b_step2_checks.R de_identity: unname() in cmp()'s sort (author approved)

Applied the check-only fix proposed above: in cmp() (MODE=de_identity), `do.call(order, x[keys])` -> `do.call(order, unname(x[keys]))`, same for y. The line is **102**, not 104 as written in the previous entry. Nothing else in the check changed. Controls (scratch, project read-only, before applying): fixed sort = `order(x$scenario, x$method)`; the same negative controls all FAIL and positive controls PASS as in the previous entry. The comparison is unchanged. Next: rerun c2_chk_de, then c2_summary.

### c2_chk_de PASS after the fix; summary block added; c2_summary NOT run (stop: 10 signal units without the Hb set, plus two summary-reading bugs)

**c2_chk_de rerun** (results/05_dev/steps/2_main_resume_chk_de.txt; first run's logs kept as c2_chk_de_run1_exit1.log / mem_c2_chk_de_run1_exit1.log): exit 0, 59 s, 10 / 10 PASS (seeds 1-5; 18 / 9 rows; 24 common columns identical).

**Summary block added (author request, descriptive, no PASS / FAIL):** in MODE=summary, SoupX marker-guided failures per scenario x seed, atlas clusters (results/04_methods) vs data clusters (results/04b_datacl), with messages / rho. Dry run (scratch copy, project read-only):
- only mm_w1.00_c6_f0.10 has failures; atlas / data per seed: s1 2 / 1, s2 1 / 0, s3 1 / 1, s4 2 / 1, s5 1 / 0.
- atlas: 7 failures, all "Extremely high contamination estimated (0.54-0.63)", samples 33 (seeds 1, 4, 5), 34 (seeds 1, 3, 4), 35 (seed 2).
- data: 3 failures, all sample 34 (seeds 1, 3, 4), "useToEst must not be all FALSE"; the atlas failures on samples 33 / 35 succeed with data clusters (rho 0.4206-0.4314).

**Why c2_summary was not run.** The dry run found:
1. *rd() rbind error (summary bug).* 3 signal CSVs lack `s_s1_auto`: seed 1 / 2 / 5 c1_f0.10 sample 28, recorded tool failures ("undefined soup profile (no UMIs in 0 < UMIs < 100)", the known Phase 4 sample-28 case). Proposed: rd() fills missing columns with NA only for timing columns (`^s_`) and stops on any other mismatch; scratch controls passed.
2. *"Marker-set errors: 474" (summary bug).* A one-row CSV whose sets_error is "" is read back as logical NA; nzchar(NA) is TRUE. The CSVs hold 464 "" and 10 real errors. Proposed: count `!is.na(sets_error) & nzchar(sets_error)`.
3. *10 signal units without any S1 set table, including Hb (output gap).* seed 1 c6_f0.20 sample 28; seed 2 c6_f0.20 samples 28, 29, 35, 36; seed 3 c6_f0.20 samples 36, 37; seed 4 c6_f0.20 sample 36; seed 5 c6_f0.20 samples 28, 36. sets_error "'names' attribute [1] must be the same length as the vector [0]". Reproduction (seed 1 c6_f0.20 sample 28): quickMarkers gives 180 rows, 164 pass tfidf > 1, **0** pass soup >= 0.9 quantile, so `top` is an empty list and `setNames(top, paste0("cl", names(top)))` fails. 05_signals_sample.R caught this as sets_error and then skipped s1_set_table() for **all** sets, including the user-supplied Hb set (curves auto_default / auto_flat only; no flat_Hb; set_table / set_ref NULL). An error in the project's code, not a tool failure; the design said other errors stop. Not changed.

Also seen (recorded, not required): flat-prior in-range argmax minus SoupX rho is -0.053 at seed 3 mm_w0.25_c6_f0.05 sample 24 (rho 0.100, flat 0.047); all others -0.001 to 0.005. Awaiting the author's decision on item 3 (and approval of 1-2).

### SoupX marker-guided (data clusters) at mm_w1.00_c6_f0.10 vs anchor; S1 Hb "0 usable cells" units (read-only, descriptive)

**soupx_hb_rho, data clusters, mm_w1.00_c6_f0.10 vs anchor** (same seed / sample in c6_f0.10). The tool ran in 25 / 28 units; every ran unit is above its anchor: +0.055 / +0.091 / +0.132 (min / median / max). Samples 33 / 35 (anchor ~0.30): 0.421-0.431, where atlas clusters failed; other samples (anchor 0.096-0.134): 0.162-0.236, close to the atlas values (0.174-0.229). Same direction as 4b prediction 4 (above the anchor at w_cell > 0.5).

**S1 Hb set** (all 474 signal RDS): Hb ok 452; S1 tool failure (sample 28 c1_f0.10) 3; skipped by the sets_error 10; **0 usable cells 9**: mm_w0.75_c6_f0.10 sample 34 (seeds 1, 3, 4), mm_w1.00_c6_f0.10 sample 34 (seeds 1, 3, 4) and sample 33 (seeds 1, 4, 5). Recorded only inside the RDS (s1$set_ref Hb row with cells_passing 0, calc_rho NA); no Hb rows in set_table, no flat_Hb curve, no Hb feature row; the signals CSV has no column for it and the summary did not count it. Hb-ok units: cells_passing min 55, median 3898. The 0-cell set is wider than the method step's failures because S1 uses estimateNonExpressingCells with maximumContamination 0.8 (docs/phase5_design.md) while the methods use SoupX's default 1.0; the same setting explains S1 calc_rho differing from the methods' soupx_hb_rho in some units (e.g. seed 1 sample 17 at w1.00: 0.1549 vs 0.1648). By design, not changed.

### 05b_step2_checks.R summary fixes 1 and 2 (author approved)

**Fix 1, rd():** combines the per-unit CSVs with the union of columns; a missing column is filled with NA only if it is a timing column (`^s_`), any other mismatch stops ("rd: column mismatch in <file>"). Controls (synthetic CSVs): same columns -> ok; s_s1_auto missing -> NA, other rows unchanged; default_curve_identical / seconds missing / extra non-timing column -> stop. On the real signal CSVs: 474 rows; s_s1_auto NA in exactly the 3 units with s1_ok FALSE (sample 28 c1_f0.10, seeds 1, 2, 5).

**Fix 2, marker-set error count:** `sum(!is.na(sets_error) & nzchar(sets_error))`. Controls: c(NA, "", "err", "  ", "NA") -> FALSE FALSE TRUE TRUE TRUE; real CSVs 10 (old count 474).

### Signal script fix: zero data-derived sets is a state; Hb always tabled (author approved); rerun plan

Item 3 classified by the author as a script bug. Code (image ambient-r:0.4):
- `s1_candidate_sets()` (analysis/05_signal_helpers.R): if no quickMarkers gene passes the filters, returns empty sets / prototype / markers and state SETS_NONE = "no data-derived set qualifies" (not an error). Filters and the non-empty path unchanged.
- `05_signals_sample.R`: s1_set_table() is always called with the Hb set (plus the data-derived sets unless s1_candidate_sets() raised an error); `s1$sets_state` is added to the RDS only when a state is set, so unaffected units' RDS are unchanged. CSV schema unchanged (n_candidate_sets 0, sets_error "").
- 05b_step2_checks.R MODE=sets_rerun: 3 unaffected units (seed 1 c6_f0.20 sample 17; seed 1 eq_c6_f0.05 sample 16; seed 1 mm_w1.00_c6_f0.10 sample 34) rerun into results/checks/05b_step2/rerun3 must equal stored except timing; the 10 rerun units are compared with their quarantined outputs.

Plan: move the 10 units' RDS and CSV to data/intermediate/05_dev/quarantine/2026-10-24_sets_error/{rds,csv}/ (not deleted; their 2_main logs stay), then run results/05_dev/steps/2_rerun_sets.txt (10 + 3 units + c2_chk_sets).

### Rerun of the 10 c6_f0.20 signal units PASS (c2_chk_sets); design note; summary additions

**Quarantine:** the 10 units' RDS and CSV moved (md5 verified before / after) to data/intermediate/05_dev/quarantine/2026-10-24_sets_error/{rds,csv}/; 464 units left in place.
**Rerun** (results/05_dev/steps/2_rerun_sets.txt, logs results/05_dev/logs/2_rerun_sets, code 919b010): 13 / 13 units exit 0 (60-97 s, peak anon <= 5.13 GiB), in-script checks passed; **c2_chk_sets 76 / 76 PASS**: 3 unaffected units identical to stored except timing; 10 units: rds identical outside s1 and timing, S1 automatic parts identical, state "no data-derived set qualifies", old curves / features identical, flat_Hb + Hb feature added in all 10, CSV identical except timing and sets_error. Hb in the 10: cells_passing 1421-4192, calc_rho 0.204-0.373, 7-18 clusters.

**Design note** (docs/phase5_design.md, amendments, no rule change): data-derived sets can be absent at the heaviest contamination, recorded as a state, Hb still computed; their scoring is a development choice fixed before the model / threshold freeze; Hb can have 0 usable cells.

**Development requirement (author):** development carries S1 Hb cells_passing (including 0) as an explicit feature value, not as missing. maximumContamination stays 0.8 in S1 (frozen design).

**Summary additions (MODE=summary, descriptive):** data-cluster marker-guided rho at mm_w1.00_c6_f0.10 vs the anchor; S1 Hb 0-usable-cell units per scenario x seed and the sets-state count; a check that Hb is tabled on every unit with a soup profile; flat-prior minus SoupX values beyond 04zl's 0.003 listed, |difference| > 0.01 flagged.

### Phase 5 step 2 complete: c2_summary PASS (results/checks/05b_step2/summary.txt)

c2_summary (results/05_dev/steps/2_main_resume_summary.txt, code f1b9923): exit 0, 30 s; every PASS line passes: 2a 168 / 168 mm units, every mm rds carries s2; 2b 474 / 474 units, S1 exact check on every unit with S1, stored rho matched (416 units), S2 regression (248 units), Hb tabled on every unit with a soup profile (471). Descriptive content:
- marker-guided failures at mm_w1.00_c6_f0.10 as in the dry run (atlas 7, data 3); none in the other mm scenarios;
- data-cluster marker-guided rho vs anchor: ran 25 / 28, above the anchor 25 / 25, +0.055 / +0.091 / +0.132;
- "no data-derived set qualifies": 10 units (c6_f0.20; seeds 1-5: 1, 4, 2, 1, 2); marker-set errors 0;
- S1 Hb 0 usable cells: 9 units; other units cells_passing min 55, median 3880.5; no NA;
- S1 / S2 tool failures 3 each (sample 28 c1_f0.10, seeds 1, 2, 5);
- flat-prior minus SoupX beyond 0.003: 6 units (+0.004 to +0.005 in 5); FLAGGED: seed 3 mm_w0.25_c6_f0.05 sample 24, flat 0.047 vs SoupX 0.100 (-0.053); recorded, not explained;
- timing: mm 26 s, eq 71 s, primary 63 s median; signals 6.8 h total; 2a 7.7 h.

Step 2 (development inputs) is done. Step 3 not started; awaiting the author.

### Phase 5 step 3 rules (author) and checkpoint 3a definitions (before any table is built)

**Rules for all of step 3 (author):**
1. Development data only: Phase 4 / 4b / step-2 outputs, seeds 1-5.
2. Tal1 is not touched in step 3 until the Tier 1 test (criterion (e)).
3. Performance is estimated with leave-one-physical-sample-out cross-validation, never only units.
4. Candidate scores few and simple; every candidate is logged before its performance is read.
5. Special states are explicit feature values, not missing: cells_passing (incl. 0), n_candidate_sets (incl. 0), tool failures.

**Checkpoint 3a scope:** build and report the tables; no performance number, no separation plot, no score.

**Sample units** (474): primary grid 251, eq_c6_f0.05 55, mm 168. eqcp_null has no signal units and is not in the table.

**Truth (design section 2, as frozen).** Exposure = JSD (bits) between the soup composition added to the cells and that added to the empties: mm at w: JSD(q_j(w), q_j(0.5)) with q_j(w) = (1 - w) s_j + w e (05a formula); matched units and f0 have 0. tau_j = JSD(q_j(0.25), q_j(0.5)), so mm_w0.25 units sit exactly at tau_j and are positive. Labels: positive (JSD >= tau_j), negative (JSD = 0), excluded (0 < JSD < tau_j); negative type f0 / contaminated matched (7(a)/(b) specificity uses the latter only). Exposures checked against results/checks/05a_test_set/exposure.csv.

**Comparison units** (4 judged corrections x 13 one-group contaminated scenarios x 5 seeds = 260): soupx_auto, soupx_hb, decontx with data clusters (primary grid: results/04b_de/datacl; mm: results/05_dev/mm_datacl) and osca_subtract (primary grid: results/04_methods; mm: mm_datacl). Excess = class B excess without Hb summed over tested types; **fails S2** iff excess > 10% of None's (same set, scenario, seed) AND > 5. A failed method unit is the state "tool failure" (nothing substituted). Check: None's excess identical between datacl and Phase 4 on the 7 primary-grid scenarios. eq is not a comparison unit. A link table gives each comparison unit's sample units.

**Sample-level features** (real-data-computable only):
- *S1* (flat-prior full-range posteriors), per set auto, Hb, p1 / p2 / p3: peak, n_peaks, peak2_ratio, mass_lt_0.01; marker sets also cells_passing. All sets: n_candidate_sets, n_sets_with_posterior, min / median / max peak. Disagreement: Hb - auto, prototype median - auto, spread. Reference: SoupX capped rhoEst.
- *S2* (SoupX automatic, data clusters): on the clusters S1 found non-expressing for a set: resid_rho = leftover / exp, resid_frac = leftover / obs, resid_jsd; for Hb and the prototype sets pooled; plus removed_frac.
- *S3* per experiment (seed x scenario, the 11 samples an analyst would have): JSD and 1 - cosine of the sample's default-range soup profile to the pooled profile of the other samples, robust z (median / MAD) of the JSD; the same on the peak-window profile.
- *S4* per correction with an estimate: log2(estimate / implied), implied = peak_t / median cell library (04e definition; per unit by analysis/05c_unit_depth.R), and its robust z. Baseline feature (design section 5): tools' capped SoupX automatic rho minus marker-guided rho.
- *S5*: peak window inside the default range (0 / 1), peak_hi, peak_mode, peak_t, soupx_bc, soupx_umis.
- *States* (explicit columns): s1_state, per-set state (ok / zero_cells / no_set / not_computed), sets_state, s2_state, per-method S4 state, s3_state. Every NA in a feature column must be covered by a non-ok state; an NA under an ok state fails the build.

### Phase 5 step 3a: development feature tables built (no score, no performance read)

**Scripts** (image ambient-r:0.4): `analysis/05c_unit_depth.R` (results/05_dev/steps/3a_depth.txt: 5 / 5 exit 0, 470-576 s, peak anon <= 3.16 GiB; results/05_dev/depth/) and `analysis/05c_tables.R` (results/05_dev/steps/3a_tables.txt; outputs results/05_dev/3a/). Tal1 not read.
**Runs of 05c_tables.R:** run 1 stopped in the summary code (aggregate(cbind(n = 1) ~ ...) does not recycle); run 2 failed the NA rule (1,336 unexplained: step-2 bookkeeping columns s1_error / s2_ok / s2_error / s2_regression caught by the prefix; now excluded) and showed 6 units without S3 where 3 were expected: **bug** - `prof[[i]] <- NULL` deletes the list slot, so later soup profiles were attached to the wrong unit; fixed with `prof[i] <- list(NULL)` plus two checks (one slot per unit in order; each profile's total = soupx_umis, NULL exactly where 0); run 3 failed that new check only through vapply's names (unname); **run 4 exit 0, every check PASS**. Logs of runs 1-3 kept (tab_3a_run{1,2,3}_exit1.log); no output of runs 1-3 is used.
**Checks (PASS):** 474 units; mm exposures = 05a exposure.csv (168) and tau_j = 05a (all.equal 1e-12); mm_w0.25 positive; one depth row per unit; data-cluster CSV for every non-eq unit; S3 profile ownership; S1 set_table obs = S2 raw pseudo-bulk; S2 raw total = cell library total; None's class B excess identical in 04b datacl and Phase 4; 260 comparison units; S5 has no NA; 1,153 NA cells, 0 unexplained.

**Sample units** (sample_units.csv, 474 x 95; 61 feature columns + state columns): positive 126; negative contaminated matched 251 (primary 196, eq 55); negative f0 55; excluded 42 (mm_w0.75, JSD 0.0052-0.0065 < tau_j). Per physical sample 23-62 units.
**States:** S1 not computed 3 (sample 28 c1_f0.10); Hb zero_cells 9; none_qualify 10; p2 no_set 23, p3 no_set 61; S2 tool failure 3; S2 Hb no_leftover 8, sets no_leftover 2; S3 soup undefined 3; S4 soupx_hb tool failure 6, soupx_hb / decontx not run on eq 55.
**Comparison units** (comparison_units.csv 260; comparison_samples.csv 2,860 links): S2 fails / holds / tool failure: soupx_auto 25 / 37 / 3, soupx_hb 10 / 49 / 6, decontx 12 / 53 / 0, osca_subtract 10 / 52 / 3. Per method x scenario: counts_comparison.csv. Missingness: missingness.csv, missingness_summary.csv. Stopped for the author's review before 3b.

### Rule (author, before any performance is read): uniform feature availability

No feature whose availability differs by scenario family may enter a score. Data-arising states (cells_passing 0, no qualifying data-derived set, tool failures) are allowed. To make availability uniform, SoupX marker-guided and DecontX with data clusters are run on the 55 eq_c6_f0.05 units and the 3a tables rebuilt; any feature still unavailable in a whole family is reported.

### Uniform availability: data-cluster methods on the 55 eq units; 3a tables rebuilt; S2 failures matched vs mismatch (count only)

**eq runs** (results/05_dev/steps/3_eq_datacl.txt; 04_methods_sample.R CLUSTERS=data S2_OUT=1 RECORD_TOOL_FAILURES=1; logs results/05_dev/logs/3_eq_datacl): 55 / 55 exit 0, 2.6 h, peak anon 5.95 GiB; new files only. Identity checks (analysis/checks/05c_eq_datacl_checks.R, results/checks/05c_eq_datacl/) 55 / 55 PASS: cluster-independent parts identical to the atlas run; data clusters identical to the step-2 signal units; SoupX automatic rhoEst identical to S1; s2 identical. No tool failure (soupx_hb rho 0.059-0.263, decontx 0.079-0.156).

**3a rebuilt** (05c_tables.R now requires a data-cluster CSV for every unit, writes availability_by_family.csv and counts_comparison_split.csv; previous outputs kept in results/05_dev/3a_v1_before_eq/): exit 0, all checks PASS; 878 NA cells, 0 unexplained; every NA arises from a data-arising state; **no feature is unavailable in a whole family**. Versus v1 only the eq rows of s4_soupx_hb_*, s4_decontx_*, b_auto_minus_hb and their states changed; comparison tables byte-identical. Note for 3b: p2 / p3 availability differs between families through the data (no_set), which the rule allows.

**S2 comparison failures, matched one-group (c1 / c6 primary grid) vs mismatch** (count only):

| Method | matched fails / holds / tool failure (35) | mismatch fails / holds / tool failure (30) |
|---|---|---|
| soupx_auto | 4 / 28 / 3 | 21 / 9 / 0 |
| soupx_hb | 1 / 31 / 3 | 9 / 18 / 3 |
| decontx | 1 / 34 / 0 | 11 / 19 / 0 |
| osca_subtract | 1 / 31 / 3 | 9 / 21 / 0 |

**7 of the 57 S2 failures arise without any mismatch**, all at c1_f0.02, all just over the "> 5 genes" floor (e.g. seed 2 soupx_auto 6 vs None 59). A sample-level mismatch signal cannot flag these; they count against criterion (c)'s sensitivity. Stopped for the author's review before 3b.

### Checkpoint 3a accepted (v2); ceiling for criterion (c)

**Development ceiling (author note):** 7 of the 57 development S2 failures arise without any mismatch (all c1_f0.02), so a perfect mismatch detector would reach at most 50 / 57 = **0.877** sensitivity on criterion (c) in development.
**Tier 1:** the judged matched one-group scenarios are c6_f0.05, c6_f0.10 and the family (a) anchor a_w0.50; **c1_f0.02 is not in Tier 1**. In development c6_f0.05 and c6_f0.10 gave 0 S2 failures in 40 comparison units, so no ceiling reduction is expected there; a_w0.50 has no development analogue. Tier 1 also judges the sub-threshold mismatch scenarios mm_w0.40 / mm_w0.60; their development analogue mm_w0.75 had 8 S2 failures in 40 units, so comparison-level failures without a sample-level positive can occur there.

### Checkpoint 3b plan: single-signal baselines and evaluation (logged before anything is computed)

Inputs: results/05_dev/3a/sample_units.csv (v2). Every baseline is a score where higher = more mismatch-like; flag = score > threshold.

**Special states:**
- *Soup undefined* (sample 28 c1_f0.10, seeds 1, 2, 5): not scored by S1-S4 / baseline (ii); counted, nothing substituted. S5 scores it.
- *Hb unusable* (S1 Hb cells_passing 0; marker-guided tool failure): **flagged** (score = +Inf): no cluster passes as Hb-free, the direction of an Hb excess. Disclosed: step 2 already showed where these states occur.
- *No qualifying data-derived set* and prototype sets no_set / zero_cells: fallback per baseline.
- *No leftover* (S2): residual 0.

**Baselines (one feature each):**
1. S1-disagreement: |Hb peak - reference peak|, reference = median peak of available p1-p3, else SoupX automatic's flat-prior peak; two-sided.
2. S1-bimodality: peak2_ratio of SoupX automatic's flat-prior posterior.
3. S2-residual: max(s2_hb_resid_rho, s2_sets_resid_rho), whichever available.
4. S3: s3_z.
5. S4: |s4_soupx_auto_log2ratio|.
6. S5: 1 - s5_peak_inside; binary.
7. Baseline (ii), tools' capped disagreement: |b_auto_minus_hb|; marker-guided tool failure -> +Inf.

**Evaluation (each baseline separately):** positives (126), contaminated matched negatives (251), f0 negatives (55, separately); excluded band not scored. Leave-one-physical-sample-out: threshold t_j on the other 10 samples' contaminated matched negatives = smallest observed negative score with fraction(score <= t) >= 0.90 (+Inf cannot be a threshold; S5: t = 0 only if specificity stays >= 0.90, else nothing flagged). Out-of-fold sensitivity and specificity pooled over 11 folds. Breakdowns per level, w side, physical sample. AUROC on raw scores. CI: percentile cluster bootstrap over the 11 samples, 2,000 resamples, RNG seed 20261024 (thresholds not refitted); Wilson alongside. Comparison level not done in 3b.
*Clarification, same day, before anything was computed:* the Hb-unusable rule applies to baselines 1, 3 and 7 only; the soup-undefined rule applies to baselines 1-5 and 7.

### Checkpoint 3b results: single-signal baselines (sample level, LOSO; as logged)

Script `analysis/05c_single_signals.R` (committed before the run; step list results/05_dev/steps/3b_single.txt), outputs results/05_dev/3b/. All checks PASS. Scored: 126 positives, 248 contaminated matched negatives (S5 251), 55 f0.

| Baseline | Sens (OOF) | boot 95% CI | Wilson | Spec contam | boot CI | Spec f0 | AUROC | w < 0.5 | w > 0.5 |
|---|---|---|---|---|---|---|---|---|---|
| S1 disagreement | 0.119 | 0.054-0.194 | 0.073-0.187 | 0.887 | 0.739-1.000 | 1.000 | 0.536 | 0.000 | 0.357 |
| S1 bimodality | **0.516** | 0.324-0.778 | 0.429-0.601 | 0.879 | 0.773-0.954 | 0.836 | **0.679** | 0.667 | 0.214 |
| S2 residual | 0.175 | 0.123-0.229 | 0.118-0.250 | 0.871 | 0.721-1.000 | 1.000 | 0.544 | 0.000 | 0.524 |
| S3 z | 0.024 | 0.000-0.058 | 0.008-0.068 | 0.895 | 0.801-0.970 | 0.818 | 0.468 | 0.024 | 0.024 |
| S4 abs log2 | 0.032 | 0.000-0.070 | 0.012-0.079 | 0.887 | 0.824-0.948 | 1.000 | 0.381 | 0.048 | 0.000 |
| S5 outside | 0.000 | 0-0 | 0.000-0.030 | 1.000 | 1-1 | 1.000 | 0.492 | 0 | 0 |
| (ii) tools' auto - Hb | 0.238 | 0.183-0.308 | 0.172-0.320 | 0.875 | 0.732-1.000 | 1.000 | 0.593 | 0.048 | 0.619 |

Per level: S1 bimodality w0.00 1.000, w0.25 0.536 / 0.464 (f 0.10 / 0.05), w0.75 0.000, w1.00 0.321; baseline (ii) w1.00 0.929, w0.00 0.143; S2 residual w1.00 0.786; S1 disagreement w1.00 0.536. No baseline flags the w0.75 positives (samples 36 / 37) except S3 at f 0.05 (0.143). Detail: by_level.csv, by_side.csv, by_sample.csv, thresholds.csv, oof.csv.
Observations (descriptive, no tuning):
- Out-of-fold contaminated specificity is 0.871-0.895, below the 0.90 set in training; pool 24 (samples 33, 34, 35) drives it for the Hb-based baselines (held-out specificity 0.35-0.62 on samples 33 / 34).
- The two sides are covered by different signals: bimodality on w < 0.5, the Hb-based ones on w > 0.5.
- **S4 is uninformative in this simulator by construction:** the depth-implied rho is 0.7e-3 to 2.3e-3 in every contaminated scenario while SoupX rho is 0.05-0.23; the ratio tracks f, not mismatch. Not changed; for the author.
- **S5 flags nothing:** the peak window lies outside the default range in 60 / 251 contaminated matched negatives and 25 / 55 f0.
- f0 specificity is lower for S1 bimodality (0.836) and S3 (0.818).

Best single-signal baseline: S1 bimodality (0.516; bootstrap 0.324-0.778), the reference for criterion (d). No combined score built. Stopped for the author's review.

### Checkpoint 3b accepted; 3c decisions (author) and implementation details, logged before computing 3c

**Author decisions:**
1. **S4 and S5 dropped.** S4 measures a near-constant tool / depth ratio (tools run 7-18x above the c = 1 depth-implied rho also in Phase 4), not mismatch; S5 flags nothing at 0.90 specificity. S3 is kept only if it passes its drop rule in 3d.
2. **No sample- or pool-specific features or exclusions** (nothing targeting pool 24).
3. **Early-stop rule:** if the best 3c candidate's out-of-fold sample-level sensitivity at the 0.90-specificity threshold is < 0.70, Phase 5 stops before Tier 1 generation and is reported as "did not reach the bar in development"; otherwise proceed to 3d / 3e.
4. **Candidates (no others):** C1 = S1 bimodality OR baseline (ii); C2 = S1 bimodality OR S2 residual; C3 = S1 bimodality OR (ii) OR S2; C4 = L2 logistic on S1 bimodality, (ii), S2, S1 disagreement, S3 plus state indicators (Hb cells_passing 0, no qualifying data-derived set), lambda by inner CV, threshold for 0.90 specificity.
5. **Comparison rule:** a one-group comparison is flagged if any group B sample in it is flagged.

**Implementation details (fixed before any 3c number):**
- Arms use the 3b scores unchanged.
- OR thresholds chosen jointly per training fold: per arm t(q), q = 0.900, 0.9025, ..., 1.000 (41 levels), plus "arm off"; among combinations with training OR specificity >= 0.90, highest training sensitivity; ties -> higher specificity, then lowest q's in arm order.
- C4: features standardised on the training fold; +Inf set to the training median and carried by the indicator; ridge logistic (base R IRLS, intercept unpenalised) on positives vs contaminated matched negatives; lambda from 10^(-4, -3.5, ..., 2) by inner leave-one-sample-out (mean log-loss); threshold by the 3b rule. AUROC for C4 only.
- Evaluation as 3b (LOSO, breakdowns, bootstrap 2,000, seed 20261024, Wilson).
- Comparison level: every group B unit gets its out-of-fold flag, including excluded-band units; a not-scored unit contributes no flag; tool-failure comparison units not judged. Ceiling context 0.877.
- Best candidate = highest out-of-fold sample-level sensitivity; ties -> higher contaminated specificity.

### Checkpoint 3c results: candidates C1-C4; early-stop rule TRIGGERED

Script `analysis/05c_candidates.R` (committed before the run; step list results/05_dev/steps/3c_candidates.txt), outputs results/05_dev/3c/. Checks PASS. Implementation exactly as logged.

**Sample level** (out-of-fold; 126 positives, 248 contaminated matched negatives, 55 f0):

| Candidate | Sens | boot 95% CI | Wilson | Spec contam | boot CI | Spec f0 | AUROC | w < 0.5 | w > 0.5 |
|---|---|---|---|---|---|---|---|---|---|
| C1 bimodality OR (ii) | **0.659** | 0.477-0.892 | 0.572-0.736 | 0.923 | 0.857-0.973 | 0.873 | - | 0.655 | 0.667 |
| C2 bimodality OR S2 | 0.595 | 0.394-0.850 | 0.508-0.677 | 0.863 | 0.733-0.968 | 0.909 | - | 0.655 | 0.476 |
| C3 bimodality OR (ii) OR S2 | 0.659 | 0.477-0.892 | 0.572-0.736 | 0.907 | 0.808-0.973 | 0.873 | - | 0.655 | 0.667 |
| C4 ridge logistic | 0.579 | 0.397-0.817 | 0.492-0.662 | 0.871 | 0.740-0.983 | 0.909 | 0.821 | 0.643 | 0.452 |

Per level (C1): w0.00 1.000, w0.25 0.500 / 0.464, w0.75 0.000 (the 14 positives of samples 36 / 37), w1.00 1.000. No candidate flags any w0.75 positive. Per held-out sample (C1): sensitivity 1.000 for 16, 17, 24, 25, 28; 0.75 for 29; 0.50 for 33, 34, 35; 0.33 for 36, 37; contaminated specificity 0.69-1.00 (lowest 34: 0.692). C3 chose the same thresholds as C1 and adds the S2 arm: same sensitivity, lower specificity. C4: lambda 0.003-0.032.

**Comparison level** (57 S2 failures, 191 holds):

| Candidate | failures flagged | false alarms on holds |
|---|---|---|
| C1 | 53 / 57 (0.930) | 108 / 191 (0.565) |
| C2 | 53 / 57 (0.930) | 132 / 191 (0.691) |
| C3 | 53 / 57 (0.930) | 112 / 191 (0.586) |
| C4 | 54 / 57 (0.947) | 139 / 191 (0.728) |

Per method (C1): soupx_auto 22 / 25 failures, 19 / 37 false alarms; soupx_hb 10 / 10, 28 / 49; decontx 11 / 12, 30 / 53; osca_subtract 10 / 10, 31 / 52. Explanation as first written: matched comparisons are flagged whenever any of their 5-6 group B samples is a sample-level false positive [Later: corrected in the next entry (2026-10-24).] Criterion (c) allows <= 20% false alarms.

**Best candidate: C1**, out-of-fold sensitivity **0.659** (bootstrap 0.477-0.892), contaminated specificity 0.923. **Early-stop rule (< 0.70): TRIGGERED.** Phase 5 stops before Tier 1 generation. No Tier 1 data, no 3d / 3e. Stopped for the author's review.

### Phase 5 STOPPED in development (early-stop rule; author)

**Decision (author):** Phase 5 is closed. The early-stop rule fixed before 3c (this log, 2026-10-24, "3c decisions", item 3) triggered: best candidate **C1** (S1 bimodality OR tools' capped auto - Hb disagreement) **0.659** (cluster bootstrap 0.477-0.892; Wilson 0.572-0.736) at contaminated matched specificity 0.923 (f0 0.873); C3 0.659, C2 0.595, C4 0.579 (AUROC 0.821). Comparison level (C1): 53 / 57 S2 failures flagged, false alarms on 108 / 191 S2 holds (0.565; criterion (c) allows <= 0.20). Reported as **"did not reach the bar in development"**.
**No Tier 1 data was generated:** no seed 6-10 directory exists under data/ or results/, and no Tier 1 scenario row (mm_w0.10 / 0.90 / 0.40 / 0.60, a_*, b_*) or new RNG layer was added to SIM. No rescue attempt: nothing was changed after the 3c numbers were read. Tal1 was never touched in step 3. Status set in docs/phase5_design.md. Report pack: results/05_report/phase5_pack.md (not tracked).
*Correction to the 3c entry's comparison-level explanation:* of C1's 108 false alarms, 67 are mismatch comparisons where the correction held S2 (all flagged: their group B samples are genuine positives, so a sample-level mismatch detector cannot separate harmful from harmless mismatch) and 41 are matched holds (41 / 124 = 0.33, the any-of-5-6 mechanism at ~8% per sample). Failures flagged: mismatch 50 / 50, matched 3 / 7.

### Decision: Phase 6 revised after Phase 5 stopped (author)

- **6.1 Second base dataset (Tier 2), main work, first.** Goal: test whether the Phase 4 / 4b findings generalise. Criteria: >= 8 samples from one condition; raw unfiltered droplet matrices including empty droplets; several well-populated cell types in every sample; a lysable population with distinctive markers; ideally another tissue or species. Steps: (1) candidate search; (2) feasibility checks like 04a-04i; (3) design frozen before any run: the core Phase 4 grid plus the key 4b tests, same scoring and statement rules, statements pre-specified to test whether S1-S3, M1a, M2, D1 and the FastCAR result replicate; (4) runs, scoring, short report.
- **6.2 Real data (dengue PBMC, E-MTAB-9467), optional:** re-process for empty droplets (simpleaf / kallisto|bustools), apply the corrections, robustness check (report genes whose call depends on the method). No ground truth.
- **6.3 Repository clean-up** replaces the Nextflow / CI pipeline: README with how to rerun, license, Zenodo DOI; Nextflow / CI only if needed later.
- **Dropped:** applying the Phase 5 diagnostic to real data.

**Phase 5 lesson (author):** 67 of C1's 108 comparison-level false alarms were harmless mismatch (mismatch present, correction still held S2), so predicting correction failure needs different signals than detecting mismatch.

## 2026-11-14

### Phase 6.3 started (repository clean-up, option A); project-root marker changed to `.project-root` (author)

**Decision (author):** Phase 6.3 starts. Option A: the public repository is a fresh repository built from a cleaned snapshot of the working one (new git history). The working repository and its history stay as the private archive; no history rewrite. References to the dated record point to `docs/decision_log.md` (this log).

**Change (needed so the public snapshot runs):** every script found the project root by checking for a file that is not part of the public repository. Added `.project-root` (one line: "Marks the project root; scripts check for this file before running.") and changed all 35 root checks to test for it, error text unchanged: 29 R (`file.exists(".project-root")`, incl. `sim_helpers.R`), 1 Python (`04zn_review_tables.py`), 7 shell (`run_steps.sh`, `make_05_step2_steps.sh`, `make_datacl_steps.sh`, `make_eq_steps.sh`, `make_eqcp_steps.sh`, `make_fastcar_steps.sh`, `make_mm_steps.sh`). `git diff`: 35 files, 35 lines in, 35 out, each the check line only. No computation changed.

**Check:** `analysis/00_check_environment.R` in `ambient-r:0.4` runs from the project root (exit 0) and stops with "Run this script from the project root." when started from `analysis/`; `bash -n` passes for all `scripts/*.sh`; `04zn_review_tables.py` compiles; `run_steps.sh` passes its root check.

### Phase 6.3: plan-reading image tag in two step-list scripts (author)

**Decision (author):** `scripts/make_grid_steps.sh` and `scripts/make_soupx_range_steps.sh` read each seed's plan (group membership only) with a hard-coded `ambient-r:0.3`; a clean clone builds only the current image (0.4), so `scripts/reproduce_seed.sh` would fail there. Both now use `"${IMAGE:-ambient-r:0.4}"` (one line each). The image only runs `readRDS(plan_file(seed))`.

**Check:** step lists generated before and after are byte-identical: `make_grid_steps.sh` for seeds 1-5, `make_soupx_range_steps.sh` (all seeds, 271 lines), and with `IMAGE=ambient-r:0.3` set explicitly. Remaining hard-coded tag: `scripts/run_rstudio.sh` (`IMAGE="ambient-r:0.3"`, RStudio only; not changed, reported to the author).

### Phase 6.3: clean-clone seed 1 run stopped; 04e dependency, splits reference, base-check verification (author)

**What failed:** `scripts/reproduce_seed.sh 1` from a clean clone of the public snapshot (image 0.4, empty ExperimentHub cache) ran 90 steps (downloads + 04j, base data, plan, planted layer, 7 scenarios, 04k f0) and stopped at `chk_s1_c1_f0.02_33` (exit 1): `04k_sim_checks.R:112` reads `results/checks/04e_empty_droplet_rho/atlas_sample33.csv`, which the step list never produced. Sample 16 had passed only because it is in group A. Gap in the reproduce script, not in the pipeline.

**Dependency scan** (files read but not produced by the run): `results/checks/04e_empty_droplet_rho/atlas_sample<N>.csv` (fails in 04k `:112` and `04_methods_de.R:442`; silently skipped in `04_sim_prepare.R:115-119`); `results/checks/04c_design_rank/splits_primary.csv` (silently skipped in `04_sim_prepare.R:66-74`); atlas ExperimentHub files in `data/cache` (downloaded by 04j); tracked `analysis/checks/04k_known_exceptions.csv`. Reads under `CLUSTERS=data`, FastCAR `METHODS`, `SET`, `SOUPX_IN_DIR`, `S2_OUT` and 04e Tal1 / summary modes are off in this run. Nothing under `docs/` is read.

**Decisions (author):**
1. 04e per atlas sample (`SAMPLE=atlas:<N>`) added to the reproduce script after the 04j downloads (04e summary not run: needs Tal1 and Phase 3). If an `e04_*` step fails, its `atlas_sample<N>.csv` is deleted before exit (plain `write.csv`, so a partial file could otherwise count as done on a rerun).
2. 04c splits: 04a would need ~145 MB more downloads and live HTTP HEAD queries, and its outputs depend on the cache contents. Instead, `analysis/checks/04c_splits_primary.csv` is a tracked copy of the 04c output (byte-identical to `results/checks/04c_design_rank/splits_primary.csv`, 4.8 KB); the reproduce script places it at the 04c path only if no file is there. It is a tracked reference input, described in the README (the one exception to the rule that results are not committed).
3. Silent skips: pipeline code unchanged. The reproduce script stops before the base data if any 04e or 04c reference file is missing, and ends with `scripts/verify_base_checks.R`, which repeats both comparisons of `04_sim_prepare.R` on the finished base data and fails if a reference is missing or differs.

**Check:** `verify_base_checks.R` on the stored base data (image 0.4, read-only mount): "04e comparison: 11 of 11 samples match ... 04c comparison: 36 of 36 balanced splits found in check 04c", exit 0; with the 04e folder hidden: "Missing .../atlas_sample16.csv", exit 1. The e04 clean-up line tested on dummy files (deletes only the failed step's file). `bash -n` passes.


## 2026-11-15

### Phase 6.3: hand-written step lists and chain scripts tracked in scripts/chains/ (author)

**Decision (author):** this log maps every cited `results/` file to the script that generates it. Step lists written by hand (not by a `scripts/make_*_steps.sh` generator) and the ad hoc chain scripts kept next to the results had no tracked source. They are now copied, byte-identical, to `scripts/chains/<path>` (was `results/<path>`), with `scripts/chains/README.md`: 36 step lists (04_grid, 04_sens, 04b_eq, 04b_mm, 04b_de, 04b_matched, 04_report, 05_dev, checks/04b_refactor, checks/safeguards, checks/04u_fastcar_feasibility) and 3 scripts (`04b_eqcp/run_chain.sh`, `04b_matched/run_chain.sh`, `04b_mm/diag/run_each.sh`). Checked first: no script in `analysis/` or `scripts/` writes any of them (their names appear only in comments). The `results/` originals stay where they are.

**Attributions resolved for the results table** (from the chain scripts, the recorded commands and the code):
- `results/04_report/logs/`: `scripts/run_steps.sh` runner logs (`rde_s<k>.log`, `mem_rde_s<k>.log`, `steps_summary.txt`) of the step lists in `results/04_report/steps/`; `de_detail_rest.out` is the runner's console output.
- `results/04b_eqcp/logs/<list>`, `results/04b_matched/logs/<list>`: runner logs, one folder per list, written by `scripts/run_steps.sh` as called by each folder's `run_chain.sh`; `logs_chain.out` is the chain's console output. `results/04b_matched/check_logs/refit_mm_s1.log`: console output of the single seed-1 check run (`04b_matched_error.R MODE=refit SET=mm SEED=1`, 2026-10-17).
- Top-level files of `results/checks/04u_fastcar_feasibility/` (`seed1_*.csv`, `*_profile.csv`, `run*.out`, `logs*`): earlier versions of `analysis/checks/04u_fastcar_feasibility.R` (fc36560 to a63d4e7, 2026-10-10/11), which wrote there; from 04f7362 the script writes `v2/`.

### Phase 6.3: m2_direction.csv combining script (author)

**Decision (author):** `results/04b_de/posthoc/m2_direction.csv` gets a tracked source. The per-seed outputs of `analysis/checks/04zk_m2_direction_posthoc.R` had been combined outside the script, and the per-seed files no longer existed. New `analysis/checks/04zk_m2_direction_combine.R` (IN_DIR, OUT) stacks `m2_direction_seed1..5.csv` in seed order with `write.csv(row.names = FALSE)`; it stops unless all five files exist, share columns, each holds only its own seed, and the total is 1,920 rows.

**Check:** the unchanged 04zk script was rerun for seeds 1-5 into a scratch folder outside the project (image 0.4, one container per seed, 10 GiB cap, results read-only): all exit 0, peak anon 1.75-1.76 GiB, 546-571 s each, 384 rows per seed, recomputed class B counts equal the stored anchor and truth scores in every row. The combined file is byte-identical to the stored one (md5 578c2a60f68959bd411d2adad1dc9d10).

### Phase 6.3: planted-layer 04k checks added to reproduce_seed.sh (author)

**Finding:** the clean-clone seed 1 run (`scripts/reproduce_seed.sh 1`, empty cache, image 0.4) finished: 237 steps, all exit 0, 16,570 s, peak anon 8.01 GiB (`chk_s1_c1_f0.10_28`), 9.26 GiB disk (cache 1.28 GiB). All DE, scoring and method values are byte-identical to the stored seed 1. The one gap: the stored seed 1 also has the 04k checks of the planted layer (11 x `LAYER=planted`, 1 x `LAYER=reproduce REPRO_LAYER=planted`, sample 16), so its 04k summary has a planted section and `storage.csv` has 11 more rows.

**Why they were missing:** in the original runs the planted checks ran with the planted layer, before the grid (seed 1 in its 2026-10-04 04k step list, seeds 2-5 in the separate planted run). `scripts/make_grid_steps.sh` was written for the grid after that and never lists them; `reproduce_seed.sh` relied on it.

**Decision (author):** `reproduce_seed.sh` step list 1 now runs, after the planted layer, `04k_sim_checks.R LAYER=planted` for all 11 samples and one `LAYER=reproduce REPRO_LAYER=planted` check on the sample the original run used (seeds 1-5: 16, 33, 28, 37, 24). The 04k summary in step list 2 reports them.

**Other checks the stored seed 1 used that the script does not run** (reported, not added): 04l (`04l_method_helpers_check.R`, 2 runs on seed 1: one-pass profiles equal the stock computations) and 04p (`04p_method_file_guard_check.R`, plan plus stand-in files, no real data). Phase 4b checks are outside the primary grid.

### Phase 6.3: seed 1 rerun with the planted checks; tracked seed-1 reference (author)

**Rerun:** the clean clone, resumed with the new `reproduce_seed.sh`: all steps exit 0. The 12 new steps pass (244 s together, peak anon 3.76 GiB). `verify_base_checks`: "04e comparison: 11 of 11 samples match ... 04c comparison: 36 of 36 balanced splits found in check 04c." Full seed from an empty cache: 16,814 s (4 h 40 min); peak anon of any step 8.01 GiB; disk 9.26 GiB.

**Comparison with the stored seed 1** (380 files): 240 byte-identical, 140 differ. Every difference is one of: seconds columns; run-time stamps on the first line of the 04j, 04k and methods summaries and the seconds on the methods summary's last line; the R temporary path in the 04k loader-guard message; `processed_was_cached` (FALSE from an empty cache); `soupx_auto_same_as_previous` (NA: filled only when an earlier output exists); the "Set: ..." line of the methods summary (added in d1d1081, 2026-10-06, after the stored summary of 2026-10-05); the group A reuse count (35 vs 25: the stored run also computed group A at c1/c6 f0.10; the reuse gives the same scores).

**Decision (author):** a small tracked reference for readers, `reference/seed1/`: `summary.txt` (the seed summary from the clean-clone run, i.e. what the current code prints) and `md5.txt` (md5 of 67 deterministic seed-1 files under `results/`, identical in the stored and the clean-clone run; files with seconds columns, time stamps or temporary paths left out). `md5sum -c reference/seed1/md5.txt` passes on both.

### Phase 6.3: checks 04l and 04p added to reproduce_seed.sh (author)

**Decision (author):** the two checks the stored seed 1 used that `reproduce_seed.sh` did not run are added. Both are light (04l 11-18 s, peak anon 1.6 GiB; 04p 2 s), so they run for every seed:
- 04p (`04p_method_file_guard_check.R SEED=<seed>`) in step list 1, after the plan (it reads only the plan; stand-in files, no real data).
- 04l (`04l_method_helpers_check.R`) in step list 3, before 04q: f0 sample 37 and c6_f0.10 on the seed's first group B sample (taken from the grid list's c6_f0.10 reproduce check; 33 for seed 1, as in the original run). The script stops if that sample cannot be found.
Both exit 1 on any failing case.

**Check (clean clone, only the three new seed-1 steps, image 0.4):** all exit 0 (04p 2 s, 0.12 GiB; 04l 11 s / 1.06 GiB and 18 s / 1.58 GiB). 04l outputs byte-identical to the stored ones; 04p `seed1.csv`: 14 / 14 cases pass, identical to the stored file except the R temporary folder names in two error messages.

**Seed-1 reference (checked):** `reference/seed1/md5.txt` already lists all eight CSVs that `04_methods_de.R` writes for the primary set (scores, scores_by_type, failures, planted_genes, rho, rho_no_pool24, rho_per_sample, rho_f0_vs_implied); `logfc_shift.csv` is written only for the 4b sets.

### Phase 6.3: step lists for the README's full-benchmark section (author)

**Decision (author):** the README's "Running the full benchmark" points at tracked step lists only (no copying lists into `results/`).
- `scripts/chains/04_sens/steps/sets.txt` and `check_04r.txt`: original hand-written lists (2026-10-06), byte-identical copies of the `results/04_sens/steps/` files; missed when `scripts/chains/` was made.
- New `scripts/full/` (with README): `grid_summary.txt`, `statements.txt`, `report_pack.txt` (one step each; originally run on their own or as the last line of a larger list), and `null.txt`, `recovery.txt`, rebuilt from the logs of the 2026-10-04 runs (`results/04_null/logs/`, `results/04_recovery/logs/`), whose lists were not kept. The two `run_chain.sh` scripts find the project root from their own path, so the README writes their loops out instead.

**Rebuilt lists checked:** tags and order equal the logged `steps_summary.txt` (null 12 steps, recovery 56); each per-step log's first line names the same seed / sample as the rebuilt parameters. Run in the clean clone (image 0.4): the 11 null pseudo-bulks and the 11 seed-1 recovery pseudo-bulks are byte-identical to the stored ones. `null_de` first stopped: it compares the null splits with the stored plans of seeds 1-5 and the clone had only seed 1 (a real order dependency: the null run comes after the five seeds); with plans 2-5 made in the clone (byte-identical to the stored plans) it ran (exit 0, 187 s): `calls.csv`, `runs.csv` and `pvalue_hist.png` byte-identical, `summary.txt` differs only in its time stamp and seconds; verdict PASS. Recovery DE (`rec_de`) needs the planted layers of seeds 1-5 and was not run in the clone.

**Report scripts:** `04_report_de_detail.R` and `04_report_pack.R` built the data pack the Phase 4 report was written from, so the section includes them; `04_false_calls_by_class.R` (post hoc tables, 2026-10-10, not used by the data pack) is listed as report tables only. Phase 5 is an optional subsection (about 20 h): the generator's `2_checks` and `2_main` lists, then the `05_dev` step-3 lists in `scripts/chains/`; the resume lists and `2_rerun_sets` record resumed and repeated runs and are not needed for a fresh run (the `sets_error` fix is in the code).

## 2026-11-16

### Phase 6.3: public reports tracked in docs/reports/ (author)

**Decision (author):** the four phase reports (`docs/reports/phase0_report.md`, `phase2-3_report.md`, `phase4_report.md`, `phase5_report.md`) are tracked in the development repository as well as here. Phases 4 and 5 are Markdown exports of the online reports, edited for this repository: date line under the title (7 / 28 October 2026); the commit-identifier sentence; links to the online reports replaced by relative links to the other reports; references to the working notes replaced by this log (dates kept); each embedded chart replaced by one sentence naming what it showed and the script and output that regenerate it (Phase 4: `04_grid_summary.R`, figures F1 and F2; Phase 5: `05c_single_signals.R`, `05c_candidates.R`); Phase 4 section 9.9's interruption sentence made neutral; Phase 4's container row notes that outputs are identical under `ambient-r:0.4`.

### Phase 6.3: development repository converged on the public snapshot; snapshot built by script (author)

**Decision (author):** the development repository now carries every public file (this README, the licences, this log, the reports) and the snapshot's cleaning edits, and the public snapshot is built from its committed tree by a script instead of by hand: the tree minus a tracked exclusion list (the private working notes and rules files, the earlier offline report copies, the earlier status README, the decision-log completeness check and the snapshot tooling itself). The build fails on any wording hit (tool names, personal paths) or any reference from a public file to an excluded one, unless the hit is on a short reviewed list (the AI-use statement, three code names in `analysis/04_report_pack.R`, and the "Docs added" line of 2026-09-28 in this log).

**Check:** the cleaning edits change no computation: the 33 R files have identical parse tokens apart from comments (4 files change printed strings only), the Python files identical tokens, the shell scripts identical non-comment lines, and the known-exceptions CSVs only their printed `reason` text. `scripts/run_rstudio.sh` now uses `${IMAGE:-ambient-r:0.4}`.

## 2026-11-19

### Image 0.5: DropletUtils 1.32.1 and edgeR 4.10.7; seed 1 reproduces exactly (author)

**Finding.** A from-scratch build of the Dockerfile (`--no-cache --pull`, base image digest `sha256:821dbf9a…`, unchanged) stopped at the new Phase 1 version check: Bioconductor 3.23 now serves DropletUtils 1.32.1 (was 1.32.0) and edgeR 4.10.7 (was 4.10.5); the other four Phase 1 packages and SoupX, celda, qlcMatrix and FastCAR were unchanged. DropletUtils 1.32.1 only fixes `read10xCounts()` with `SVT_SparseMatrix`, which no script calls. Bioconductor's edgeR NEWS file lists no patch releases, so the edgeR change was tested.

**Check (clean clone, image `ambient-r:0.5`, built from scratch):** `reproduce_seed.sh 1`, interrupted once when Docker stopped and resumed with the same command (the cut-off step, `meth_s1_f0_24`, had both outputs complete, written atomically; skipped on resume). All steps exit 0; `verify_base_checks` 11 of 11 samples and 36 of 36 splits. `results/04_methods/seed1/summary.txt` equals `reference/seed1/summary.txt` in all 1,052 result lines (only the timestamp line and the elapsed-seconds line differ: 614 s vs 605 s). `md5sum -c reference/seed1/md5.txt`: 67 of 67 files OK.

**Decision (author):** image 0.5 (the same packages, with DropletUtils 1.32.1 and edgeR 4.10.7) [Later: the full package lists show 22 further version changes, including Seurat 6.0.0, and 19 dependencies no longer installed (2026-11-23).] becomes the default; the Dockerfile's version check expects these versions. Every reported result was produced with images up to 0.4 (DropletUtils 1.32.0, edgeR 4.10.5), and the seed-1 check shows 0.5 gives the same outputs. Other seeds and the stress tests were not rerun with 0.5.

## 2026-11-23

### Image package lists; Seurat added to the version check (author)

**Finding.** The full installed-package lists of `ambient-r:0.4` (341 packages) and `ambient-r:0.5` (325), both R 4.6.1 and Bioconductor 3.23, differ more than the 2026-11-19 entry recorded: 24 packages changed version (among them DropletUtils 1.32.0 to 1.32.1, edgeR 4.10.5 to 4.10.7, Seurat 5.5.1 to 6.0.0, rsvd 1.0.5 to 2.0.0), 19 packages are only in 0.4 (dependencies of Seurat 5, such as the spatstat packages, plotly and reticulate) and 3 only in 0.5. The other version-checked packages (scran, scuttle, MouseGastrulationData, muscat, SoupX, celda, qlcMatrix, FastCAR) and SeuratObject are unchanged. Seurat was not version-checked because it is installed only as a dependency of SoupX and FastCAR.

**Decision (author):** the lists are committed as `containers/r-env/packages/installed_0.4.txt` and `installed_0.5.txt`; the Dockerfile's final check now also expects Seurat 6.0.0 and SeuratObject 5.4.0, so a rebuild that installs other versions stops. Seed 1 of the main benchmark reproduces exactly under 0.5 (2026-11-19). The data-derived-cluster stress test clusters with Seurat (5.5.1 in image 0.4) and has not been rerun under 0.5; `docs/REPRODUCE.md` says so.

### Image 0.5: soup-mismatch stress test, seed 1, reproduces exactly (author)

**Check (clean clone at `58fb6bb`, image `ambient-r:0.5`, image ID `sha256:abdd56f9…`, after the seed-1 primary-grid run checked against `reference/seed1/`):** the seed-1 lines of the FastCAR list (f0, c6_f0.05, c6_f0.10), the 7a-7d mismatch lists and the two seed-1 mismatch DE steps of `8_1_de.txt`, plus the 04z qref step that the 04zb qref check compares with; the 04zb summary (all five seeds) left out. 291 steps, 6 h 35 min, all exit 0; no FastCAR step hit the memory cap. 04zb: qref, all 36 seed-1 units and both regenerations (mm_w0.00_c6_f0.10 sample 33, mm_w0.75_c6_f0.05 sample 37) pass. Tool failures recorded as in the original: `fastcar_recommended` "range too small" on sample 28 in 8 scenarios; `soupx_hb` at mm_w1.00_c6_f0.10 on samples 33 and 34 (estimated contamination 0.61 and 0.57).

**Compared with the original outputs (image 0.4, 2026-10-16):** all 16 scoring CSVs of `mm_anchor/seed1` and `mm_truth/seed1` byte-identical; all 310 per-unit method, FastCAR and 04zb check CSVs identical once their timing columns are removed; each `summary.txt` identical apart from the date, the elapsed seconds and line 7, which counts group A sample-scenarios reusing f0 results: 40 in the clean run, 35 in the original, whose project also held group A method files for c6_f0.10 left from Phase 4's reuse check; the DE read those instead of f0, with identical scores.

**Decision (author):** the 16 checksums are committed as `reference/mm_seed1/md5.txt`, and the run as `scripts/reproduce_mm_seed1.sh`, whose step lists equal those of the reference run line for line. The data-derived-cluster test, the equal-contamination test and seeds 2-5 have not been rerun under 0.5.
