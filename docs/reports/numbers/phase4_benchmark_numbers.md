# Phase 4 benchmark: source numbers

Every number in sections 1–8 of the [Phase 4 report](../phase4_report.md) comes from this file. It is the data pack that `analysis/04_report_pack.R` wrote on 2026-10-07 (`results/04_report/data_pack.md`; the script reads existing outputs only), edited for publication: references to private working notes and one appendix comparing against them were removed, and notebook citations were replaced by decision-log dates. No value was changed. The numbers behind section 9 (the stress tests) are in [phase4b_stress_test_numbers.md](phase4b_stress_test_numbers.md).

Paths under `results/` and `data/` are files that a full run writes; they are not in this repository (see `docs/REPRODUCE.md`). Commit identifiers refer to the development repository, which is archived privately (see the decision log). "Decision log" means `docs/decision_log.md`, cited by date.

Conventions: seed summaries are mean [min, max] n over seeds 1-5 (F: failed seeds, never averaged in), as in results/04_grid/summary/primary/stats.csv (columns metric, scenario, method, n, mean, min, max, failed_seeds). Primary = all seeds; robust = without seed 3 at c1_f0.02 and seed 5 at c1_f0.10. Values labelled "post hoc, descriptive" were computed for this pack and are not in any summary file.
Per-gene values for sections 5b and 5h come from data/intermediate/04_report/de_detail_seed<k>.rds (analysis/04_report_de_detail.R): the grid's own DE re-fitted on the saved per-sample pseudo-bulks, verified identical to scores_by_type.csv (calls, class B / C-pool / null FPs, false calls; all 7 methods) and planted_genes.csv (logFC of every planted gene) before saving.
The same script writes CSV versions of every table to results/04_report/csv/; a copy is in [phase4_tables/](phase4_tables/) (without the CSV of the removed appendix).

## 1. Design

### 1.1 Samples (11)
| sample | stage | pool | seq_batch | cells | clean_cells | noncell_droplets | peak_lo | peak_hi | t_j | median_clean_library |
|---|---|---|---|---|---|---|---|---|---|---|
| 16 | E8.0 | 13 | 2 | 6230 | 4479 | 506905 | 12 | 47 | 23 | 12543 |
| 33 | E8.0 | 24 | 3 | 5443 | 4193 | 551671 | 256 | 1022 | 516 | 13711 |
| 34 | E8.0 | 24 | 3 | 5314 | 4098 | 570717 | 287 | 1145 | 575 | 15065.5 |
| 35 | E8.0 | 24 | 3 | 5072 | 3911 | 569136 | 293 | 1169 | 588 | 14793 |
| 24 | E8.25 | 19 | 2 | 6707 | 5717 | 524293 | 15 | 56 | 29 | 13132 |
| 25 | E8.25 | 19 | 2 | 7289 | 6244 | 526925 | 18 | 71 | 36 | 13436 |
| 28 | E8.25 | 21 | 2 | 4646 | 3974 | 520919 | 11 | 42 | 20 | 21250 |
| 17 | E8.5 | 14 | 2 | 4483 | 3611 | 490254 | 22 | 86 | 43 | 14924 |
| 29 | E8.5 | 22 | 3 | 7569 | 6460 | 586725 | 59 | 232 | 120 | 17443 |
| 36 | E8.5 | 25 | 3 | 4915 | 3652 | 500294 | 40 | 156 | 79 | 15755.5 |
| 37 | E8.5 | 26 | 3 | 4011 | 3186 | 526580 | 23 | 90 | 45 | 16260.5 |

Source: results/04_sim/base/samples.csv (columns stage, pool, seq_batch, cells, clean, noncell, win_lo, win_hi = empty-droplet peak window, t = t_j typical empty-droplet count, med_L = median clean-cell library). Pool 24 = samples 33-35.

### 1.2 Seeds: split, group B side, pool 24 allocation
| seed | split_index | group_A | group_B | n_B | B_side | pool24_in_B | pool24_in_A | pool24_two_in | plan_rng_seed |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 31 | 16,35,25,29,36 | 33,34,24,28,17,37 | 6 | 6-sample side | 2 | 1 | B | 20460003 |
| 2 | 28 | 33,34,25,17,37 | 16,35,24,28,29,36 | 6 | 6-sample side | 1 | 2 | A | 20560003 |
| 3 | 11 | 33,35,25,28,17,29 | 16,34,24,36,37 | 5 | 5-sample side | 1 | 2 | A | 20660003 |
| 4 | 13 | 16,35,25,28,29,37 | 33,34,24,17,36 | 5 | 5-sample side | 2 | 1 | B | 20760003 |
| 5 | 3 | 34,35,24,17,29 | 16,33,25,28,36,37 | 6 | 6-sample side | 1 | 2 | A | 20860003 |

Source: data/intermediate/04_sim/seed<k>/plan.rds (split_index, group_A, group_B, pool24_in_B, pool24_two_in, plan_rng_seed); also results/04_sim/seed<k>/plan.txt.

### 1.3 k_j per group B sample and scenario
| seed | sample | c1_f0.02 | c1_f0.05 | c1_f0.10 | c6_f0.02 | c6_f0.05 | c6_f0.10 | c6_f0.20 |
|---|---|---|---|---|---|---|---|---|
| 1 | 33 | 0.542 | 1.399 | 2.952 | 0.09 | 0.233 | 0.492 | 1.107 |
| 1 | 34 | 0.535 | 1.379 | 2.911 | 0.089 | 0.23 | 0.485 | 1.092 |
| 1 | 24 | 9.241 | 23.833 | 50.314 | 1.54 | 3.972 | 8.386 | 18.868 |
| 1 | 28 | 21.684 | 55.921 | 118.056 | 3.614 | 9.32 | 19.676 | 44.271 |
| 1 | 17 | 7.083 | 18.267 | 38.563 | 1.181 | 3.044 | 6.427 | 14.461 |
| 1 | 37 | 7.374 | 19.018 | 40.149 | 1.229 | 3.17 | 6.692 | 15.056 |
| 2 | 16 | 11.13 | 28.703 | 60.594 | 1.855 | 4.784 | 10.099 | 22.723 |
| 2 | 35 | 0.513 | 1.324 | 2.795 | 0.086 | 0.221 | 0.466 | 1.048 |
| 2 | 24 | 9.241 | 23.833 | 50.314 | 1.54 | 3.972 | 8.386 | 18.868 |
| 2 | 28 | 21.684 | 55.921 | 118.056 | 3.614 | 9.32 | 19.676 | 44.271 |
| 2 | 29 | 2.966 | 7.65 | 16.151 | 0.494 | 1.275 | 2.692 | 6.057 |
| 2 | 36 | 4.07 | 10.497 | 22.16 | 0.678 | 1.749 | 3.693 | 8.31 |
| 3 | 16 | 11.13 | 28.703 | 60.594 | 1.855 | 4.784 | 10.099 | 22.723 |
| 3 | 34 | 0.535 | 1.379 | 2.911 | 0.089 | 0.23 | 0.485 | 1.092 |
| 3 | 24 | 9.241 | 23.833 | 50.314 | 1.54 | 3.972 | 8.386 | 18.868 |
| 3 | 36 | 4.07 | 10.497 | 22.16 | 0.678 | 1.749 | 3.693 | 8.31 |
| 3 | 37 | 7.374 | 19.018 | 40.149 | 1.229 | 3.17 | 6.692 | 15.056 |
| 4 | 33 | 0.542 | 1.399 | 2.952 | 0.09 | 0.233 | 0.492 | 1.107 |
| 4 | 34 | 0.535 | 1.379 | 2.911 | 0.089 | 0.23 | 0.485 | 1.092 |
| 4 | 24 | 9.241 | 23.833 | 50.314 | 1.54 | 3.972 | 8.386 | 18.868 |
| 4 | 17 | 7.083 | 18.267 | 38.563 | 1.181 | 3.044 | 6.427 | 14.461 |
| 4 | 36 | 4.07 | 10.497 | 22.16 | 0.678 | 1.749 | 3.693 | 8.31 |
| 5 | 16 | 11.13 | 28.703 | 60.594 | 1.855 | 4.784 | 10.099 | 22.723 |
| 5 | 33 | 0.542 | 1.399 | 2.952 | 0.09 | 0.233 | 0.492 | 1.107 |
| 5 | 25 | 7.617 | 19.643 | 41.469 | 1.269 | 3.274 | 6.912 | 15.551 |
| 5 | 28 | 21.684 | 55.921 | 118.056 | 3.614 | 9.32 | 19.676 | 44.271 |
| 5 | 36 | 4.07 | 10.497 | 22.16 | 0.678 | 1.749 | 3.693 | 8.31 |
| 5 | 37 | 7.374 | 19.018 | 40.149 | 1.229 | 3.17 | 6.692 | 15.056 |

Source: results/04_sim/seed<k>/k.csv (column k; also t, med_L, rng_seed). Group B samples only; group A samples get no extra soup.

### 1.4 Class sizes per tested type and seed (as used in the grid)
| seed | celltype | A_pool | C_pool | B | B_hb | B_noHb | B_expressed | Cpool_unplanted | null | planted_A | planted_C |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | Paraxial mesoderm | 4506 | 52 | 116 | 7 | 109 | 15 | 17 | 29184 | 100 | 35 |
| 1 | Surface ectoderm | 4726 | 55 | 84 | 7 | 77 | 11 | 20 | 29213 | 100 | 35 |
| 1 | Mesenchyme | 4619 | 42 | 100 | 7 | 93 | 16 | 7 | 29210 | 100 | 35 |
| 1 | Pharyngeal mesoderm | 4626 | 44 | 91 | 6 | 85 | 14 | 9 | 29217 | 100 | 35 |
| 2 | Paraxial mesoderm | 4566 | 53 | 117 | 7 | 110 | 15 | 18 | 29182 | 100 | 35 |
| 2 | Surface ectoderm | 4792 | 53 | 85 | 7 | 78 | 12 | 18 | 29214 | 100 | 35 |
| 2 | Mesenchyme | 4641 | 44 | 103 | 7 | 96 | 16 | 9 | 29205 | 100 | 35 |
| 2 | Pharyngeal mesoderm | 4685 | 44 | 104 | 6 | 98 | 14 | 9 | 29204 | 100 | 35 |
| 3 | Paraxial mesoderm | 4526 | 55 | 111 | 7 | 104 | 15 | 20 | 29186 | 100 | 35 |
| 3 | Surface ectoderm | 4757 | 55 | 81 | 7 | 74 | 12 | 20 | 29216 | 100 | 35 |
| 3 | Mesenchyme | 4644 | 45 | 98 | 7 | 91 | 16 | 10 | 29209 | 100 | 35 |
| 3 | Pharyngeal mesoderm | 4674 | 46 | 88 | 6 | 82 | 15 | 11 | 29218 | 100 | 35 |
| 4 | Paraxial mesoderm | 4504 | 51 | 113 | 7 | 106 | 15 | 16 | 29188 | 100 | 35 |
| 4 | Surface ectoderm | 4744 | 54 | 83 | 7 | 76 | 11 | 19 | 29215 | 100 | 35 |
| 4 | Mesenchyme | 4596 | 41 | 98 | 7 | 91 | 16 | 6 | 29213 | 100 | 35 |
| 4 | Pharyngeal mesoderm | 4639 | 43 | 87 | 6 | 81 | 14 | 8 | 29222 | 100 | 35 |
| 5 | Paraxial mesoderm | 4512 | 56 | 114 | 7 | 107 | 15 | 21 | 29182 | 100 | 35 |
| 5 | Surface ectoderm | 4747 | 55 | 83 | 7 | 76 | 12 | 20 | 29214 | 100 | 35 |
| 5 | Mesenchyme | 4615 | 45 | 103 | 7 | 96 | 16 | 10 | 29204 | 100 | 35 |
| 5 | Pharyngeal mesoderm | 4640 | 50 | 96 | 6 | 90 | 14 | 15 | 29206 | 100 | 35 |

Totals over the 4 tested types:
| seed | B | B_noHb | planted_A | planted_C |
|---|---|---|---|---|
| 1 | 391 | 364 | 400 | 140 |
| 2 | 409 | 382 | 400 | 140 |
| 3 | 378 | 351 | 400 | 140 |
| 4 | 381 | 354 | 400 | 140 |
| 5 | 396 | 369 | 400 | 140 |

Source: results/04_sim/seed<k>/class_sizes.csv (A_pool, C_pool, B, B_hb, B_expressed, Cpool_unplanted, null) and plan.rds $planted (planted_A / planted_C counted per type). B_noHb = B - B_hb (Hb = wide reporting flag, 10 genes). Classes use r_g = q_B,g / p_T,g with q_j from each group B sample's empty-droplet peak window (plan $q_j; the grid version; design check 04f used 0 < UMIs < 100 instead). B is the same in every scenario of a seed (defined at f = 0.10, docs/phase4_design.md section 'Gene classes'). Class B totals match scores n_B (391 per seed in seed 1).

## 2. Decision timeline (design changes after v4, 2026-10-03)

Compiled by hand from the decision log (entries after design v4, agreed 2026-10-03) and the design documents; sorted by date. Each row is recorded in the decision log under its date.

| # | Date | Decision | Seen at that point | Trigger |
|---|---|---|---|---|
| 1 | 2026-10-03 | 04j pass rule changed: when processed/raw .rds have no names, gene and cell order are recorded 'by position' and a sample passes on matching dimensions, exact value equality and equal non-zero counts; a same-gene-metadata check was added. | before any method run; 04j had failed on sample 16 (bug in the check, values equal) | failure (04j exit 1, gene_order_ok FALSE) |
| 2 | 2026-10-03 | Simulation choices approved: doublets/stripped nuclei get added soup; planting only in clean tested-type cells; scenario files only for group B samples (group A and f0 via the loader); unplanted class C pool genes form their own null subgroup 'C-pool, not planted'. | before any method run | script review at Step 4.2 |
| 3 | 2026-10-03 | Seeding: planted layer seeded by (seed, sample), added soup by (seed, c, f, sample); nesting contamination across f considered and not adopted. | before any method run | Step 4.2 script design |
| 4 | 2026-10-03 | Group B side balanced across seeds: 6-sample side in seeds 1, 2, 5 and 5-sample side in seeds 3, 4 (seeds 2 and 5 drawn with RNG seed 20261010); seed 1 kept; seeds 2-5 re-planned. | before any method run; seed plans drawn (all 5 draws had put group B on the 6-sample side) | inspection of the first seed plans (chance ~1 in 32) |
| 5 | 2026-10-03 | 04k tolerances changed from fixed bands to SE-scaled limits (4 SE for mean and variance/mean; family-wise 0.001 for composition and thinning; exact rounding bound for non-cell totals); summary adds a variance-ratio lean flag; 04k memory rewrite. | before any method run; seed 1 generated; one fixed-band failure seen (c1_f0.02 sample 37, var/mean 1.058) | failure (04k cell_var_ratio) plus 04k OOM |
| 6 | 2026-10-04 | Loader guard: load_sim_sample() takes group membership from the seed plan; a group B sample in an f > 0 scenario stops if its file is missing and a group A sample stops if a scenario file exists; 04k loader_guard test added. | before any method run | code review (loader silently returned f0 data under a contaminated label) |
| 7 | 2026-10-04 | Planting direction crossed with \|log2FC\| (half up / half down within each level, odd extra gene alternating; plan stops if \|up - down\| > 1); seed 1 regenerated and re-checked. | before any method run | code review (max \|up - down\| within a level up to 17) |
| 8 | 2026-10-04 | Class B rule kept as is; design s8 states it uses the mean type-T pseudo-bulk library as an approximation (planned added counts 0.88-1.06x simulated). | before any method run | code review question (a) |
| 9 | 2026-10-04 | Two Hb sets: methods (SoupX marker-guided, ambientContribNegative) get ^Hb[ab]- (8 genes, as Phase 3); the with/without-Hb reporting flag uses 10 genes (+ Hbq1a/Hbq1b). | before any method run | code review question (c) |
| 10 | 2026-10-04 | Null scenario splits: first 10 of the seeded permutation (splits 1-5 = seeds 1-5), group B on the 6-sample side in 2 of splits 6-10 (RNG 20261014); pool 24 check records direction vs the 2-sample pool 24 group, r_native and Hb; recurrence of called genes reported descriptively. | before any method run (null not yet run) | Step 4.4 null script review |
| 11 | 2026-10-04 | Uncontaminated-recovery criteria: mean FDP <= 0.05 pass / <= 0.08 review; recovery strictly increasing 0.5 < 1 < 2; recovery at 2 >= 0.80 else review (power, never fail); \|median directional bias\| <= 0.10 pass / <= 0.20 review; wrong-sign calls 0 else review. | before any correction-method run; null result known (1/40, pass); agreed before the recovery run | design s9 gave none; proposed and changed at review (bias definition, power criterion) |
| 12 | 2026-10-04 | Class B FPs reported as totals and as excess over the same method's f = 0 run on the same seed (with and without Hb); f = 0 results per method reported as informative. | before any correction-method run; after recovery showed a native class B call at f = 0 (Hbb-bh1, seed 3) | recovery result (Hbb-bh1 f0 call) |
| 13 | 2026-10-04 | OSCA filter applied after DE (as in the OSCA book / Phase 2): it can only remove genes from the 'none' results. | before any correction-method run (agreed at the start of the first pass) | design addition at first-pass script review |
| 14 | 2026-10-04 | c not changed although SoupX f0 rho was a median 6.25x the implied native rho (report only). | after seed 1 methods (first pass: none, OSCA filter, SoupX auto), before full grid | first-pass result (SoupX rho vs implied rho) |
| 15 | 2026-10-04 | All three correction tools get the atlas cell types as clusters (best cases, stated limitation); DecontX settings: background = all stored non-cell droplets, seeded, defaults, rho = mean contamination. | after seed 1 methods (first pass), before full grid | Step 4.3 DecontX setup (settings proposed 1713) |
| 16 | 2026-10-04 | CellBender left out of the grid (needs a GPU), stated as a limitation; optional one-off Colab run to be decided after the grid. | after seed 1 methods (first pass), before full grid | GPU requirement (proposed at Step 4.3) |
| 17 | 2026-10-04 | Full grid: group A at f > 0 reuses each method's f0 result once determinism holds; only group B samples run per scenario. | after seed 1 methods (all seven methods on 3 scenarios); determinism verified in that run | runtime (~18-19 h remaining) |
| 18 | 2026-10-04 | Pool 24's marker-guided rho gap shown separately with the 04o explanation, not averaged in; headline marker-guided gap excludes pool 24; per-sample change vs planted gap reported for every rho method. | after seed 1 methods (marker-guided c6_f0.10 gap 0.147 vs planted 0.096 seen), before full grid scoring | 04o check and follow-up |
| 19 | 2026-10-04 | f0 fallback guard: method_file() reuses f0 only for plan group A samples at f > 0; missing group B / f0 result or unknown scenario stops (check 04p). | after seed 1 methods, before full grid (before committing the DE change) | review of the group A reuse code |
| 20 | 2026-10-04 | Grid DE / scoring deferred until all 5 seeds are generated and run. | during full grid runs (seed 2 done) | not stated ('as agreed'; agreement not separately logged) |
| 21 | 2026-10-05 | Opt-in STOP_ON_FAIL: method steps exit 1 if any method fails in scenarios listed in STOP_ON_FAIL_SCEN (used for c1_f0.10 in seeds 3-4, and all five seed 1 catch-up scenarios). | during full grid runs (seeds 1-2 methods done), before grid scoring | method failures recorded with exit 0 would not stop run_steps.sh |
| 22 | 2026-10-05 | Seed 3 c1_f0.02 sample 36 var/mean failure (z 4.28) not regenerated; 4 SE rule unchanged; 04k_known_exceptions.csv with strict matching added (also the 04k empty-flag bug fix). | during full grid runs; first exception observed (seed 3) | failure (chk_s3_summary exit 1) |
| 23 | 2026-10-05 | Pre-specified var_z rule: after seed 5, chi-square of sum(var_z^2) over all group B scenario rows; investigate before scoring if p < 0.01. | during full grid runs; written after seeds 1-3 checked (z 4.28 exception known), before seeds 4-5 checked | seed 3 variance failure |
| 24 | 2026-10-05 | Composition check limitation recorded (normal approximation understates low-count tail); no switch to an exact binomial test after the failure; any future change applied to all seeds with both versions reported. | during full grid runs; second exception observed (seed 5 c1_f0.10 sample 37, max \|z\| 5.28 vs 5.26; would pass under exact test) | failure (chk_s5_summary exit 1) |
| 25 | 2026-10-05 | Seed 5 c1_f0.10 sample 37 not regenerated; listed as second known exception (cell_comp). | during full grid runs; second exception observed | failure (chk_s5_summary exit 1) |
| 26 | 2026-10-05 | Known-exceptions policy: allowance (reproduce identical, isolated, plausible as chance), cap of the two listed, robustness tables without seed 3 c1_f0.02 and seed 5 c1_f0.10, reporting with number of tests. | after full grid runs, before grid scoring; both known exceptions already observed; only seed 1 first-pass scores known | the two 04k exceptions |
| 27 | 2026-10-05 | Primary results T1 (class B excess over own f0, without Hb) and T2 (class C recovery) at c = 6; method comparisons descriptive, no tests; seed summaries mean [min-max], n; SE in CSVs only; tables T1-T8 and figures F1-F6 fixed. | after full grid runs, before grid scoring; seed 1 seven-method results for f0, c1_f0.10, c6_f0.10 already known | scoring plan review |
| 28 | 2026-10-05 | 04q pre-flight completeness check made the first step of grid DE; seed 1's 30 missing method steps run (STOP_ON_FAIL=1) and chained before DE. | after full grid runs, before grid scoring (grid DE stopped at its first step) | failure (method_file() guard: missing seed 1 c1_f0.02 sample 33) |
| 29 | 2026-10-05 | Grid summary fixes: pooled n recorded, ranges as [min, max], c = 1 panels end at f = 0.10, F1/F3/F5 get a second panel without 'None'; F4 not zoomed. | after full grid runs, during scoring (first summary run failed; zoom choices made after seeing the figures) | failure (04_grid_summary.R exit 1, n = NA) |
| 30 | 2026-10-06 | Sensitivity set numbering and plan: (1) one per pool, (2) edgeR legacy, (4) without pool 24 as DE-only reruns on existing method results; (3) SoupX soup ranges after check 04r; paired per-seed comparison. | after grid scoring, before sensitivity runs | Step 4.6 planning |
| 31 | 2026-10-06 | Conditional rule for set 3: if 04r shows the 04e rule misidentifies the peak on contaminated data, group B gets native window x (1 + k_j) (true k_j, best case); 0-10 UMI variant only where 04r shows it defined. | after grid scoring, before sensitivity runs | Step 4.6 planning |
| 32 | 2026-10-06 | Headline statements S1-S5 and CHANGED rule: reversal in seed mean and in >= 3 of n contributing seeds at c = 6; ties count; < 3 seeds = not assessable; per-seed reversal counts reported. | after grid scoring, before sensitivity runs; primary values known (thresholds reference them, e.g. S2 max 3.1%) | Step 4.6 planning |
| 33 | 2026-10-06 | Deviation: 'without pool 24' uses each primary split with 33-35 dropped (seeds 2, 4, 5 unbalanced 5:3 / 3:5), not new draws; seeds 1 and 3 shown separately. | after grid scoring, before sensitivity runs | keep plans, draws and method results unchanged (DE only) |
| 34 | 2026-10-06 | Deviation: 'one per pool' uses each primary split with a fixed side rule (pool 24 sample opposite sample 16, pool 19 sample opposite 28; RNG picks one of two pool 24 samples), not new draws; both subset sets keep each seed's gene classes with a class side check. | after grid scoring, before sensitivity runs | keep plans, draws and method results unchanged (DE only) |
| 35 | 2026-10-06 | Summary fix: 04_grid_summary.R skips pool 24 parts (T5, T8, F6) for sets without pool 24. | after some sensitivity runs; legacy and one-per-pool verdicts and provisional no_pool24 S5 numbers known | failure (sum_no_pool24 exit 1) |
| 36 | 2026-10-06 | Rule applied: SoupX soup-range set uses the true window for group B (04e rule matched in only 13/77 cases); 0-10 UMI variant runs at f0, c6_f0.02, c6_f0.05 seeds 3-4, c6_f0.10 seed 4, failure records elsewhere. | after some sensitivity runs (sets 1, 2, 4 DE done), before soup-range runs | check 04r |
| 37 | 2026-10-06 | S5 and S4b (and S4a without pool 24) reported as pre-specified CHANGED; the pool 24 / c = 6 explanation is interpretation, not a change to the headline. | after some sensitivity runs; CHANGED verdicts in one per pool and without pool 24 already seen; before soup-range set | sensitivity results (S4b/S5 CHANGED) |
| 38 | 2026-10-07 | SoupX variant guard fixed: compare as.integer seed/sample and require v$scenario to equal the scenario (or f0 for reused group A files). | after some sensitivity runs (soup-range per-sample steps done, before its DE) | failure (de_soupx_peak_s1 exit 1, type mismatch) |
| 39 | 2026-10-07 | Marker-guided under-correction at c = 1 with the peak window reported descriptively; no verdict change because S2 is defined at c = 6 only. | after all sensitivity runs | unexpected result (S2 rule would fail at c = 1 in 1-3 seeds) |

Source: results/04_report/timeline.md / timeline.csv (compiled by hand).

## 3. Validation

### 3.1 Raw vs processed (04j)
All 11 samples: all_ok = TRUE (11 of 11 TRUE; abs_diff max 0; nnz_equal all TRUE).

Source: results/checks/04j_raw_vs_processed/raw_vs_processed.csv (all_ok, abs_diff, nnz_equal); summary.txt last line 'All 11 samples: raw cell columns equal the processed counts.'

### 3.2 Simulation checks (04k), seeds 1-5
| family | check | tests | failures |
|---|---|---|---|
| group B scenario rows | dims / dimnames identical to base | 196 | 0 |
| group B scenario rows | own k equals plan k | 196 | 0 |
| group B scenario rows | added counts >= 0 (non-cell, cells) | 196 | 0 |
| group B scenario rows | non-cell added totals == round(k n) | 196 | 0 |
| group B scenario rows | cell added mean / mu within 4 SE | 196 | 0 |
| group B scenario rows | cell added variance / mean within 4 SE | 196 | 1 |
| group B scenario rows | non-cell composition max \|z\| <= threshold | 196 | 0 |
| group B scenario rows | cell composition max \|z\| <= threshold | 196 | 1 |
| group B scenario rows | non-cell added / native = k (rounding bound) | 196 | 0 |
| group B scenario rows | cell added / (c t) = k within 4 SE | 196 | 0 |
| group B scenario rows | expected median clean-cell f = f (1e-3) | 196 | 0 |
| group B scenario rows | realised median f within 4 SE | 196 | 0 |
| group B scenario rows | planted rho gap = generator record | 196 | 0 |
| group B scenario rows | soup-range counts and flag = record | 196 | 0 |
| group B scenario rows | loader output = scenario file | 196 | 0 |
| group B scenario rows | row pass (all of the above) | 196 | 2 |
| group A scenario rows | no scenario file; loader = planted cells + base non-cell | 189 | 0 |
| planted layer (all samples) | thinning max \|z\| <= threshold | 55 | 0 |
| planted layer (all samples) | only planted genes change, never up, right direction | 55 | 0 |
| planted layer (all samples) | row pass | 55 | 0 |
| f0 layer (all samples) | no f0 files; loader = planted + base | 55 | 0 |
| reproduce (planted + c6_f0.10 per seed, plus both exception layers) | regenerated file identical | 12 | 0 |
| loader guard (1 A + 1 B per seed) | loader stops on missing / unexpected file | 10 | 0 |

Failing rows (all group B scenario rows with pass = FALSE):
| seed | layer | sample | cell_var_ratio | var_tol | var_z | cell_comp_max_z | cell_comp_thr |
|---|---|---|---|---|---|---|---|
| 3 | c1_f0.02 | 36 | 1.0863 | 0.0808 | 4.28 | 3.84 | 5.12 |
| 5 | c1_f0.10 | 37 | 0.9964 | 0.0893 | -0.16 | 5.28 | 5.26 |

Source: results/checks/04k_sim_checks/seed<k>/<layer>_sample<s>.csv (pass rules in analysis/checks/04k_sim_checks.R lines 414-519; per-criterion counts recomputed here from the stored, rounded columns, **post hoc, descriptive** - the row pass column is the authoritative result). Summary-level checks per seed (q_j recomputed, planted direction crossing, soup-range flags, loader guard) are PASS in every seed's results/checks/04k_sim_checks/seed<k>/summary.txt.

### 3.3 Known exceptions (2)
| seed | layer | sample | check | value | limit |
|---|---|---|---|---|---|
| 3 | c1_f0.02 | 36 | var_ratio | 1.0863 | 1 +- 0.0808 (4 SE) |
| 5 | c1_f0.10 | 37 | cell_comp | 5.28 | max \|z\| <= 5.26 (family-wise 0.001 over 6787 genes) |

- Tests: 196 group B scenario rows in seeds 1-5 (rows per seed 42 / 42 / 35 / 35 / 42); the variance and composition checks each run once per row (composition on cells and on non-cell droplets: 196 + 196 tests). Exception (2) is the only composition failure in 196 group B rows (reason column: P(>= 1 in ~392 tests) = 0.32).

Source: analysis/checks/04k_known_exceptions.csv (value, limit, reason); row counts from the 04k per-row CSVs; policy in docs/phase4_design.md section 11 and the decision log, 2026-10-05.

### 3.4 Pre-specified var_z chi-square
| rows | N | sum_var_z2 | p_upper | mean_z | sd_z |
|---|---|---|---|---|---|
| All (pre-specified) | 196 | 218.5 | 0.1294 | -0.003 | 1.059 |
| c1 (exploratory) | 84 | 116.5 | 0.011 | 0.086 | 1.181 |
| c6 (exploratory) | 112 | 102 | 0.7403 | -0.069 | 0.956 |

Source: recomputed here from var_z in the 04k per-row CSVs (as stored, 2 decimals); The decision log (2026-10-05) records All: N 196, sum 218.5, p 0.130 (rule: investigate if p < 0.01) - same rule and inputs.

### 3.5 Null (native data, method none, 10 splits x 4 types)
- Runs with any call at FDR 0.05: 1 of 40 (pass rule: <= 2 pass, 3-4 review, >= 5 fail) -> PASS.
- By pool 24 allocation: heavy group is B in 20 runs (1 with calls), A in 20 runs (0 with calls).
- Calls: 1 in total; up in the pool-24-heavy group 0; r_native >= 10: 0; Hb: 0. Recurring genes (called in >= 2 runs): 0.

| split | celltype | symbol | logFC | FDR | up_in_pool24_heavy | pool24_heavy_is_B | r_native |
|---|---|---|---|---|---|---|---|
| 9 | Surface ectoderm | Acta1 | -1.771871 | 0.02185551 | FALSE | TRUE | 0.5697982 |

- p-value histograms: first bin (p < 0.05) holds 0.042-0.047 of p-values per type (uniform 0.050); results/04_null/pvalue_hist.png.

Source: results/04_null/runs.csv (n_calls, pool24_heavy_is_B), calls.csv, summary.txt (pass rule, histograms, recurrence).

### 3.6 Uncontaminated recovery criteria (f = 0, planted DE, method none; 5 seeds x 4 types)
| criterion | value | verdict |
|---|---|---|
| 1 mean observed FDP <= 0.05 | 0.0329 (per run 0.000-0.091; pooled 0.0337 = 75 / 2224) | PASS |
| 2 recovery strictly increasing 0.5 < 1 < 2 in every type | TRUE in all 4 types | PASS |
| 3 recovery at \|log2FC\| 2 >= 0.80 (power) | 0.995-1.000 per type | PASS |
| 4 max \|median directional bias\| <= 0.10 | 0.025 | PASS |
| 5 no wrong-direction calls | 0 | PASS |

- Recovery by |log2FC| (pooled, by type): 0.383-0.500 at 0.5, 0.938-0.960 at 1, 0.995-1.000 at 2.

Source: results/04_recovery/summary.txt, section 'Criteria' (lines 466-475) and 'Recovery by type and |log2FC|'; recovery.csv, bias.csv.

## 4. Primary results (c = 6)

### 4.1 T1 class B false positives without Hb, excess over own f0
| method | f0 | c6_f0.02 | c6_f0.05 | c6_f0.10 | c6_f0.20 |
|---|---|---|---|---|---|
| None | 0.0 [0.0, 0.0] n5 | 43.4 [37.0, 51.0] n5 | 155.0 [138.0, 168.0] n5 | 314.6 [296.0, 339.0] n5 | 363.8 [351.0, 382.0] n5 |
| OSCA 10% filter | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 |
| OSCA control genes | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 |
| OSCA subtraction | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.2 [0.0, 1.0] n5 | 0.0 [0.0, 0.0] n5 | -0.2 [-1.0, 0.0] n5 |
| SoupX automatic | 0.0 [0.0, 0.0] n5 | -0.4 [-1.0, 0.0] n5 | 0.2 [-1.0, 1.0] n5 | 1.6 [0.0, 3.0] n5 | 4.6 [0.0, 11.0] n5 |
| SoupX marker-guided | 0.0 [0.0, 0.0] n5 | -0.2 [-1.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 1.0 [0.0, 2.0] n5 | 1.2 [-1.0, 3.0] n5 |
| DecontX | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.4 [0.0, 1.0] n5 | 1.4 [0.0, 5.0] n5 |

Source: results/04_grid/summary/primary/stats.csv, metric B_FP_noHb_excess (also summary.txt T1).

### 4.2 False-positive rate gradient: class B vs C-pool unplanted vs other nulls (share of genes in the class called)
| class | method | f0 | c6_f0.02 | c6_f0.05 | c6_f0.10 | c6_f0.20 |
|---|---|---|---|---|---|---|
| class B (r >= 10) rate | None | 0.0005 [0.0000, 0.0026] n5 | 0.1400 [0.1125, 0.1640] n5 | 0.4424 [0.4041, 0.4868] n5 | 0.8657 [0.8264, 0.9242] n5 | 0.9943 [0.9770, 1.0000] n5 |
| class B (r >= 10) rate | OSCA 10% filter | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 |
| class B (r >= 10) rate | OSCA control genes | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 |
| class B (r >= 10) rate | OSCA subtraction | 0.0005 [0.0000, 0.0026] n5 | 0.0005 [0.0000, 0.0026] n5 | 0.0021 [0.0000, 0.0053] n5 | 0.0005 [0.0000, 0.0026] n5 | 0.0005 [0.0000, 0.0026] n5 |
| class B (r >= 10) rate | SoupX automatic | 0.0016 [0.0000, 0.0053] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0015 [0.0000, 0.0026] n5 | 0.0051 [0.0025, 0.0079] n5 | 0.0130 [0.0025, 0.0317] n5 |
| class B (r >= 10) rate | SoupX marker-guided | 0.0005 [0.0000, 0.0026] n5 | 0.0005 [0.0000, 0.0026] n5 | 0.0021 [0.0000, 0.0051] n5 | 0.0046 [0.0025, 0.0079] n5 | 0.0060 [0.0000, 0.0147] n5 |
| class B (r >= 10) rate | DecontX | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0010 [0.0000, 0.0026] n5 | 0.0036 [0.0000, 0.0131] n5 |
| C-pool unplanted (3 <= r < 10) rate | None | 0.0000 [0.0000, 0.0000] n5 | 0.0030 [0.0000, 0.0152] n5 | 0.0436 [0.0000, 0.0758] n5 | 0.4393 [0.2857, 0.6061] n5 | 0.9249 [0.8776, 0.9811] n5 |
| C-pool unplanted (3 <= r < 10) rate | OSCA 10% filter | 0.0000 [0.0000, 0.0000] n5 | 0.0030 [0.0000, 0.0152] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 |
| C-pool unplanted (3 <= r < 10) rate | OSCA control genes | 0.0000 [0.0000, 0.0000] n5 | 0.0030 [0.0000, 0.0152] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 |
| C-pool unplanted (3 <= r < 10) rate | OSCA subtraction | 0.0033 [0.0000, 0.0164] n5 | 0.0033 [0.0000, 0.0164] n5 | 0.0033 [0.0000, 0.0164] n5 | 0.0033 [0.0000, 0.0164] n5 | 0.0000 [0.0000, 0.0000] n5 |
| C-pool unplanted (3 <= r < 10) rate | SoupX automatic | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0033 [0.0000, 0.0164] n5 |
| C-pool unplanted (3 <= r < 10) rate | SoupX marker-guided | 0.0033 [0.0000, 0.0164] n5 | 0.0030 [0.0000, 0.0152] n5 | 0.0063 [0.0000, 0.0164] n5 | 0.0033 [0.0000, 0.0164] n5 | 0.0000 [0.0000, 0.0000] n5 |
| C-pool unplanted (3 <= r < 10) rate | DecontX | 0.0000 [0.0000, 0.0000] n5 | 0.0000 [0.0000, 0.0000] n5 | 0.0030 [0.0000, 0.0152] n5 | 0.0030 [0.0000, 0.0152] n5 | 0.0030 [0.0000, 0.0152] n5 |
| other null rate | None | 0.00013 [0.00005, 0.00027] n5 | 0.00013 [0.00006, 0.00030] n5 | 0.00019 [0.00009, 0.00032] n5 | 0.00074 [0.00044, 0.00104] n5 | 0.00655 [0.00415, 0.00883] n5 |
| other null rate | OSCA 10% filter | 0.00011 [0.00003, 0.00027] n5 | 0.00011 [0.00003, 0.00027] n5 | 0.00014 [0.00002, 0.00027] n5 | 0.00020 [0.00005, 0.00033] n5 | 0.00141 [0.00064, 0.00230] n5 |
| other null rate | OSCA control genes | 0.00011 [0.00003, 0.00027] n5 | 0.00010 [0.00001, 0.00025] n5 | 0.00012 [0.00001, 0.00024] n5 | 0.00015 [0.00001, 0.00026] n5 | 0.00129 [0.00058, 0.00215] n5 |
| other null rate | OSCA subtraction | 0.00012 [0.00004, 0.00022] n5 | 0.00008 [0.00003, 0.00014] n5 | 0.00009 [0.00002, 0.00015] n5 | 0.00008 [0.00003, 0.00014] n5 | 0.00007 [0.00003, 0.00013] n5 |
| other null rate | SoupX automatic | 0.00012 [0.00003, 0.00027] n5 | 0.00010 [0.00003, 0.00025] n5 | 0.00011 [0.00003, 0.00021] n5 | 0.00009 [0.00002, 0.00019] n5 | 0.00009 [0.00003, 0.00016] n5 |
| other null rate | SoupX marker-guided | 0.00012 [0.00004, 0.00025] n5 | 0.00007 [0.00002, 0.00013] n5 | 0.00007 [0.00001, 0.00012] n5 | 0.00008 [0.00003, 0.00013] n5 | 0.00009 [0.00003, 0.00019] n5 |
| other null rate | DecontX | 0.00010 [0.00003, 0.00022] n5 | 0.00010 [0.00004, 0.00022] n5 | 0.00010 [0.00004, 0.00025] n5 | 0.00009 [0.00004, 0.00020] n5 | 0.00009 [0.00003, 0.00015] n5 |

Source: results/04_grid/summary/primary/stats.csv, metrics B_FP_rate (with Hb), Cpool_FP_rate, null_FP_rate (rates, not excesses; no excess is stored for these classes).

### 4.3 T2 class C recovery
| method | f0 | c6_f0.02 | c6_f0.05 | c6_f0.10 | c6_f0.20 |
|---|---|---|---|---|---|
| None | 0.774 [0.750, 0.807] n5 | 0.747 [0.729, 0.764] n5 | 0.700 [0.686, 0.714] n5 | 0.613 [0.586, 0.650] n5 | 0.514 [0.507, 0.521] n5 |
| OSCA 10% filter | 0.209 [0.186, 0.229] n5 | 0.057 [0.021, 0.079] n5 | 0.001 [0.000, 0.007] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| OSCA control genes | 0.123 [0.100, 0.143] n5 | 0.004 [0.000, 0.007] n5 | 0.001 [0.000, 0.007] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| OSCA subtraction | 0.640 [0.614, 0.700] n5 | 0.471 [0.400, 0.564] n5 | 0.501 [0.436, 0.571] n5 | 0.473 [0.386, 0.536] n5 | 0.463 [0.364, 0.564] n5 |
| SoupX automatic | 0.749 [0.736, 0.757] n5 | 0.731 [0.700, 0.743] n5 | 0.716 [0.693, 0.743] n5 | 0.686 [0.671, 0.707] n5 | 0.581 [0.564, 0.621] n5 |
| SoupX marker-guided | 0.749 [0.729, 0.771] n5 | 0.474 [0.393, 0.579] n5 | 0.500 [0.450, 0.550] n5 | 0.451 [0.407, 0.507] n5 | 0.433 [0.393, 0.514] n5 |
| DecontX | 0.520 [0.464, 0.586] n5 | 0.521 [0.479, 0.564] n5 | 0.501 [0.421, 0.564] n5 | 0.474 [0.421, 0.564] n5 | 0.459 [0.400, 0.514] n5 |

Source: results/04_grid/summary/primary/stats.csv, metric C_recovery.

### 4.4 T2 class C recovery by direction (up / down in group B)
| direction | method | f0 | c6_f0.02 | c6_f0.05 | c6_f0.10 | c6_f0.20 |
|---|---|---|---|---|---|---|
| up | None | 0.786 [0.708, 0.833] n5 | 0.858 [0.819, 0.889] n5 | 0.947 [0.903, 0.972] n5 | 0.986 [0.958, 1.000] n5 | 0.997 [0.986, 1.000] n5 |
| up | OSCA 10% filter | 0.203 [0.181, 0.250] n5 | 0.081 [0.028, 0.139] n5 | 0.003 [0.000, 0.014] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| up | OSCA control genes | 0.119 [0.097, 0.153] n5 | 0.006 [0.000, 0.014] n5 | 0.003 [0.000, 0.014] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| up | OSCA subtraction | 0.608 [0.556, 0.694] n5 | 0.472 [0.347, 0.569] n5 | 0.511 [0.417, 0.583] n5 | 0.494 [0.444, 0.556] n5 | 0.494 [0.431, 0.597] n5 |
| up | SoupX automatic | 0.747 [0.667, 0.819] n5 | 0.736 [0.681, 0.806] n5 | 0.728 [0.625, 0.792] n5 | 0.725 [0.653, 0.792] n5 | 0.697 [0.625, 0.722] n5 |
| up | SoupX marker-guided | 0.756 [0.681, 0.833] n5 | 0.472 [0.375, 0.583] n5 | 0.506 [0.431, 0.569] n5 | 0.478 [0.389, 0.556] n5 | 0.475 [0.375, 0.556] n5 |
| up | DecontX | 0.511 [0.431, 0.569] n5 | 0.550 [0.486, 0.639] n5 | 0.567 [0.486, 0.681] n5 | 0.564 [0.472, 0.694] n5 | 0.594 [0.514, 0.708] n5 |
| down | None | 0.762 [0.662, 0.838] n5 | 0.629 [0.574, 0.676] n5 | 0.438 [0.382, 0.471] n5 | 0.218 [0.176, 0.279] n5 | 0.003 [0.000, 0.015] n5 |
| down | OSCA 10% filter | 0.215 [0.162, 0.265] n5 | 0.032 [0.015, 0.059] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| down | OSCA control genes | 0.126 [0.088, 0.162] n5 | 0.003 [0.000, 0.015] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| down | OSCA subtraction | 0.674 [0.529, 0.794] n5 | 0.471 [0.338, 0.559] n5 | 0.491 [0.397, 0.574] n5 | 0.450 [0.294, 0.559] n5 | 0.429 [0.279, 0.529] n5 |
| down | SoupX automatic | 0.750 [0.691, 0.824] n5 | 0.726 [0.647, 0.809] n5 | 0.703 [0.662, 0.765] n5 | 0.644 [0.559, 0.721] n5 | 0.459 [0.397, 0.529] n5 |
| down | SoupX marker-guided | 0.741 [0.647, 0.824] n5 | 0.476 [0.412, 0.574] n5 | 0.494 [0.471, 0.529] n5 | 0.424 [0.368, 0.471] n5 | 0.388 [0.353, 0.471] n5 |
| down | DecontX | 0.529 [0.471, 0.603] n5 | 0.491 [0.441, 0.544] n5 | 0.432 [0.353, 0.500] n5 | 0.379 [0.324, 0.426] n5 | 0.315 [0.265, 0.368] n5 |

Source: results/04_methods/seed<k>/planted_genes.csv (class C rows; recovered = called with the planted sign), recovery per seed = mean over the seed's class C genes in the 4 types, then mean [min, max] over seeds - **post hoc, descriptive**. By |log2FC| x direction the grid's own values are in results/04_grid/summary/primary/stats.csv (C_recovery_up_0.5 ... C_recovery_down_2).

## 5. Secondary results

### 5a FDP at FDR 0.01 / 0.05 / 0.10 (pooled over types per seed; seed mean [min, max]); FDP_pooled_seeds_05 = pooled over types and seeds
| metric | method | f0 | c6_f0.02 | c6_f0.05 | c6_f0.10 | c6_f0.20 | c1_f0.02 | c1_f0.05 | c1_f0.10 |
|---|---|---|---|---|---|---|---|---|---|
| FDP_pooled_01 | None | 0.007 [0.000, 0.013] n5 | 0.088 [0.068, 0.100] n5 | 0.259 [0.228, 0.281] n5 | 0.477 [0.447, 0.496] n5 | 0.683 [0.657, 0.703] n5 | 0.085 [0.058, 0.109] n5 | 0.267 [0.240, 0.290] n5 | 0.477 [0.457, 0.499] n5 |
| FDP_pooled_01 | OSCA 10% filter | 0.008 [0.000, 0.016] n5 | 0.007 [0.000, 0.019] n5 | 0.010 [0.000, 0.019] n5 | 0.021 [0.006, 0.032] n5 | 0.375 [0.148, 0.562] n5 | 0.008 [0.000, 0.017] n5 | 0.014 [0.005, 0.025] n5 | 0.008 [0.006, 0.011] n2 F:1,2,5 |
| FDP_pooled_01 | OSCA control genes | 0.009 [0.000, 0.019] n5 | 0.012 [0.000, 0.041] n5 | 0.017 [0.000, 0.051] n5 | 0.035 [0.010, 0.093] n5 | 0.455 [0.276, 0.625] n5 | 0.007 [0.000, 0.020] n5 | 0.014 [0.004, 0.024] n5 | 0.009 [0.007, 0.011] n2 F:1,2,5 |
| FDP_pooled_01 | OSCA subtraction | 0.006 [0.003, 0.013] n5 | 0.005 [0.000, 0.012] n5 | 0.007 [0.000, 0.017] n5 | 0.004 [0.000, 0.015] n5 | 0.005 [0.000, 0.012] n5 | 0.012 [0.008, 0.019] n5 | 0.010 [0.003, 0.016] n5 | 0.009 [0.003, 0.016] n2 F:1,2,5 |
| FDP_pooled_01 | SoupX automatic | 0.005 [0.000, 0.010] n5 | 0.004 [0.000, 0.008] n5 | 0.005 [0.000, 0.011] n5 | 0.007 [0.003, 0.011] n5 | 0.010 [0.000, 0.022] n5 | 0.013 [0.005, 0.031] n5 | 0.016 [0.008, 0.023] n5 | 0.019 [0.016, 0.021] n2 F:1,2,5 |
| FDP_pooled_01 | SoupX marker-guided | 0.007 [0.000, 0.013] n5 | 0.006 [0.000, 0.013] n5 | 0.008 [0.000, 0.017] n5 | 0.008 [0.003, 0.015] n5 | 0.009 [0.003, 0.016] n5 | 0.012 [0.005, 0.013] n5 | 0.011 [0.008, 0.018] n5 | 0.011 [0.003, 0.019] n2 F:1,2,5 |
| FDP_pooled_01 | DecontX | 0.003 [0.000, 0.008] n5 | 0.006 [0.000, 0.011] n5 | 0.007 [0.000, 0.014] n5 | 0.008 [0.003, 0.011] n5 | 0.009 [0.003, 0.014] n5 | 0.020 [0.009, 0.035] n5 | 0.027 [0.017, 0.040] n5 | 0.031 [0.017, 0.051] n5 |
| FDP_pooled_05 | None | 0.033 [0.014, 0.069] n5 | 0.140 [0.104, 0.186] n5 | 0.318 [0.277, 0.347] n5 | 0.520 [0.480, 0.564] n5 | 0.749 [0.697, 0.792] n5 | 0.141 [0.091, 0.182] n5 | 0.320 [0.283, 0.352] n5 | 0.520 [0.483, 0.550] n5 |
| FDP_pooled_05 | OSCA 10% filter | 0.036 [0.009, 0.082] n5 | 0.042 [0.010, 0.099] n5 | 0.060 [0.008, 0.115] n5 | 0.121 [0.031, 0.197] n5 | 0.741 [0.543, 0.882] n5 | 0.040 [0.009, 0.088] n5 | 0.057 [0.014, 0.111] n5 | 0.065 [0.023, 0.106] n2 F:1,2,5 |
| FDP_pooled_05 | OSCA control genes | 0.040 [0.010, 0.092] n5 | 0.055 [0.009, 0.117] n5 | 0.082 [0.009, 0.135] n5 | 0.155 [0.014, 0.234] n5 | 0.801 [0.694, 0.903] n5 | 0.040 [0.010, 0.089] n5 | 0.057 [0.016, 0.107] n5 | 0.059 [0.016, 0.101] n2 F:1,2,5 |
| FDP_pooled_05 | OSCA subtraction | 0.032 [0.012, 0.059] n5 | 0.026 [0.008, 0.039] n5 | 0.028 [0.005, 0.048] n5 | 0.024 [0.011, 0.040] n5 | 0.023 [0.008, 0.037] n5 | 0.043 [0.019, 0.074] n5 | 0.038 [0.017, 0.073] n5 | 0.032 [0.019, 0.044] n2 F:1,2,5 |
| FDP_pooled_05 | SoupX automatic | 0.032 [0.007, 0.069] n5 | 0.027 [0.007, 0.063] n5 | 0.030 [0.009, 0.053] n5 | 0.030 [0.010, 0.052] n5 | 0.038 [0.018, 0.076] n5 | 0.047 [0.021, 0.094] n5 | 0.045 [0.019, 0.098] n5 | 0.039 [0.032, 0.047] n2 F:1,2,5 |
| FDP_pooled_05 | SoupX marker-guided | 0.031 [0.012, 0.063] n5 | 0.022 [0.006, 0.040] n5 | 0.023 [0.003, 0.040] n5 | 0.030 [0.011, 0.044] n5 | 0.035 [0.011, 0.064] n5 | 0.036 [0.016, 0.059] n5 | 0.036 [0.016, 0.061] n5 | 0.030 [0.019, 0.042] n2 F:1,2,5 |
| FDP_pooled_05 | DecontX | 0.027 [0.010, 0.061] n5 | 0.028 [0.013, 0.061] n5 | 0.030 [0.013, 0.069] n5 | 0.028 [0.016, 0.057] n5 | 0.030 [0.011, 0.049] n5 | 0.046 [0.024, 0.086] n5 | 0.053 [0.032, 0.092] n5 | 0.060 [0.034, 0.111] n5 |
| FDP_pooled_10 | None | 0.063 [0.022, 0.130] n5 | 0.182 [0.136, 0.249] n5 | 0.363 [0.309, 0.424] n5 | 0.563 [0.499, 0.621] n5 | 0.797 [0.737, 0.846] n5 | 0.181 [0.122, 0.251] n5 | 0.361 [0.309, 0.414] n5 | 0.561 [0.502, 0.610] n5 |
| FDP_pooled_10 | OSCA 10% filter | 0.068 [0.016, 0.149] n5 | 0.086 [0.025, 0.180] n5 | 0.124 [0.029, 0.245] n5 | 0.280 [0.086, 0.432] n5 | 0.846 [0.702, 0.932] n5 | 0.081 [0.022, 0.174] n5 | 0.118 [0.027, 0.226] n5 | 0.155 [0.089, 0.222] n2 F:1,2,5 |
| FDP_pooled_10 | OSCA control genes | 0.075 [0.018, 0.162] n5 | 0.118 [0.044, 0.213] n5 | 0.158 [0.024, 0.287] n5 | 0.357 [0.128, 0.505] n5 | 0.884 [0.813, 0.944] n5 | 0.081 [0.022, 0.175] n5 | 0.118 [0.030, 0.220] n5 | 0.153 [0.090, 0.217] n2 F:1,2,5 |
| FDP_pooled_10 | OSCA subtraction | 0.058 [0.016, 0.130] n5 | 0.051 [0.020, 0.085] n5 | 0.057 [0.015, 0.095] n5 | 0.052 [0.017, 0.080] n5 | 0.047 [0.013, 0.092] n5 | 0.069 [0.033, 0.139] n5 | 0.070 [0.027, 0.142] n5 | 0.051 [0.040, 0.061] n2 F:1,2,5 |
| FDP_pooled_10 | SoupX automatic | 0.061 [0.009, 0.129] n5 | 0.059 [0.018, 0.120] n5 | 0.059 [0.018, 0.125] n5 | 0.059 [0.022, 0.106] n5 | 0.065 [0.030, 0.107] n5 | 0.076 [0.029, 0.153] n5 | 0.077 [0.029, 0.151] n5 | 0.062 [0.044, 0.081] n2 F:1,2,5 |
| FDP_pooled_10 | SoupX marker-guided | 0.058 [0.011, 0.131] n5 | 0.055 [0.025, 0.098] n5 | 0.057 [0.022, 0.104] n5 | 0.054 [0.018, 0.093] n5 | 0.061 [0.030, 0.115] n5 | 0.071 [0.026, 0.131] n5 | 0.065 [0.029, 0.125] n5 | 0.059 [0.041, 0.077] n2 F:1,2,5 |
| FDP_pooled_10 | DecontX | 0.047 [0.014, 0.106] n5 | 0.053 [0.014, 0.123] n5 | 0.055 [0.019, 0.117] n5 | 0.054 [0.019, 0.117] n5 | 0.062 [0.015, 0.136] n5 | 0.075 [0.032, 0.161] n5 | 0.088 [0.036, 0.166] n5 | 0.096 [0.043, 0.188] n5 |
| FDP_pooled_seeds_05 | None | 0.034 (n 5) | 0.141 (n 5) | 0.319 (n 5) | 0.522 (n 5) | 0.754 (n 5) | 0.142 (n 5) | 0.321 (n 5) | 0.521 (n 5) |
| FDP_pooled_seeds_05 | OSCA 10% filter | 0.037 (n 5) | 0.043 (n 5) | 0.061 (n 5) | 0.120 (n 5) | 0.772 (n 5) | 0.040 (n 5) | 0.058 (n 5) | 0.066 (n 2) F:1,2,5 |
| FDP_pooled_seeds_05 | OSCA control genes | 0.041 (n 5) | 0.062 (n 5) | 0.085 (n 5) | 0.160 (n 5) | 0.826 (n 5) | 0.042 (n 5) | 0.059 (n 5) | 0.064 (n 2) F:1,2,5 |
| FDP_pooled_seeds_05 | OSCA subtraction | 0.033 (n 5) | 0.026 (n 5) | 0.028 (n 5) | 0.025 (n 5) | 0.023 (n 5) | 0.043 (n 5) | 0.039 (n 5) | 0.032 (n 2) F:1,2,5 |
| FDP_pooled_seeds_05 | SoupX automatic | 0.033 (n 5) | 0.027 (n 5) | 0.030 (n 5) | 0.030 (n 5) | 0.039 (n 5) | 0.048 (n 5) | 0.046 (n 5) | 0.039 (n 2) F:1,2,5 |
| FDP_pooled_seeds_05 | SoupX marker-guided | 0.032 (n 5) | 0.022 (n 5) | 0.023 (n 5) | 0.030 (n 5) | 0.035 (n 5) | 0.036 (n 5) | 0.036 (n 5) | 0.030 (n 2) F:1,2,5 |
| FDP_pooled_seeds_05 | DecontX | 0.028 (n 5) | 0.028 (n 5) | 0.030 (n 5) | 0.029 (n 5) | 0.030 (n 5) | 0.047 (n 5) | 0.054 (n 5) | 0.061 (n 5) |

Source: results/04_grid/summary/primary/stats.csv, metrics FDP_pooled_01 / _05 / _10 and FDP_pooled_seeds_05 (single pooled value, no range). Note: for the OSCA filters at c6_f0.20, the value pooled over seeds (FDP_pooled_seeds_05) is 0.772 / 0.826; the seed mean of FDP_pooled_05, used in the report, is 0.741 / 0.801.

### 5b False calls by class, c6_f0.10 (mean [min, max] per seed, summed over the 4 types) - **post hoc, descriptive**
| category | None | OSCA 10% filter | OSCA control genes |
|---|---|---|---|
| class B (not Hb) | 314.6 [296, 339] | 0 | 0 |
| Hb (any class) | 24.4 [17, 28] | 0 | 0 |
| C-pool unplanted | 25.4 [14, 40] | 0 | 0 |
| other null, r >= 10 | 8.4 [4, 11] | 0 | 0 |
| other null, 3 <= r < 10 | 37.2 [31, 50] | 0 | 0 |
| other null, 1 <= r < 3 | 19.6 [11, 35] | 4.6 [2, 7] | 0.6 [0, 1] |
| other null, r < 1 | 20.6 [2, 37] | 19.0 [2, 34] | 16.4 [1, 29] |
| planted, wrong sign | 3.0 [1, 6] | 0 | 0 |
| TOTAL false calls | 453.2 | 23.6 | 17.0 |
| all calls | 868.4 | 196.0 | 106.4 |
| FDP (false / calls per seed, seed mean) | 0.520 | 0.121 | 0.155 |

### 5b False calls by class, c6_f0.20 (mean [min, max] per seed, summed over the 4 types) - **post hoc, descriptive**
| category | None | OSCA 10% filter | OSCA control genes |
|---|---|---|---|
| class B (not Hb) | 363.8 [351, 382] | 0 | 0 |
| Hb (any class) | 28.2 [22, 31] | 0 | 0 |
| C-pool unplanted | 52.4 [43, 63] | 0 | 0 |
| other null, r >= 10 | 105.4 [85, 121] | 0 | 0 |
| other null, 3 <= r < 10 | 224.0 [208, 238] | 0 | 0 |
| other null, 1 <= r < 3 | 241.8 [111, 406] | 0.2 [0, 1] | 0 |
| other null, r < 1 | 190.4 [78, 304] | 164.8 [75, 269] | 150.2 [68, 251] |
| planted, wrong sign | 23.8 [14, 27] | 0 | 0 |
| TOTAL false calls | 1229.8 | 165.0 | 150.2 |
| all calls | 1631.8 | 213.8 | 181.8 |
| FDP (false / calls per seed, seed mean) | 0.749 | 0.741 | 0.801 |

Categories are exclusive: planted genes first, then Hb (wide flag), then class B, C-pool unplanted, and the remaining other nulls by native r band (r = q_B,g / p_T,g from the seed plan; Inf counts as r >= 10). Other nulls with r >= 10 are genes failing the class B added-count rule (too little expected soup).

Source: data/intermediate/04_report/de_detail_seed<k>.rds (method none; keep_osca_filter / keep_osca_control masks; class, r_native, hb from plan.rds $classes) - **post hoc, descriptive**. Totals per seed equal false_calls in results/04_methods/seed<k>/scores_by_type.csv (verified in 04_report_de_detail.R).

### 5c Class A recovery and filter losses
| metric | method | f0 | c6_f0.02 | c6_f0.05 | c6_f0.10 | c6_f0.20 |
|---|---|---|---|---|---|---|
| A_recovery | None | 0.803 [0.795, 0.818] n5 | 0.807 [0.800, 0.818] n5 | 0.812 [0.807, 0.823] n5 | 0.824 [0.818, 0.828] n5 | 0.825 [0.815, 0.845] n5 |
| A_recovery | OSCA 10% filter | 0.784 [0.775, 0.797] n5 | 0.723 [0.698, 0.738] n5 | 0.615 [0.595, 0.640] n5 | 0.431 [0.360, 0.488] n5 | 0.122 [0.090, 0.158] n5 |
| A_recovery | OSCA control genes | 0.709 [0.685, 0.728] n5 | 0.441 [0.288, 0.565] n5 | 0.378 [0.225, 0.505] n5 | 0.224 [0.122, 0.318] n5 | 0.079 [0.065, 0.112] n5 |
| A_recovery | OSCA subtraction | 0.805 [0.797, 0.810] n5 | 0.754 [0.740, 0.782] n5 | 0.774 [0.760, 0.795] n5 | 0.760 [0.743, 0.770] n5 | 0.760 [0.733, 0.787] n5 |
| A_recovery | SoupX automatic | 0.806 [0.795, 0.820] n5 | 0.805 [0.797, 0.815] n5 | 0.802 [0.792, 0.810] n5 | 0.794 [0.782, 0.807] n5 | 0.776 [0.765, 0.797] n5 |
| A_recovery | SoupX marker-guided | 0.807 [0.800, 0.815] n5 | 0.747 [0.735, 0.767] n5 | 0.761 [0.750, 0.775] n5 | 0.747 [0.735, 0.752] n5 | 0.738 [0.730, 0.748] n5 |
| A_recovery | DecontX | 0.804 [0.795, 0.818] n5 | 0.798 [0.792, 0.807] n5 | 0.797 [0.785, 0.807] n5 | 0.793 [0.782, 0.805] n5 | 0.783 [0.767, 0.795] n5 |
| filt_planted (planted A + C removed, count) | None | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 |
| filt_planted (planted A + C removed, count) | OSCA 10% filter | 105.4 [96.0, 114.0] n5 | 161.2 [153.0, 173.0] n5 | 220.4 [214.0, 228.0] n5 | 306.2 [278.0, 344.0] n5 | 469.6 [455.0, 486.0] n5 |
| filt_planted (planted A + C removed, count) | OSCA control genes | 152.2 [144.0, 157.0] n5 | 297.2 [242.0, 381.0] n5 | 330.2 [267.0, 400.0] n5 | 414.4 [360.0, 464.0] n5 | 492.2 [478.0, 499.0] n5 |
| filt_planted (planted A + C removed, count) | OSCA subtraction | 1.6 [1.0, 2.0] n5 | 3.0 [1.0, 8.0] n5 | 2.4 [0.0, 8.0] n5 | 2.2 [0.0, 8.0] n5 | 2.4 [1.0, 7.0] n5 |
| filt_planted (planted A + C removed, count) | SoupX automatic | 0.4 [0.0, 1.0] n5 | 0.6 [0.0, 2.0] n5 | 0.6 [0.0, 2.0] n5 | 0.8 [0.0, 2.0] n5 | 0.6 [0.0, 2.0] n5 |
| filt_planted (planted A + C removed, count) | SoupX marker-guided | 0.6 [0.0, 2.0] n5 | 2.6 [0.0, 9.0] n5 | 2.6 [0.0, 8.0] n5 | 2.8 [0.0, 10.0] n5 | 2.8 [0.0, 10.0] n5 |
| filt_planted (planted A + C removed, count) | DecontX | 20.6 [18.0, 23.0] n5 | 17.8 [12.0, 24.0] n5 | 16.4 [10.0, 23.0] n5 | 15.4 [8.0, 22.0] n5 | 13.2 [8.0, 20.0] n5 |
| filt_osca_B (class B removed by OSCA filter, count) | None | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 |
| filt_osca_B (class B removed by OSCA filter, count) | OSCA 10% filter | 181.6 [178.0, 185.0] n5 | 246.2 [235.0, 252.0] n5 | 302.0 [283.0, 314.0] n5 | 365.0 [343.0, 383.0] n5 | 391.0 [378.0, 409.0] n5 |
| filt_osca_B (class B removed by OSCA filter, count) | OSCA control genes | 186.2 [182.0, 191.0] n5 | 246.2 [235.0, 252.0] n5 | 302.0 [283.0, 314.0] n5 | 365.0 [343.0, 383.0] n5 | 391.0 [378.0, 409.0] n5 |
| filt_osca_B (class B removed by OSCA filter, count) | OSCA subtraction | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 |
| filt_osca_B (class B removed by OSCA filter, count) | SoupX automatic | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 |
| filt_osca_B (class B removed by OSCA filter, count) | SoupX marker-guided | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 |
| filt_osca_B (class B removed by OSCA filter, count) | DecontX | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 |
| filt_expr_B (class B removed by filterByExpr, count) | None | 201.8 [184.0, 221.0] n5 | 144.8 [131.0, 161.0] n5 | 89.0 [79.0, 102.0] n5 | 26.0 [13.0, 38.0] n5 | 0.0 [0.0, 0.0] n5 |
| filt_expr_B (class B removed by filterByExpr, count) | OSCA 10% filter | 201.8 [184.0, 221.0] n5 | 144.8 [131.0, 161.0] n5 | 89.0 [79.0, 102.0] n5 | 26.0 [13.0, 38.0] n5 | 0.0 [0.0, 0.0] n5 |
| filt_expr_B (class B removed by filterByExpr, count) | OSCA control genes | 201.8 [184.0, 221.0] n5 | 144.8 [131.0, 161.0] n5 | 89.0 [79.0, 102.0] n5 | 26.0 [13.0, 38.0] n5 | 0.0 [0.0, 0.0] n5 |
| filt_expr_B (class B removed by filterByExpr, count) | OSCA subtraction | 310.2 [294.0, 329.0] n5 | 307.6 [287.0, 322.0] n5 | 299.8 [274.0, 314.0] n5 | 296.8 [273.0, 311.0] n5 | 293.0 [269.0, 313.0] n5 |
| filt_expr_B (class B removed by filterByExpr, count) | SoupX automatic | 296.2 [277.0, 314.0] n5 | 297.4 [287.0, 308.0] n5 | 294.4 [282.0, 312.0] n5 | 290.2 [277.0, 306.0] n5 | 278.0 [258.0, 299.0] n5 |
| filt_expr_B (class B removed by filterByExpr, count) | SoupX marker-guided | 311.0 [297.0, 331.0] n5 | 305.8 [284.0, 322.0] n5 | 296.6 [274.0, 311.0] n5 | 296.8 [275.0, 317.0] n5 | 292.0 [272.0, 316.0] n5 |
| filt_expr_B (class B removed by filterByExpr, count) | DecontX | 342.2 [327.0, 361.0] n5 | 341.0 [326.0, 358.0] n5 | 339.6 [325.0, 359.0] n5 | 336.2 [322.0, 356.0] n5 | 332.0 [316.0, 355.0] n5 |

Source: results/04_grid/summary/primary/stats.csv, metrics A_recovery, filt_planted, filt_osca_B, filt_expr_B.

### 5d Class C fold-change bias (median estimated - planted log2FC over kept class C genes), per seed
| scenario | method | n | mean | min | max | seeds | values | failed_seeds |
|---|---|---|---|---|---|---|---|---|
| f0 | none | 5 | 0.002 | -0.05 | 0.036 | 1,2,3,4,5 | 0.027, 0.006, -0.010, -0.050, 0.036 |  |
| c6_f0.02 | none | 5 | 0.163 | 0.118 | 0.191 | 1,2,3,4,5 | 0.180, 0.186, 0.138, 0.117, 0.191 |  |
| c6_f0.05 | none | 5 | 0.335 | 0.302 | 0.377 | 1,2,3,4,5 | 0.343, 0.350, 0.303, 0.302, 0.377 |  |
| c6_f0.10 | none | 5 | 0.591 | 0.57 | 0.608 | 1,2,3,4,5 | 0.597, 0.608, 0.570, 0.579, 0.603 |  |
| c6_f0.20 | none | 5 | 0.99 | 0.95 | 1.017 | 1,2,3,4,5 | 0.950, 0.990, 0.978, 1.013, 1.017 |  |
| c1_f0.02 | none | 5 | 0.158 | 0.11 | 0.185 | 1,2,3,4,5 | 0.170, 0.183, 0.143, 0.110, 0.185 |  |
| c1_f0.05 | none | 5 | 0.332 | 0.292 | 0.373 | 1,2,3,4,5 | 0.350, 0.348, 0.299, 0.292, 0.373 |  |
| c1_f0.10 | none | 5 | 0.583 | 0.566 | 0.605 | 1,2,3,4,5 | 0.581, 0.605, 0.566, 0.567, 0.596 |  |
| f0 | osca_filter | 5 | -0.003 | -0.062 | 0.04 | 1,2,3,4,5 | -0.025, 0.040, -0.004, -0.062, 0.037 |  |
| c6_f0.02 | osca_filter | 5 | 0.095 | 0.072 | 0.128 | 1,2,3,4,5 | 0.128, 0.072, 0.089, 0.098, 0.090 |  |
| c6_f0.05 | osca_filter | 2 | 0.476 | 0.408 | 0.544 | 3,4 | 0.544, 0.408 |  |
| c1_f0.02 | osca_filter | 5 | 0.098 | 0.08 | 0.124 | 1,2,3,4,5 | 0.124, 0.094, 0.080, 0.100, 0.089 |  |
| c1_f0.05 | osca_filter | 1 | 0.46 | 0.46 | 0.46 | 3 | 0.460 |  |
| c1_f0.10 | osca_filter | 0 |  |  |  |  |  | 1,2,5 |
| f0 | osca_control | 5 | -0.01 | -0.061 | 0.03 | 1,2,3,4,5 | -0.014, 0.029, -0.032, -0.061, 0.030 |  |
| c6_f0.02 | osca_control | 4 | 0.217 | 0.01 | 0.349 | 2,3,4,5 | 0.010, 0.249, 0.261, 0.349 |  |
| c6_f0.05 | osca_control | 1 | 0.544 | 0.544 | 0.544 | 3 | 0.544 |  |
| c1_f0.02 | osca_control | 5 | 0.095 | 0.059 | 0.124 | 1,2,3,4,5 | 0.124, 0.059, 0.087, 0.107, 0.099 |  |
| c1_f0.05 | osca_control | 1 | 0.46 | 0.46 | 0.46 | 3 | 0.460 |  |
| c1_f0.10 | osca_control | 0 |  |  |  |  |  | 1,2,5 |
| f0 | osca_subtract | 5 | -0.01 | -0.129 | 0.138 | 1,2,3,4,5 | 0.138, -0.032, -0.129, -0.030, 0.002 |  |
| c6_f0.02 | osca_subtract | 5 | -0.15 | -0.371 | -0.066 | 1,2,3,4,5 | -0.116, -0.080, -0.118, -0.371, -0.066 |  |
| c6_f0.05 | osca_subtract | 5 | -0.1 | -0.284 | -0.023 | 1,2,3,4,5 | -0.092, -0.023, -0.073, -0.284, -0.026 |  |
| c6_f0.10 | osca_subtract | 5 | -0.1 | -0.332 | 0.014 | 1,2,3,4,5 | -0.062, -0.024, -0.098, -0.332, 0.014 |  |
| c6_f0.20 | osca_subtract | 5 | -0.086 | -0.278 | -0.003 | 1,2,3,4,5 | -0.037, -0.003, -0.083, -0.278, -0.030 |  |
| c1_f0.02 | osca_subtract | 5 | 0.13 | 0.066 | 0.24 | 1,2,3,4,5 | 0.240, 0.150, 0.066, 0.068, 0.123 |  |
| c1_f0.05 | osca_subtract | 5 | 0.136 | 0.054 | 0.279 | 1,2,3,4,5 | 0.279, 0.141, 0.054, 0.055, 0.152 |  |
| c1_f0.10 | osca_subtract | 2 | 0.082 | 0.064 | 0.099 | 3,4 | 0.064, 0.099 | 1,2,5 |
| f0 | soupx_auto | 5 | 0.026 | -0.06 | 0.082 | 1,2,3,4,5 | 0.018, 0.060, 0.030, -0.060, 0.082 |  |
| c6_f0.02 | soupx_auto | 5 | 0.024 | -0.036 | 0.062 | 1,2,3,4,5 | 0.017, 0.062, 0.035, -0.036, 0.044 |  |
| c6_f0.05 | soupx_auto | 5 | 0.016 | -0.067 | 0.059 | 1,2,3,4,5 | 0.034, 0.059, 0.016, -0.067, 0.038 |  |
| c6_f0.10 | soupx_auto | 5 | 0.037 | -0.039 | 0.082 | 1,2,3,4,5 | 0.046, 0.082, 0.032, -0.039, 0.065 |  |
| c6_f0.20 | soupx_auto | 5 | 0.104 | 0.022 | 0.135 | 1,2,3,4,5 | 0.116, 0.135, 0.132, 0.022, 0.115 |  |
| c1_f0.02 | soupx_auto | 5 | -0.044 | -0.124 | 0.026 | 1,2,3,4,5 | -0.041, 0.004, -0.088, -0.124, 0.026 |  |
| c1_f0.05 | soupx_auto | 5 | -0.057 | -0.152 | 0.04 | 1,2,3,4,5 | -0.082, 0.040, -0.116, -0.152, 0.023 |  |
| c1_f0.10 | soupx_auto | 2 | -0.09 | -0.131 | -0.049 | 3,4 | -0.049, -0.131 | 1,2,5 |
| f0 | soupx_hb | 5 | 0.013 | -0.054 | 0.069 | 1,2,3,4,5 | 0.036, 0.052, -0.037, -0.054, 0.069 |  |
| c6_f0.02 | soupx_hb | 5 | -0.172 | -0.437 | -0.065 | 1,2,3,4,5 | -0.200, -0.071, -0.089, -0.437, -0.065 |  |
| c6_f0.05 | soupx_hb | 5 | -0.142 | -0.368 | -0.04 | 1,2,3,4,5 | -0.192, -0.040, -0.054, -0.368, -0.056 |  |
| c6_f0.10 | soupx_hb | 5 | -0.131 | -0.413 | 0.001 | 1,2,3,4,5 | -0.170, 0.001, -0.039, -0.413, -0.035 |  |
| c6_f0.20 | soupx_hb | 5 | -0.131 | -0.389 | 0.018 | 1,2,3,4,5 | -0.232, 0.018, -0.035, -0.389, -0.015 |  |
| c1_f0.02 | soupx_hb | 5 | 0.063 | -0.022 | 0.128 | 1,2,3,4,5 | 0.056, 0.128, 0.039, -0.022, 0.112 |  |
| c1_f0.05 | soupx_hb | 5 | 0.094 | 0.01 | 0.161 | 1,2,3,4,5 | 0.090, 0.161, 0.070, 0.010, 0.139 |  |
| c1_f0.10 | soupx_hb | 2 | 0.057 | 0.026 | 0.088 | 3,4 | 0.088, 0.026 | 1,2,5 |
| f0 | decontx | 5 | 0.03 | -0.088 | 0.08 | 1,2,3,4,5 | 0.041, 0.080, 0.038, -0.088, 0.078 |  |
| c6_f0.02 | decontx | 5 | 0.086 | -0.065 | 0.164 | 1,2,3,4,5 | 0.075, 0.152, 0.106, -0.065, 0.164 |  |
| c6_f0.05 | decontx | 5 | 0.13 | -0.005 | 0.229 | 1,2,3,4,5 | 0.099, 0.197, 0.128, -0.005, 0.229 |  |
| c6_f0.10 | decontx | 5 | 0.175 | 0.055 | 0.282 | 1,2,3,4,5 | 0.167, 0.201, 0.169, 0.055, 0.282 |  |
| c6_f0.20 | decontx | 5 | 0.258 | 0.154 | 0.34 | 1,2,3,4,5 | 0.264, 0.284, 0.246, 0.154, 0.340 |  |
| c1_f0.02 | decontx | 5 | 0.196 | 0.031 | 0.345 | 1,2,3,4,5 | 0.130, 0.345, 0.163, 0.031, 0.312 |  |
| c1_f0.05 | decontx | 5 | 0.202 | 0.032 | 0.327 | 1,2,3,4,5 | 0.136, 0.322, 0.192, 0.032, 0.327 |  |
| c1_f0.10 | decontx | 5 | 0.217 | 0.089 | 0.34 | 1,2,3,4,5 | 0.146, 0.340, 0.208, 0.089, 0.300 |  |

Source: results/04_grid/summary/primary/stats.csv, metric C_lfc_bias (columns seeds, values = per-seed values in seed order). OSCA filters: NaN where no class C gene is kept.

### 5e Rho gap vs planted
| set | method | c6_f0.02 | c6_f0.05 | c6_f0.10 | c6_f0.20 | c1_f0.02 | c1_f0.05 | c1_f0.10 |
|---|---|---|---|---|---|---|---|---|
| all samples, D - D(f0) - planted | SoupX automatic | 0.003 [0.002, 0.004] n5 | 0.003 [0.001, 0.005] n5 | 0.003 [0.002, 0.006] n5 | -0.000 [-0.004, 0.004] n5 | 0.000 [-0.002, 0.003] n5 | -0.002 [-0.005, 0.001] n5 | -0.006 [-0.008, -0.005] n2 F:1,2,5 |
| all samples, D - D(f0) - planted | SoupX marker-guided | 0.046 [0.025, 0.079] n5 | 0.036 [0.019, 0.064] n5 | 0.035 [0.017, 0.066] n5 | 0.031 [0.012, 0.061] n5 | -0.013 [-0.016, -0.010] n5 | -0.017 [-0.020, -0.014] n5 | -0.022 [-0.024, -0.019] n2 F:1,2,5 |
| all samples, D - D(f0) - planted | DecontX | 0.003 [-0.003, 0.008] n5 | -0.000 [-0.006, 0.006] n5 | -0.001 [-0.008, 0.006] n5 | -0.007 [-0.013, -0.001] n5 | -0.011 [-0.017, -0.001] n5 | -0.014 [-0.019, -0.003] n5 | -0.018 [-0.026, -0.006] n5 |
| without pool 24 (headline for marker-guided) | SoupX automatic | 0.002 [0.000, 0.003] n5 | 0.004 [0.002, 0.005] n5 | 0.001 [-0.002, 0.003] n5 | -0.005 [-0.007, -0.001] n5 | 0.001 [-0.001, 0.003] n5 | -0.001 [-0.003, 0.001] n5 | -0.005 [-0.006, -0.004] n2 F:1,2,5 |
| without pool 24 (headline for marker-guided) | SoupX marker-guided | -0.010 [-0.010, -0.009] n5 | -0.013 [-0.014, -0.012] n5 | -0.016 [-0.018, -0.015] n5 | -0.021 [-0.022, -0.019] n5 | -0.019 [-0.020, -0.018] n5 | -0.022 [-0.024, -0.021] n5 | -0.026 [-0.027, -0.026] n2 F:1,2,5 |
| without pool 24 (headline for marker-guided) | DecontX | 0.002 [-0.005, 0.008] n5 | -0.001 [-0.008, 0.007] n5 | -0.003 [-0.011, 0.006] n5 | -0.010 [-0.017, -0.002] n5 | -0.007 [-0.018, 0.004] n5 | -0.006 [-0.018, 0.005] n5 | -0.009 [-0.023, 0.003] n5 |
| planted gap, all samples | SoupX automatic | 0.020 [0.019, 0.021] n5 | 0.049 [0.047, 0.051] n5 | 0.098 [0.093, 0.101] n5 | 0.192 [0.183, 0.198] n5 | 0.021 [0.021, 0.022] n5 | 0.053 [0.052, 0.054] n5 | 0.105 [0.104, 0.106] n5 F:1,2,5 |
| planted gap, without pool 24 | SoupX automatic | 0.021 [0.021, 0.022] n5 | 0.053 [0.052, 0.054] n5 | 0.105 [0.104, 0.106] n5 | 0.205 [0.204, 0.207] n5 | 0.022 [0.022, 0.022] n5 | 0.054 [0.054, 0.054] n5 | 0.106 [0.106, 0.106] n2 F:1,2,5 |

Source: results/04_grid/summary/primary/stats.csv, metrics D0_err (= D - D(f0) - planted), D0_err_no_pool24, planted_gap, planted_gap_no_pool24 (summary.txt T5).

Pool 24 group B samples, SoupX marker-guided, rho(f) - rho(f0) vs own planted gap (per sample; all three rho methods in csv/5e_pool24_per_sample.csv):
| scenario | seed | sample | delta_rho | planted_gap | error |
|---|---|---|---|---|---|
| c6_f0.02 | 1 | 33 | 0.22159011 | 0.016 | 0.206 |
| c6_f0.02 | 1 | 34 | 0.22366675 | 0.015 | 0.208 |
| c6_f0.02 | 2 | 35 | 0.23639807 | 0.015 | 0.221 |
| c6_f0.02 | 3 | 34 | 0.22837929 | 0.015 | 0.213 |
| c6_f0.02 | 4 | 33 | 0.21932415 | 0.016 | 0.204 |
| c6_f0.02 | 4 | 34 | 0.23132846 | 0.015 | 0.216 |
| c6_f0.02 | 5 | 33 | 0.21715752 | 0.016 | 0.202 |
| c6_f0.05 | 1 | 33 | 0.2225169 | 0.039 | 0.184 |
| c6_f0.05 | 1 | 34 | 0.21383315 | 0.038 | 0.175 |
| c6_f0.05 | 2 | 35 | 0.22165471 | 0.038 | 0.184 |
| c6_f0.05 | 3 | 34 | 0.21271896 | 0.038 | 0.174 |
| c6_f0.05 | 4 | 33 | 0.22335771 | 0.039 | 0.185 |
| c6_f0.05 | 4 | 34 | 0.21089162 | 0.038 | 0.172 |
| c6_f0.05 | 5 | 33 | 0.22118398 | 0.039 | 0.182 |
| c6_f0.10 | 1 | 33 | 0.2677313 | 0.077 | 0.191 |
| c6_f0.10 | 1 | 34 | 0.2583332 | 0.076 | 0.182 |
| c6_f0.10 | 2 | 35 | 0.26876821 | 0.075 | 0.194 |
| c6_f0.10 | 3 | 34 | 0.25592651 | 0.076 | 0.18 |
| c6_f0.10 | 4 | 33 | 0.27053401 | 0.077 | 0.193 |
| c6_f0.10 | 4 | 34 | 0.25738726 | 0.076 | 0.181 |
| c6_f0.10 | 5 | 33 | 0.26959752 | 0.077 | 0.193 |
| c6_f0.20 | 1 | 33 | 0.33930634 | 0.153 | 0.187 |
| c6_f0.20 | 1 | 34 | 0.32672151 | 0.151 | 0.175 |
| c6_f0.20 | 2 | 35 | 0.34162457 | 0.149 | 0.193 |
| c6_f0.20 | 3 | 34 | 0.32926063 | 0.151 | 0.178 |
| c6_f0.20 | 4 | 33 | 0.33983252 | 0.153 | 0.187 |
| c6_f0.20 | 4 | 34 | 0.32748799 | 0.151 | 0.176 |
| c6_f0.20 | 5 | 33 | 0.33872653 | 0.153 | 0.186 |
| c1_f0.02 | 1 | 33 | 0.03152612 | 0.02 | 0.011 |
| c1_f0.02 | 1 | 34 | 0.01568006 | 0.02 | -0.005 |
| c1_f0.02 | 2 | 35 | 0.0236198 | 0.02 | 0.003 |
| c1_f0.02 | 3 | 34 | 0.01588372 | 0.02 | -0.005 |
| c1_f0.02 | 4 | 33 | 0.03165535 | 0.02 | 0.011 |
| c1_f0.02 | 4 | 34 | 0.01623169 | 0.02 | -0.004 |
| c1_f0.02 | 5 | 33 | 0.03121086 | 0.02 | 0.011 |
| c1_f0.05 | 1 | 33 | 0.05635541 | 0.051 | 0.006 |
| c1_f0.05 | 1 | 34 | 0.04008835 | 0.051 | -0.011 |
| c1_f0.05 | 2 | 35 | 0.05027489 | 0.051 | 0 |
| c1_f0.05 | 3 | 34 | 0.04083334 | 0.051 | -0.01 |
| c1_f0.05 | 4 | 33 | 0.05634776 | 0.051 | 0.006 |
| c1_f0.05 | 4 | 34 | 0.03988941 | 0.051 | -0.011 |
| c1_f0.05 | 5 | 33 | 0.05603602 | 0.051 | 0.005 |
| c1_f0.10 | 3 | 34 | 0.08474968 | 0.1 | -0.016 |
| c1_f0.10 | 4 | 33 | 0.09952769 | 0.101 | -0.001 |
| c1_f0.10 | 4 | 34 | 0.08500816 | 0.1 | -0.015 |

Source: results/04_methods/seed<k>/rho_per_sample.csv (pool24 = TRUE rows; delta_rho, planted_gap); error = delta_rho - planted_gap computed here (**post hoc, descriptive**).

SoupX f0 rho / implied native rho (c x t_j / median library; c = 1 implied) per sample and seed:
| seed | sample | group | pool | implied_rho | soupx_auto_rho | soupx_auto_ratio | soupx_hb_rho | soupx_hb_ratio | decontx_ratio |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 16 | A | 13 | 0.00183 | 0.018 | 9.82 | 0.0289 | 15.78 | 53.34 |
| 1 | 33 | B | 24 | 0.0376 | 0.065 | 1.73 | 0.0377 | 1 | 3.58 |
| 1 | 34 | B | 24 | 0.0382 | 0.064 | 1.68 | 0.0523 | 1.37 | 3.63 |
| 1 | 35 | A | 24 | 0.0397 | 0.076 | 1.91 | 0.0436 | 1.1 | 3.17 |
| 1 | 24 | B | 19 | 0.00221 | 0.018 | 8.15 | 0.0327 | 14.78 | 18.18 |
| 1 | 25 | A | 19 | 0.00268 | 0.018 | 6.72 | 0.0346 | 12.93 | 16.19 |
| 1 | 28 | B | 21 | 0.000941 | 0.016 | 17 | 0.0189 | 20.09 | 85.04 |
| 1 | 17 | B | 14 | 0.00288 | 0.018 | 6.25 | 0.0219 | 7.6 | 18.08 |
| 1 | 29 | A | 22 | 0.00688 | 0.027 | 3.92 | 0.03 | 4.36 | 10.9 |
| 1 | 36 | A | 25 | 0.00501 | 0.019 | 3.79 | 0.0282 | 5.62 | 15.74 |
| 1 | 37 | B | 26 | 0.00277 | 0.021 | 7.59 | 0.0247 | 8.93 | 17.19 |
| 2 | 16 | B | 13 | 0.00183 | 0.017 | 9.27 | 0.0289 | 15.78 | 53.37 |
| 2 | 33 | A | 24 | 0.0376 | 0.065 | 1.73 | 0.0377 | 1 | 3.55 |
| 2 | 34 | A | 24 | 0.0382 | 0.062 | 1.62 | 0.0523 | 1.37 | 3.59 |
| 2 | 35 | B | 24 | 0.0397 | 0.076 | 1.91 | 0.0436 | 1.1 | 3.19 |
| 2 | 24 | B | 19 | 0.00221 | 0.018 | 8.15 | 0.0326 | 14.78 | 18.59 |
| 2 | 25 | A | 19 | 0.00268 | 0.018 | 6.72 | 0.0347 | 12.94 | 16.27 |
| 2 | 28 | B | 21 | 0.000941 | 0.016 | 17 | 0.0189 | 20.07 | 85.34 |
| 2 | 17 | A | 14 | 0.00288 | 0.018 | 6.25 | 0.0219 | 7.59 | 18.41 |
| 2 | 29 | B | 22 | 0.00688 | 0.026 | 3.78 | 0.03 | 4.36 | 10.87 |
| 2 | 36 | B | 25 | 0.00501 | 0.019 | 3.79 | 0.0282 | 5.62 | 15.58 |
| 2 | 37 | A | 26 | 0.00277 | 0.021 | 7.59 | 0.0247 | 8.92 | 17.07 |
| 3 | 16 | B | 13 | 0.00183 | 0.019 | 10.36 | 0.0289 | 15.78 | 53.51 |
| 3 | 33 | A | 24 | 0.0376 | 0.065 | 1.73 | 0.0377 | 1 | 3.54 |
| 3 | 34 | B | 24 | 0.0382 | 0.063 | 1.65 | 0.0523 | 1.37 | 3.58 |
| 3 | 35 | A | 24 | 0.0397 | 0.075 | 1.89 | 0.0436 | 1.1 | 3.14 |
| 3 | 24 | B | 19 | 0.00221 | 0.018 | 8.15 | 0.0326 | 14.78 | 18.1 |
| 3 | 25 | A | 19 | 0.00268 | 0.018 | 6.72 | 0.0347 | 12.94 | 16.18 |
| 3 | 28 | A | 21 | 0.000941 | 0.016 | 17 | 0.0189 | 20.08 | 83.87 |
| 3 | 17 | A | 14 | 0.00288 | 0.018 | 6.25 | 0.0219 | 7.59 | 18.29 |
| 3 | 29 | A | 22 | 0.00688 | 0.027 | 3.92 | 0.03 | 4.36 | 10.83 |
| 3 | 36 | B | 25 | 0.00501 | 0.019 | 3.79 | 0.0282 | 5.62 | 15.73 |
| 3 | 37 | B | 26 | 0.00277 | 0.021 | 7.59 | 0.0247 | 8.92 | 17.49 |
| 4 | 16 | A | 13 | 0.00183 | 0.018 | 9.82 | 0.0289 | 15.78 | 53.31 |
| 4 | 33 | B | 24 | 0.0376 | 0.065 | 1.73 | 0.0377 | 1 | 3.57 |
| 4 | 34 | B | 24 | 0.0382 | 0.064 | 1.68 | 0.0523 | 1.37 | 3.54 |
| 4 | 35 | A | 24 | 0.0397 | 0.074 | 1.86 | 0.0436 | 1.1 | 3.17 |
| 4 | 24 | B | 19 | 0.00221 | 0.018 | 8.15 | 0.0327 | 14.79 | 18.26 |
| 4 | 25 | A | 19 | 0.00268 | 0.018 | 6.72 | 0.0346 | 12.93 | 16.28 |
| 4 | 28 | A | 21 | 0.000941 | 0.016 | 17 | 0.0189 | 20.07 | 86.24 |
| 4 | 17 | B | 14 | 0.00288 | 0.018 | 6.25 | 0.0219 | 7.59 | 18.2 |
| 4 | 29 | A | 22 | 0.00688 | 0.026 | 3.78 | 0.03 | 4.36 | 10.77 |
| 4 | 36 | B | 25 | 0.00501 | 0.019 | 3.79 | 0.0282 | 5.62 | 15.64 |
| 4 | 37 | A | 26 | 0.00277 | 0.021 | 7.59 | 0.0247 | 8.92 | 17.26 |
| 5 | 16 | B | 13 | 0.00183 | 0.018 | 9.82 | 0.0289 | 15.78 | 53.24 |
| 5 | 33 | B | 24 | 0.0376 | 0.065 | 1.73 | 0.0377 | 1 | 3.61 |
| 5 | 34 | A | 24 | 0.0382 | 0.064 | 1.68 | 0.0523 | 1.37 | 3.57 |
| 5 | 35 | A | 24 | 0.0397 | 0.076 | 1.91 | 0.0436 | 1.1 | 3.18 |
| 5 | 24 | A | 19 | 0.00221 | 0.018 | 8.15 | 0.0327 | 14.79 | 18.08 |
| 5 | 25 | B | 19 | 0.00268 | 0.018 | 6.72 | 0.0347 | 12.93 | 15.85 |
| 5 | 28 | B | 21 | 0.000941 | 0.016 | 17 | 0.0189 | 20.08 | 84.78 |
| 5 | 17 | A | 14 | 0.00288 | 0.018 | 6.25 | 0.0219 | 7.59 | 18.48 |
| 5 | 29 | A | 22 | 0.00688 | 0.026 | 3.78 | 0.03 | 4.36 | 10.79 |
| 5 | 36 | B | 25 | 0.00501 | 0.019 | 3.79 | 0.0282 | 5.62 | 15.78 |
| 5 | 37 | B | 26 | 0.00277 | 0.021 | 7.59 | 0.0247 | 8.92 | 17.19 |

Medians: not pool 24 - SoupX auto 7.15, marker-guided 10.93, DecontX 17.78; pool 24 - 1.73 / 1.10 / 3.55 (summary.txt T8 reports the same medians). A ratio near 1 means the tool's native rho matches c = 1; near 6 matches c = 6.

Source: results/04_grid/summary/rho_f0_vs_implied.csv (implied_rho, *_ratio = tool rho at f0 / implied_rho at c = 1); T8 in results/04_grid/summary/primary/summary.txt.

### 5f c = 1 results
| metric | method | c1_f0.02 | c1_f0.05 | c1_f0.10 |
|---|---|---|---|---|
| B_FP_noHb_excess | None | 43.4 [30.0, 59.0] n5 | 157.2 [140.0, 177.0] n5 | 312.0 [296.0, 324.0] n5 |
| B_FP_noHb_excess | OSCA 10% filter | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n2 F:1,2,5 |
| B_FP_noHb_excess | OSCA control genes | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n5 | 0.0 [0.0, 0.0] n2 F:1,2,5 |
| B_FP_noHb_excess | OSCA subtraction | 3.2 [0.0, 7.0] n5 | 2.0 [0.0, 4.0] n5 | 1.5 [0.0, 3.0] n2 F:1,2,5 |
| B_FP_noHb_excess | SoupX automatic | 4.6 [3.0, 7.0] n5 | 5.0 [2.0, 7.0] n5 | 6.0 [5.0, 7.0] n2 F:1,2,5 |
| B_FP_noHb_excess | SoupX marker-guided | 2.0 [0.0, 6.0] n5 | 1.4 [0.0, 4.0] n5 | 2.0 [1.0, 3.0] n2 F:1,2,5 |
| B_FP_noHb_excess | DecontX | 2.2 [0.0, 4.0] n5 | 4.2 [2.0, 6.0] n5 | 5.0 [3.0, 9.0] n5 |
| C_recovery | None | 0.743 [0.714, 0.757] n5 | 0.694 [0.679, 0.707] n5 | 0.607 [0.571, 0.629] n5 |
| C_recovery | OSCA 10% filter | 0.066 [0.043, 0.093] n5 | 0.001 [0.000, 0.007] n5 | 0.000 [0.000, 0.000] n2 F:1,2,5 |
| C_recovery | OSCA control genes | 0.041 [0.021, 0.071] n5 | 0.001 [0.000, 0.007] n5 | 0.000 [0.000, 0.000] n2 F:1,2,5 |
| C_recovery | OSCA subtraction | 0.696 [0.621, 0.750] n5 | 0.689 [0.614, 0.757] n5 | 0.657 [0.643, 0.671] n2 F:1,2,5 |
| C_recovery | SoupX automatic | 0.731 [0.700, 0.757] n5 | 0.729 [0.707, 0.757] n5 | 0.693 [0.679, 0.707] n2 F:1,2,5 |
| C_recovery | SoupX marker-guided | 0.733 [0.714, 0.757] n5 | 0.721 [0.700, 0.750] n5 | 0.686 [0.679, 0.693] n2 F:1,2,5 |
| C_recovery | DecontX | 0.581 [0.536, 0.643] n5 | 0.571 [0.507, 0.643] n5 | 0.573 [0.514, 0.636] n5 |
| A_recovery | None | 0.805 [0.802, 0.812] n5 | 0.812 [0.800, 0.820] n5 | 0.820 [0.805, 0.828] n5 |
| A_recovery | OSCA 10% filter | 0.788 [0.780, 0.800] n5 | 0.667 [0.642, 0.700] n5 | 0.527 [0.525, 0.530] n2 F:1,2,5 |
| A_recovery | OSCA control genes | 0.757 [0.723, 0.785] n5 | 0.646 [0.588, 0.682] n5 | 0.491 [0.450, 0.532] n2 F:1,2,5 |
| A_recovery | OSCA subtraction | 0.799 [0.792, 0.807] n5 | 0.800 [0.792, 0.810] n5 | 0.799 [0.797, 0.800] n2 F:1,2,5 |
| A_recovery | SoupX automatic | 0.804 [0.797, 0.812] n5 | 0.802 [0.790, 0.815] n5 | 0.800 [0.787, 0.812] n2 F:1,2,5 |
| A_recovery | SoupX marker-guided | 0.801 [0.790, 0.807] n5 | 0.803 [0.797, 0.807] n5 | 0.795 [0.790, 0.800] n2 F:1,2,5 |
| A_recovery | DecontX | 0.797 [0.787, 0.807] n5 | 0.799 [0.792, 0.812] n5 | 0.795 [0.782, 0.805] n5 |
| FDP_pooled_05 | None | 0.141 [0.091, 0.182] n5 | 0.320 [0.283, 0.352] n5 | 0.520 [0.483, 0.550] n5 |
| FDP_pooled_05 | OSCA 10% filter | 0.040 [0.009, 0.088] n5 | 0.057 [0.014, 0.111] n5 | 0.065 [0.023, 0.106] n2 F:1,2,5 |
| FDP_pooled_05 | OSCA control genes | 0.040 [0.010, 0.089] n5 | 0.057 [0.016, 0.107] n5 | 0.059 [0.016, 0.101] n2 F:1,2,5 |
| FDP_pooled_05 | OSCA subtraction | 0.043 [0.019, 0.074] n5 | 0.038 [0.017, 0.073] n5 | 0.032 [0.019, 0.044] n2 F:1,2,5 |
| FDP_pooled_05 | SoupX automatic | 0.047 [0.021, 0.094] n5 | 0.045 [0.019, 0.098] n5 | 0.039 [0.032, 0.047] n2 F:1,2,5 |
| FDP_pooled_05 | SoupX marker-guided | 0.036 [0.016, 0.059] n5 | 0.036 [0.016, 0.061] n5 | 0.030 [0.019, 0.042] n2 F:1,2,5 |
| FDP_pooled_05 | DecontX | 0.046 [0.024, 0.086] n5 | 0.053 [0.032, 0.092] n5 | 0.060 [0.034, 0.111] n5 |
| C_lfc_bias | None | 0.158 [0.110, 0.185] n5 | 0.332 [0.292, 0.373] n5 | 0.583 [0.566, 0.605] n5 |
| C_lfc_bias | OSCA 10% filter | 0.098 [0.080, 0.124] n5 | 0.460 [0.460, 0.460] n1 | failed F:1,2,5 |
| C_lfc_bias | OSCA control genes | 0.095 [0.059, 0.124] n5 | 0.460 [0.460, 0.460] n1 | failed F:1,2,5 |
| C_lfc_bias | OSCA subtraction | 0.130 [0.066, 0.240] n5 | 0.136 [0.054, 0.279] n5 | 0.082 [0.064, 0.099] n2 F:1,2,5 |
| C_lfc_bias | SoupX automatic | -0.044 [-0.124, 0.026] n5 | -0.057 [-0.152, 0.040] n5 | -0.090 [-0.131, -0.049] n2 F:1,2,5 |
| C_lfc_bias | SoupX marker-guided | 0.063 [-0.022, 0.128] n5 | 0.094 [0.010, 0.161] n5 | 0.057 [0.026, 0.088] n2 F:1,2,5 |
| C_lfc_bias | DecontX | 0.196 [0.031, 0.345] n5 | 0.202 [0.032, 0.327] n5 | 0.217 [0.089, 0.340] n5 |

Tool failures in the primary grid (method x scenario x seed; excluded from every average):
| seed | scenario | method | failed_samples | reason |
|---|---|---|---|---|
| 1 | c1_f0.10 | osca_filter | 28 | undefined OSCA profile (no UMIs in <= 100) |
| 1 | c1_f0.10 | osca_control | 28 | undefined OSCA profile (no UMIs in <= 100) |
| 1 | c1_f0.10 | osca_subtract | 28 | undefined OSCA profile (no UMIs in <= 100) |
| 1 | c1_f0.10 | soupx_auto | 28 | undefined soup profile (no UMIs in 0 < UMIs < 100) |
| 1 | c1_f0.10 | soupx_hb | 28 | undefined soup profile (no UMIs in 0 < UMIs < 100) |
| 2 | c1_f0.10 | osca_filter | 28 | undefined OSCA profile (no UMIs in <= 100) |
| 2 | c1_f0.10 | osca_control | 28 | undefined OSCA profile (no UMIs in <= 100) |
| 2 | c1_f0.10 | osca_subtract | 28 | undefined OSCA profile (no UMIs in <= 100) |
| 2 | c1_f0.10 | soupx_auto | 28 | undefined soup profile (no UMIs in 0 < UMIs < 100) |
| 2 | c1_f0.10 | soupx_hb | 28 | undefined soup profile (no UMIs in 0 < UMIs < 100) |
| 5 | c1_f0.10 | osca_filter | 28 | undefined OSCA profile (no UMIs in <= 100) |
| 5 | c1_f0.10 | osca_control | 28 | undefined OSCA profile (no UMIs in <= 100) |
| 5 | c1_f0.10 | osca_subtract | 28 | undefined OSCA profile (no UMIs in <= 100) |
| 5 | c1_f0.10 | soupx_auto | 28 | undefined soup profile (no UMIs in 0 < UMIs < 100) |
| 5 | c1_f0.10 | soupx_hb | 28 | undefined soup profile (no UMIs in 0 < UMIs < 100) |

Source: results/04_grid/summary/primary/stats.csv (c1 scenarios); results/04_grid/summary/failures.csv. Sample 28's default soup range is empty at c1_f0.10 when it is in group B (seeds 1, 2, 5); DecontX and None run in all seeds.

### 5g Count check (corrected value above input)
- SoupX automatic: 0 values above input summed over all 261 sample x scenario x seed rows; DecontX: 0. Rows with any value above input: SoupX automatic 0, DecontX 0.
- SoupX marker-guided and OSCA subtraction are not in the count check (count_check.csv has columns for SoupX automatic and DecontX only).

Source: results/04_grid/summary/count_check.csv; summary.txt T7. The 261 rows are 251 scored units (55 at f0, 196 group B rows at f > 0) plus 10 group A rows at c1_f0.10 and c6_f0.10, which reuse group A's f0 results; SoupX automatic has no value in 3 rows (failed), so it was checked in 248 units. Section 5.7 of the report gives the unit counts.

### 5h Phase 3 contrast: Hb genes (10, wide flag), logFC per correction vs None, tested types, c = 6 - **post hoc, descriptive**
Uncorrected (None): Hb gene x type x seed rows tested, called at FDR 0.05, and called up in group B:
| scenario | tested | called_none | up_in_B |
|---|---|---|---|
| c6_f0.02 | 128 | 60 | 60 |
| c6_f0.05 | 140 | 93 | 93 |
| c6_f0.10 | 140 | 122 | 122 |
| c6_f0.20 | 152 | 141 | 141 |
| f0 | 105 | 1 | 1 |

Per correction vs None (rows = Hb gene x type x seed; widened = |logFC| larger than None's, both tested):
| method | scenario | gene_type_seed_rows | both_tested | widened | widened_and_called | widened_by_gt_0.5 | sign_flip_called | max_widening | median_abs_logFC_none | median_abs_logFC_method |
|---|---|---|---|---|---|---|---|---|---|---|
| osca_subtract | f0 | 200 | 20 | 11 | 0 | 6 | 0 | 1.54 | 0.33 | 0.47 |
| osca_subtract | c6_f0.02 | 200 | 31 | 1 | 0 | 1 | 0 | 0.85 | 2.62 | 0.93 |
| osca_subtract | c6_f0.05 | 200 | 34 | 1 | 1 | 0 | 0 | 0.21 | 3.84 | 1.38 |
| osca_subtract | c6_f0.10 | 200 | 29 | 0 | 0 | 0 | 0 | -2.78 | 4.65 | 1 |
| osca_subtract | c6_f0.20 | 200 | 37 | 1 | 0 | 1 | 0 | 2.06 | 5.73 | 1.32 |
| soupx_auto | f0 | 200 | 64 | 57 | 1 | 31 | 0 | 3.6 | 0.33 | 0.78 |
| soupx_auto | c6_f0.02 | 200 | 52 | 11 | 0 | 7 | 0 | 1.69 | 2.85 | 1.2 |
| soupx_auto | c6_f0.05 | 200 | 45 | 6 | 0 | 2 | 0 | 1.24 | 3.9 | 1.55 |
| soupx_auto | c6_f0.10 | 200 | 57 | 5 | 0 | 3 | 0 | 1.87 | 4.94 | 2.57 |
| soupx_auto | c6_f0.20 | 200 | 64 | 5 | 0 | 2 | 0 | 3.12 | 5.97 | 3.86 |
| soupx_hb | f0 | 200 | 20 | 15 | 0 | 11 | 0 | 2.43 | 0.33 | 0.89 |
| soupx_hb | c6_f0.02 | 200 | 34 | 9 | 1 | 5 | 1 | 7 | 2.92 | 1.85 |
| soupx_hb | c6_f0.05 | 200 | 35 | 12 | 3 | 9 | 1 | 7.47 | 4 | 2.9 |
| soupx_hb | c6_f0.10 | 200 | 31 | 11 | 3 | 9 | 2 | 8.01 | 4.87 | 3.69 |
| soupx_hb | c6_f0.20 | 200 | 30 | 10 | 4 | 8 | 2 | 14.42 | 5.76 | 4.65 |
| decontx | f0 | 200 | 0 | 0 | 0 | 0 | 0 | -Inf |  |  |
| decontx | c6_f0.02 | 200 | 2 | 0 | 0 | 0 | 0 | -2.78 | 3.43 | 0.35 |
| decontx | c6_f0.05 | 200 | 2 | 0 | 0 | 0 | 0 | -3.3 | 4.61 | 1.01 |
| decontx | c6_f0.10 | 200 | 2 | 0 | 0 | 0 | 0 | -3.87 | 5.57 | 1.39 |
| decontx | c6_f0.20 | 200 | 3 | 0 | 0 | 0 | 0 | -4.54 | 6.68 | 1.86 |

Note: after correction most Hb genes fail filterByExpr (both_tested is 0-64 of 200 rows for the corrections vs 105-152 tested for None), so most Hb differences are removed by filtering, not shrunk; 'widened' counts only genes tested in both. SoupX automatic has 3 rows with NA count check (failed samples, c1_f0.10) - not relevant here.
Largest widenings (top 15 rows):
| method | scenario | seed | celltype | symbol | logFC_none | logFC | FDR_none | FDR |
|---|---|---|---|---|---|---|---|---|
| soupx_hb | c6_f0.20 | 2 | Paraxial mesoderm | Hba-a1 | 6.52 | 20.94 | 8.6e-04 | 3.0e-02 |
| soupx_hb | c6_f0.20 | 2 | Paraxial mesoderm | Hba-a2 | 6.34 | 19.26 | 5.5e-04 | 2.6e-02 |
| soupx_hb | c6_f0.10 | 2 | Paraxial mesoderm | Hba-a1 | 5.59 | 13.6 | 2.5e-03 | 2.5e-01 |
| soupx_hb | c6_f0.10 | 2 | Paraxial mesoderm | Hba-a2 | 5.44 | 13.04 | 1.7e-03 | 1.0 |
| soupx_hb | c6_f0.05 | 2 | Paraxial mesoderm | Hba-a1 | 4.68 | 12.16 | 7.0e-03 | 1.0 |
| soupx_hb | c6_f0.20 | 5 | Paraxial mesoderm | Hba-a1 | 6.48 | 13.85 | 4.1e-04 | 7.6e-01 |
| soupx_hb | c6_f0.05 | 1 | Mesenchyme | Hbb-bh1 | 3.02 | -10.4 | 1.2e-05 | 1.8e-06 |
| soupx_hb | c6_f0.02 | 2 | Paraxial mesoderm | Hba-a2 | 3.68 | 10.68 | 1.8e-02 | 1.0 |
| soupx_hb | c6_f0.05 | 5 | Paraxial mesoderm | Hba-a1 | 4.69 | 11.6 | 2.7e-03 | 8.2e-01 |
| soupx_hb | c6_f0.10 | 5 | Paraxial mesoderm | Hba-a1 | 5.55 | 12.18 | 1.3e-03 | 8.0e-01 |
| soupx_hb | c6_f0.10 | 1 | Mesenchyme | Hbb-bh1 | 3.98 | -10.39 | 1.2e-06 | 1.1e-07 |
| soupx_hb | c6_f0.10 | 4 | Mesenchyme | Hbb-bh1 | 4.03 | -10.23 | 3.2e-03 | 3.8e-01 |
| soupx_hb | c6_f0.05 | 3 | Mesenchyme | Hbb-bh1 | 3.68 | -9.87 | 2.2e-04 | 8.1e-01 |
| soupx_hb | c6_f0.10 | 2 | Mesenchyme | Hbb-bh1 | 4.25 | -10.42 | 3.2e-03 | 9.3e-09 |
| soupx_hb | c6_f0.20 | 1 | Mesenchyme | Hbb-bh1 | 4.95 | -10.39 | 3.7e-07 | 2.0e-07 |

Source: data/intermediate/04_report/de_detail_seed<k>.rds (hb = TRUE rows; methods none, osca_subtract, soupx_auto, soupx_hb, decontx; f0 and c = 6) - **post hoc, descriptive**. OSCA filters are not listed: they only remove genes from None's results, so they cannot change a logFC. Phase 3 reference: SoupX automatic moved Hbb-bh1 from -8.1 to -13.4 (decision log, 2026-09-27).

## 6. Sensitivity sets

### 6.1 Combined verdicts (primary version; robust identical unless stated)
| statement | edgeR legacy | One per pool | Without pool 24 | SoupX peak window | SoupX 0-10 UMIs |
|---|---|---|---|---|---|
| S1 | holds (3/3 assessable; max seeds reversed 0) | holds (3/3 assessable; max seeds reversed 0) | holds (3/3 assessable; max seeds reversed 0) | holds (3/3 assessable; max seeds reversed 0) | holds (3/3 assessable; max seeds reversed 0) |
| S2 | holds (24/24 assessable; max seeds reversed 0) | holds (24/24 assessable; max seeds reversed 0) | holds (24/24 assessable; max seeds reversed 1) | holds (24/24 assessable; max seeds reversed 0) | holds (18/24 assessable; max seeds reversed 0) |
| S3 | holds (8/8 assessable; max seeds reversed 0) | holds (8/8 assessable; max seeds reversed 0) | holds (8/8 assessable; max seeds reversed 0) | holds (8/8 assessable; max seeds reversed 0) | holds (8/8 assessable; max seeds reversed 0) |
| S4a | holds (20/20 assessable; max seeds reversed 0) | holds (20/20 assessable; max seeds reversed 3) | CHANGED (20/20 assessable; max seeds reversed 5) | holds (20/20 assessable; max seeds reversed 0) | holds (5/20 assessable; max seeds reversed 0) |
| S4b | holds (2/2 assessable; max seeds reversed 3) | CHANGED (2/2 assessable; max seeds reversed 3) | CHANGED (2/2 assessable; max seeds reversed 4) | holds (2/2 assessable; max seeds reversed 0) | not assessable (0/2 assessable; max seeds reversed 0) |
| S5 | holds (8/8 assessable; max seeds reversed 1) | CHANGED (8/8 assessable; max seeds reversed 4) | CHANGED (8/8 assessable; max seeds reversed 5) | holds (8/8 assessable; max seeds reversed 3) | holds (5/8 assessable; max seeds reversed 1) |

Changed checks (CHANGED = reversal in the seed mean and in >= 3 of n seeds; n < 3 = not assessable):
| set | statement | check | scenario | n | seeds_reversed | reversed_seeds | detail |
|---|---|---|---|---|---|---|---|
| one_per_pool | S4b | soupx_auto vs none | c6_f0.20 | 5 | 3 | 1,2,4 | mean 0.480 vs none 0.501 |
| one_per_pool | S5 | osca_subtract | c6_f0.02 | 5 | 3 | 1,2,5 | mean bias 0.020 |
| one_per_pool | S5 | osca_subtract | c6_f0.05 | 5 | 4 | 1,2,3,5 | mean bias 0.037 |
| one_per_pool | S5 | soupx_hb | c6_f0.05 | 5 | 3 | 2,3,5 | mean bias 0.005 |
| one_per_pool | S5 | osca_subtract | c6_f0.10 | 5 | 4 | 1,2,3,5 | mean bias 0.057 |
| one_per_pool | S5 | soupx_hb | c6_f0.10 | 5 | 3 | 2,3,5 | mean bias 0.035 |
| one_per_pool | S5 | osca_subtract | c6_f0.20 | 5 | 4 | 1,2,3,5 | mean bias 0.069 |
| one_per_pool | S5 | soupx_hb | c6_f0.20 | 5 | 3 | 2,3,5 | mean bias 0.036 |
| no_pool24 | S4a | osca_subtract | c6_f0.20 | 5 | 4 | 2,3,4,5 | mean 0.489 vs SoupX auto 0.479 |
| no_pool24 | S4a | soupx_hb | c6_f0.20 | 5 | 5 | 1,2,3,4,5 | mean 0.511 vs SoupX auto 0.479 |
| no_pool24 | S4b | soupx_auto vs none | c6_f0.20 | 5 | 4 | 1,2,3,4 | mean 0.479 vs none 0.500 |
| no_pool24 | S5 | osca_subtract | c6_f0.02 | 5 | 4 | 1,2,3,5 | mean bias 0.094 |
| no_pool24 | S5 | soupx_hb | c6_f0.02 | 5 | 4 | 1,2,3,5 | mean bias 0.091 |
| no_pool24 | S5 | osca_subtract | c6_f0.05 | 5 | 4 | 1,2,3,5 | mean bias 0.105 |
| no_pool24 | S5 | soupx_hb | c6_f0.05 | 5 | 4 | 1,2,3,5 | mean bias 0.096 |
| no_pool24 | S5 | osca_subtract | c6_f0.10 | 5 | 4 | 1,2,3,5 | mean bias 0.123 |
| no_pool24 | S5 | soupx_hb | c6_f0.10 | 5 | 5 | 1,2,3,4,5 | mean bias 0.130 |
| no_pool24 | S5 | osca_subtract | c6_f0.20 | 5 | 4 | 1,2,3,5 | mean bias 0.122 |
| no_pool24 | S5 | soupx_hb | c6_f0.20 | 5 | 5 | 1,2,3,4,5 | mean bias 0.146 |

Source: results/04_sens/<set>/compare/<primary|robust>/statements.csv (one row per check: n, seeds_reversed, mean_reversed, verdict); rule in analysis/04_sens_compare.R line 51 and docs/phase4_design.md section 11.

### 6.2 Power with 8 samples (4 vs 4, 4 residual df)
| set | metric | method | f0 | c6_f0.02 | c6_f0.05 | c6_f0.10 | c6_f0.20 |
|---|---|---|---|---|---|---|---|
| primary (11 samples) | A_recovery | None | 0.803 [0.795, 0.818] n5 | 0.807 [0.800, 0.818] n5 | 0.812 [0.807, 0.823] n5 | 0.824 [0.818, 0.828] n5 | 0.825 [0.815, 0.845] n5 |
| primary (11 samples) | A_recovery | OSCA 10% filter | 0.784 [0.775, 0.797] n5 | 0.723 [0.698, 0.738] n5 | 0.615 [0.595, 0.640] n5 | 0.431 [0.360, 0.488] n5 | 0.122 [0.090, 0.158] n5 |
| primary (11 samples) | A_recovery | OSCA control genes | 0.709 [0.685, 0.728] n5 | 0.441 [0.288, 0.565] n5 | 0.378 [0.225, 0.505] n5 | 0.224 [0.122, 0.318] n5 | 0.079 [0.065, 0.112] n5 |
| primary (11 samples) | A_recovery | OSCA subtraction | 0.805 [0.797, 0.810] n5 | 0.754 [0.740, 0.782] n5 | 0.774 [0.760, 0.795] n5 | 0.760 [0.743, 0.770] n5 | 0.760 [0.733, 0.787] n5 |
| primary (11 samples) | A_recovery | SoupX automatic | 0.806 [0.795, 0.820] n5 | 0.805 [0.797, 0.815] n5 | 0.802 [0.792, 0.810] n5 | 0.794 [0.782, 0.807] n5 | 0.776 [0.765, 0.797] n5 |
| primary (11 samples) | A_recovery | SoupX marker-guided | 0.807 [0.800, 0.815] n5 | 0.747 [0.735, 0.767] n5 | 0.761 [0.750, 0.775] n5 | 0.747 [0.735, 0.752] n5 | 0.738 [0.730, 0.748] n5 |
| primary (11 samples) | A_recovery | DecontX | 0.804 [0.795, 0.818] n5 | 0.798 [0.792, 0.807] n5 | 0.797 [0.785, 0.807] n5 | 0.793 [0.782, 0.805] n5 | 0.783 [0.767, 0.795] n5 |
| primary (11 samples) | FDP_pooled_05 | None | 0.033 [0.014, 0.069] n5 | 0.140 [0.104, 0.186] n5 | 0.318 [0.277, 0.347] n5 | 0.520 [0.480, 0.564] n5 | 0.749 [0.697, 0.792] n5 |
| primary (11 samples) | FDP_pooled_05 | OSCA 10% filter | 0.036 [0.009, 0.082] n5 | 0.042 [0.010, 0.099] n5 | 0.060 [0.008, 0.115] n5 | 0.121 [0.031, 0.197] n5 | 0.741 [0.543, 0.882] n5 |
| primary (11 samples) | FDP_pooled_05 | OSCA control genes | 0.040 [0.010, 0.092] n5 | 0.055 [0.009, 0.117] n5 | 0.082 [0.009, 0.135] n5 | 0.155 [0.014, 0.234] n5 | 0.801 [0.694, 0.903] n5 |
| primary (11 samples) | FDP_pooled_05 | OSCA subtraction | 0.032 [0.012, 0.059] n5 | 0.026 [0.008, 0.039] n5 | 0.028 [0.005, 0.048] n5 | 0.024 [0.011, 0.040] n5 | 0.023 [0.008, 0.037] n5 |
| primary (11 samples) | FDP_pooled_05 | SoupX automatic | 0.032 [0.007, 0.069] n5 | 0.027 [0.007, 0.063] n5 | 0.030 [0.009, 0.053] n5 | 0.030 [0.010, 0.052] n5 | 0.038 [0.018, 0.076] n5 |
| primary (11 samples) | FDP_pooled_05 | SoupX marker-guided | 0.031 [0.012, 0.063] n5 | 0.022 [0.006, 0.040] n5 | 0.023 [0.003, 0.040] n5 | 0.030 [0.011, 0.044] n5 | 0.035 [0.011, 0.064] n5 |
| primary (11 samples) | FDP_pooled_05 | DecontX | 0.027 [0.010, 0.061] n5 | 0.028 [0.013, 0.061] n5 | 0.030 [0.013, 0.069] n5 | 0.028 [0.016, 0.057] n5 | 0.030 [0.011, 0.049] n5 |
| primary (11 samples) | C_recovery | None | 0.774 [0.750, 0.807] n5 | 0.747 [0.729, 0.764] n5 | 0.700 [0.686, 0.714] n5 | 0.613 [0.586, 0.650] n5 | 0.514 [0.507, 0.521] n5 |
| primary (11 samples) | C_recovery | OSCA 10% filter | 0.209 [0.186, 0.229] n5 | 0.057 [0.021, 0.079] n5 | 0.001 [0.000, 0.007] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| primary (11 samples) | C_recovery | OSCA control genes | 0.123 [0.100, 0.143] n5 | 0.004 [0.000, 0.007] n5 | 0.001 [0.000, 0.007] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| primary (11 samples) | C_recovery | OSCA subtraction | 0.640 [0.614, 0.700] n5 | 0.471 [0.400, 0.564] n5 | 0.501 [0.436, 0.571] n5 | 0.473 [0.386, 0.536] n5 | 0.463 [0.364, 0.564] n5 |
| primary (11 samples) | C_recovery | SoupX automatic | 0.749 [0.736, 0.757] n5 | 0.731 [0.700, 0.743] n5 | 0.716 [0.693, 0.743] n5 | 0.686 [0.671, 0.707] n5 | 0.581 [0.564, 0.621] n5 |
| primary (11 samples) | C_recovery | SoupX marker-guided | 0.749 [0.729, 0.771] n5 | 0.474 [0.393, 0.579] n5 | 0.500 [0.450, 0.550] n5 | 0.451 [0.407, 0.507] n5 | 0.433 [0.393, 0.514] n5 |
| primary (11 samples) | C_recovery | DecontX | 0.520 [0.464, 0.586] n5 | 0.521 [0.479, 0.564] n5 | 0.501 [0.421, 0.564] n5 | 0.474 [0.421, 0.564] n5 | 0.459 [0.400, 0.514] n5 |
| one_per_pool | A_recovery | None | 0.623 [0.588, 0.660] n5 | 0.620 [0.583, 0.645] n5 | 0.625 [0.595, 0.660] n5 | 0.635 [0.590, 0.685] n5 | 0.652 [0.618, 0.688] n5 |
| one_per_pool | A_recovery | OSCA 10% filter | 0.618 [0.585, 0.652] n5 | 0.583 [0.512, 0.623] n5 | 0.481 [0.430, 0.540] n5 | 0.342 [0.282, 0.392] n5 | 0.109 [0.075, 0.122] n5 |
| one_per_pool | A_recovery | OSCA control genes | 0.532 [0.498, 0.575] n5 | 0.444 [0.240, 0.610] n5 | 0.368 [0.188, 0.520] n5 | 0.252 [0.120, 0.378] n5 | 0.085 [0.055, 0.120] n5 |
| one_per_pool | A_recovery | OSCA subtraction | 0.625 [0.588, 0.662] n5 | 0.605 [0.552, 0.650] n5 | 0.607 [0.555, 0.655] n5 | 0.605 [0.545, 0.662] n5 | 0.607 [0.552, 0.650] n5 |
| one_per_pool | A_recovery | SoupX automatic | 0.630 [0.603, 0.660] n5 | 0.626 [0.598, 0.655] n5 | 0.620 [0.595, 0.657] n5 | 0.617 [0.583, 0.657] n5 | 0.610 [0.573, 0.630] n5 |
| one_per_pool | A_recovery | SoupX marker-guided | 0.629 [0.593, 0.655] n5 | 0.599 [0.532, 0.657] n5 | 0.602 [0.547, 0.655] n5 | 0.596 [0.517, 0.652] n5 | 0.591 [0.532, 0.637] n5 |
| one_per_pool | A_recovery | DecontX | 0.624 [0.593, 0.662] n5 | 0.618 [0.590, 0.645] n5 | 0.616 [0.585, 0.650] n5 | 0.617 [0.583, 0.650] n5 | 0.610 [0.573, 0.642] n5 |
| one_per_pool | FDP_pooled_05 | None | 0.063 [0.006, 0.187] n5 | 0.121 [0.038, 0.230] n5 | 0.266 [0.233, 0.335] n5 | 0.481 [0.459, 0.507] n5 | 0.687 [0.668, 0.702] n5 |
| one_per_pool | FDP_pooled_05 | OSCA 10% filter | 0.068 [0.004, 0.201] n5 | 0.070 [0.000, 0.208] n5 | 0.087 [0.006, 0.255] n5 | 0.138 [0.031, 0.347] n5 | 0.494 [0.232, 0.677] n5 |
| one_per_pool | FDP_pooled_05 | OSCA control genes | 0.073 [0.000, 0.229] n5 | 0.084 [0.000, 0.214] n5 | 0.105 [0.012, 0.253] n5 | 0.167 [0.064, 0.338] n5 | 0.545 [0.353, 0.677] n5 |
| one_per_pool | FDP_pooled_05 | OSCA subtraction | 0.066 [0.010, 0.192] n5 | 0.061 [0.009, 0.173] n5 | 0.060 [0.009, 0.179] n5 | 0.060 [0.009, 0.173] n5 | 0.056 [0.012, 0.154] n5 |
| one_per_pool | FDP_pooled_05 | SoupX automatic | 0.062 [0.012, 0.174] n5 | 0.056 [0.003, 0.175] n5 | 0.064 [0.006, 0.187] n5 | 0.060 [0.009, 0.172] n5 | 0.061 [0.014, 0.164] n5 |
| one_per_pool | FDP_pooled_05 | SoupX marker-guided | 0.067 [0.012, 0.186] n5 | 0.055 [0.000, 0.171] n5 | 0.059 [0.000, 0.175] n5 | 0.060 [0.012, 0.165] n5 | 0.068 [0.011, 0.168] n5 |
| one_per_pool | FDP_pooled_05 | DecontX | 0.052 [0.003, 0.158] n5 | 0.056 [0.003, 0.172] n5 | 0.058 [0.007, 0.166] n5 | 0.059 [0.004, 0.162] n5 | 0.057 [0.020, 0.145] n5 |
| one_per_pool | C_recovery | None | 0.576 [0.529, 0.629] n5 | 0.543 [0.507, 0.586] n5 | 0.529 [0.486, 0.564] n5 | 0.506 [0.486, 0.543] n5 | 0.501 [0.486, 0.514] n5 |
| one_per_pool | C_recovery | OSCA 10% filter | 0.169 [0.143, 0.214] n5 | 0.037 [0.029, 0.057] n5 | 0.003 [0.000, 0.007] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| one_per_pool | C_recovery | OSCA control genes | 0.066 [0.050, 0.100] n5 | 0.014 [0.000, 0.036] n5 | 0.001 [0.000, 0.007] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| one_per_pool | C_recovery | OSCA subtraction | 0.484 [0.429, 0.564] n5 | 0.507 [0.321, 0.621] n5 | 0.511 [0.350, 0.614] n5 | 0.496 [0.336, 0.614] n5 | 0.471 [0.329, 0.586] n5 |
| one_per_pool | C_recovery | SoupX automatic | 0.581 [0.557, 0.636] n5 | 0.586 [0.557, 0.614] n5 | 0.576 [0.550, 0.607] n5 | 0.544 [0.471, 0.593] n5 | 0.480 [0.386, 0.579] n5 |
| one_per_pool | C_recovery | SoupX marker-guided | 0.596 [0.550, 0.657] n5 | 0.507 [0.364, 0.643] n5 | 0.511 [0.386, 0.621] n5 | 0.481 [0.321, 0.593] n5 | 0.461 [0.314, 0.593] n5 |
| one_per_pool | C_recovery | DecontX | 0.430 [0.371, 0.500] n5 | 0.430 [0.357, 0.529] n5 | 0.429 [0.350, 0.536] n5 | 0.407 [0.336, 0.529] n5 | 0.394 [0.329, 0.529] n5 |
| no_pool24 | A_recovery | None | 0.618 [0.588, 0.642] n5 | 0.624 [0.588, 0.657] n5 | 0.632 [0.590, 0.680] n5 | 0.642 [0.598, 0.693] n5 | 0.657 [0.615, 0.708] n5 |
| no_pool24 | A_recovery | OSCA 10% filter | 0.617 [0.588, 0.642] n5 | 0.604 [0.588, 0.630] n5 | 0.531 [0.490, 0.580] n5 | 0.398 [0.358, 0.435] n5 | 0.144 [0.080, 0.242] n5 |
| no_pool24 | A_recovery | OSCA control genes | 0.536 [0.507, 0.568] n5 | 0.560 [0.495, 0.625] n5 | 0.475 [0.382, 0.542] n5 | 0.320 [0.220, 0.385] n5 | 0.110 [0.075, 0.152] n5 |
| no_pool24 | A_recovery | OSCA subtraction | 0.627 [0.590, 0.655] n5 | 0.625 [0.590, 0.650] n5 | 0.621 [0.588, 0.655] n5 | 0.613 [0.583, 0.650] n5 | 0.610 [0.580, 0.640] n5 |
| no_pool24 | A_recovery | SoupX automatic | 0.617 [0.593, 0.642] n5 | 0.624 [0.585, 0.655] n5 | 0.615 [0.580, 0.645] n5 | 0.608 [0.573, 0.637] n5 | 0.591 [0.562, 0.627] n5 |
| no_pool24 | A_recovery | SoupX marker-guided | 0.628 [0.595, 0.655] n5 | 0.623 [0.593, 0.650] n5 | 0.615 [0.585, 0.632] n5 | 0.612 [0.578, 0.640] n5 | 0.610 [0.575, 0.635] n5 |
| no_pool24 | A_recovery | DecontX | 0.616 [0.585, 0.637] n5 | 0.618 [0.580, 0.645] n5 | 0.610 [0.578, 0.650] n5 | 0.608 [0.573, 0.645] n5 | 0.603 [0.575, 0.637] n5 |
| no_pool24 | FDP_pooled_05 | None | 0.038 [0.000, 0.156] n5 | 0.142 [0.051, 0.276] n5 | 0.309 [0.198, 0.447] n5 | 0.527 [0.461, 0.625] n5 | 0.715 [0.665, 0.789] n5 |
| no_pool24 | FDP_pooled_05 | OSCA 10% filter | 0.041 [0.000, 0.170] n5 | 0.049 [0.000, 0.211] n5 | 0.070 [0.000, 0.293] n5 | 0.114 [0.000, 0.428] n5 | 0.418 [0.048, 0.816] n5 |
| no_pool24 | FDP_pooled_05 | OSCA control genes | 0.047 [0.000, 0.199] n5 | 0.050 [0.000, 0.215] n5 | 0.071 [0.000, 0.295] n5 | 0.116 [0.000, 0.430] n5 | 0.435 [0.073, 0.821] n5 |
| no_pool24 | FDP_pooled_05 | OSCA subtraction | 0.037 [0.000, 0.144] n5 | 0.047 [0.006, 0.153] n5 | 0.064 [0.015, 0.175] n5 | 0.060 [0.016, 0.169] n5 | 0.067 [0.017, 0.189] n5 |
| no_pool24 | FDP_pooled_05 | SoupX automatic | 0.039 [0.003, 0.143] n5 | 0.046 [0.003, 0.167] n5 | 0.053 [0.012, 0.168] n5 | 0.057 [0.010, 0.166] n5 | 0.058 [0.010, 0.155] n5 |
| no_pool24 | FDP_pooled_05 | SoupX marker-guided | 0.039 [0.000, 0.150] n5 | 0.048 [0.003, 0.156] n5 | 0.061 [0.019, 0.178] n5 | 0.073 [0.019, 0.165] n5 | 0.097 [0.035, 0.190] n5 |
| no_pool24 | FDP_pooled_05 | DecontX | 0.034 [0.000, 0.133] n5 | 0.044 [0.007, 0.155] n5 | 0.051 [0.010, 0.170] n5 | 0.055 [0.014, 0.173] n5 | 0.060 [0.023, 0.178] n5 |
| no_pool24 | C_recovery | None | 0.561 [0.536, 0.607] n5 | 0.537 [0.486, 0.600] n5 | 0.536 [0.514, 0.571] n5 | 0.513 [0.464, 0.557] n5 | 0.500 [0.479, 0.514] n5 |
| no_pool24 | C_recovery | OSCA 10% filter | 0.214 [0.193, 0.257] n5 | 0.051 [0.036, 0.079] n5 | 0.004 [0.000, 0.014] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| no_pool24 | C_recovery | OSCA control genes | 0.089 [0.079, 0.107] n5 | 0.023 [0.000, 0.043] n5 | 0.001 [0.000, 0.007] n5 | 0.000 [0.000, 0.000] n5 | 0.000 [0.000, 0.000] n5 |
| no_pool24 | C_recovery | OSCA subtraction | 0.530 [0.464, 0.557] n5 | 0.536 [0.486, 0.593] n5 | 0.543 [0.464, 0.593] n5 | 0.530 [0.457, 0.607] n5 | 0.489 [0.436, 0.557] n5 |
| no_pool24 | C_recovery | SoupX automatic | 0.579 [0.564, 0.607] n5 | 0.580 [0.550, 0.621] n5 | 0.563 [0.529, 0.600] n5 | 0.549 [0.500, 0.586] n5 | 0.479 [0.421, 0.543] n5 |
| no_pool24 | C_recovery | SoupX marker-guided | 0.576 [0.543, 0.607] n5 | 0.567 [0.550, 0.607] n5 | 0.563 [0.550, 0.593] n5 | 0.534 [0.500, 0.557] n5 | 0.511 [0.486, 0.571] n5 |
| no_pool24 | C_recovery | DecontX | 0.433 [0.371, 0.500] n5 | 0.453 [0.407, 0.521] n5 | 0.457 [0.386, 0.550] n5 | 0.426 [0.364, 0.507] n5 | 0.426 [0.393, 0.493] n5 |

Source: results/04_sens/one_per_pool/summary/primary/stats.csv, results/04_sens/no_pool24/summary/primary/stats.csv, results/04_grid/summary/primary/stats.csv (metrics A_recovery, FDP_pooled_05, C_recovery).

### 6.3 S5: class C bias per seed vs number of pool 24 samples in group B (c = 6, all four f pooled; seed x f values) - grouping **post hoc, descriptive**
| set | method | pool24_in_B | n | mean | min | max |
|---|---|---|---|---|---|---|
| grid | osca_subtract | 1 | 12 | -0.051 | -0.118 | 0.014 |
| grid | osca_subtract | 2 | 8 | -0.196 | -0.371 | -0.037 |
| legacy | osca_subtract | 1 | 12 | -0.065 | -0.141 | -0.01 |
| legacy | osca_subtract | 2 | 8 | -0.222 | -0.395 | -0.088 |
| one_per_pool | osca_subtract | 0 | 12 | 0.093 | -0.015 | 0.186 |
| one_per_pool | osca_subtract | 1 | 8 | -0.025 | -0.191 | 0.161 |
| no_pool24 | osca_subtract | 0 | 20 | 0.111 | -0.022 | 0.252 |
| soupx_peak | osca_subtract | 1 | 12 | -0.051 | -0.118 | 0.014 |
| soupx_peak | osca_subtract | 2 | 8 | -0.196 | -0.371 | -0.037 |
| soupx_low10 | osca_subtract | 1 | 12 | -0.051 | -0.118 | 0.014 |
| soupx_low10 | osca_subtract | 2 | 8 | -0.196 | -0.371 | -0.037 |
| grid | soupx_hb | 1 | 12 | -0.04 | -0.089 | 0.018 |
| grid | soupx_hb | 2 | 8 | -0.3 | -0.437 | -0.17 |
| legacy | soupx_hb | 1 | 12 | -0.048 | -0.106 | 0.013 |
| legacy | soupx_hb | 2 | 8 | -0.352 | -0.497 | -0.245 |
| one_per_pool | soupx_hb | 0 | 12 | 0.136 | 0.047 | 0.239 |
| one_per_pool | soupx_hb | 1 | 8 | -0.166 | -0.292 | -0.034 |
| no_pool24 | soupx_hb | 0 | 20 | 0.116 | -0.02 | 0.222 |
| soupx_peak | soupx_hb | 1 | 12 | 0.093 | 0.016 | 0.209 |
| soupx_peak | soupx_hb | 2 | 8 | -0.199 | -0.36 | -0.047 |
| soupx_low10 | soupx_hb | 1 | 4 | -0.117 | -0.153 | -0.09 |
| soupx_low10 | soupx_hb | 2 | 4 | -0.497 | -0.596 | -0.39 |

Source: per_seed.csv of the grid and of each set (C_lfc_bias, seed x scenario values as stored); pool 24 count from plan.rds pool24_in_B (grid, legacy, soupx sets), results/04_sens/sets.csv pool24_kept_group (one per pool), 0 (without pool 24). Per-row values in csv/6_S5_bias_vs_pool24.csv.

### 6.4 SoupX peak-window set
- 04r: Rule works in 13 of 77 sample x scenario combinations (all 11 samples x 7 scenarios). -> the automatic 04e window rule fails (Jaccard < 0.80) in 64 of 77; set 3 therefore uses the true window (native window x (1 + k_j)), a best case.

Marker-guided under-correction at c = 1 (peak window vs primary grid):
| set | metric | method | c1_f0.02 | c1_f0.05 | c1_f0.10 |
|---|---|---|---|---|---|
| primary grid | B_FP_noHb_excess | SoupX automatic | 4.6 [3.0, 7.0] n5 | 5.0 [2.0, 7.0] n5 | 6.0 [5.0, 7.0] n2 F:1,2,5 |
| primary grid | B_FP_noHb_excess | SoupX marker-guided | 2.0 [0.0, 6.0] n5 | 1.4 [0.0, 4.0] n5 | 2.0 [1.0, 3.0] n2 F:1,2,5 |
| primary grid | FDP_pooled_05 | SoupX automatic | 0.047 [0.021, 0.094] n5 | 0.045 [0.019, 0.098] n5 | 0.039 [0.032, 0.047] n2 F:1,2,5 |
| primary grid | FDP_pooled_05 | SoupX marker-guided | 0.036 [0.016, 0.059] n5 | 0.036 [0.016, 0.061] n5 | 0.030 [0.019, 0.042] n2 F:1,2,5 |
| primary grid | C_lfc_bias | SoupX automatic | -0.044 [-0.124, 0.026] n5 | -0.057 [-0.152, 0.040] n5 | -0.090 [-0.131, -0.049] n2 F:1,2,5 |
| primary grid | C_lfc_bias | SoupX marker-guided | 0.063 [-0.022, 0.128] n5 | 0.094 [0.010, 0.161] n5 | 0.057 [0.026, 0.088] n2 F:1,2,5 |
| primary grid | C_recovery | SoupX automatic | 0.731 [0.700, 0.757] n5 | 0.729 [0.707, 0.757] n5 | 0.693 [0.679, 0.707] n2 F:1,2,5 |
| primary grid | C_recovery | SoupX marker-guided | 0.733 [0.714, 0.757] n5 | 0.721 [0.700, 0.750] n5 | 0.686 [0.679, 0.693] n2 F:1,2,5 |
| peak window | B_FP_noHb_excess | SoupX automatic | 2.0 [1.0, 5.0] n5 | 3.0 [1.0, 5.0] n5 | 3.2 [1.0, 5.0] n5 |
| peak window | B_FP_noHb_excess | SoupX marker-guided | 12.4 [1.0, 29.0] n5 | 17.6 [7.0, 36.0] n5 | 19.6 [11.0, 36.0] n5 |
| peak window | FDP_pooled_05 | SoupX automatic | 0.045 [0.014, 0.073] n5 | 0.045 [0.018, 0.079] n5 | 0.046 [0.024, 0.078] n5 |
| peak window | FDP_pooled_05 | SoupX marker-guided | 0.068 [0.014, 0.122] n5 | 0.077 [0.031, 0.118] n5 | 0.087 [0.047, 0.128] n5 |
| peak window | C_lfc_bias | SoupX automatic | -0.032 [-0.111, 0.028] n5 | -0.054 [-0.131, 0.025] n5 | -0.054 [-0.137, 0.020] n5 |
| peak window | C_lfc_bias | SoupX marker-guided | 0.174 [0.016, 0.322] n5 | 0.200 [0.062, 0.301] n5 | 0.219 [0.075, 0.393] n5 |
| peak window | C_recovery | SoupX automatic | 0.731 [0.693, 0.764] n5 | 0.727 [0.700, 0.764] n5 | 0.713 [0.693, 0.729] n5 |
| peak window | C_recovery | SoupX marker-guided | 0.690 [0.671, 0.714] n5 | 0.666 [0.607, 0.700] n5 | 0.656 [0.621, 0.679] n5 |

S2 rule applied at c = 1 (S2 is defined at c = 6 only) - **post hoc, descriptive**:
| scenario | seed | none_excess | hb_excess | ratio | S2_rule_fails |
|---|---|---|---|---|---|
| c1_f0.02 | 1 | 37 | 2 | 0.054 | FALSE |
| c1_f0.02 | 2 | 59 | 29 | 0.492 | TRUE |
| c1_f0.02 | 3 | 45 | 7 | 0.156 | TRUE |
| c1_f0.02 | 4 | 30 | 1 | 0.033 | FALSE |
| c1_f0.02 | 5 | 46 | 23 | 0.5 | TRUE |
| c1_f0.05 | 1 | 143 | 14 | 0.098 | FALSE |
| c1_f0.05 | 2 | 177 | 36 | 0.203 | TRUE |
| c1_f0.05 | 3 | 159 | 8 | 0.05 | FALSE |
| c1_f0.05 | 4 | 140 | 7 | 0.05 | FALSE |
| c1_f0.05 | 5 | 167 | 23 | 0.138 | TRUE |
| c1_f0.10 | 1 | 320 | 13 | 0.041 | FALSE |
| c1_f0.10 | 2 | 318 | 36 | 0.113 | TRUE |
| c1_f0.10 | 3 | 302 | 14 | 0.046 | FALSE |
| c1_f0.10 | 4 | 296 | 11 | 0.037 | FALSE |
| c1_f0.10 | 5 | 324 | 24 | 0.074 | FALSE |

Source: results/checks/04r_soup_window/summary.txt; results/04_sens/soupx_peak/summary/primary/stats.csv and per_seed.csv; results/04_grid/summary/primary/stats.csv. Ratios and the S2-rule flag computed here.

## 7. Figures

| set | figure | description | axis_note | path |
|---|---|---|---|---|
| grid | F1 | Class B FP excess (no Hb) vs f, c = 1 and c = 6 panels; lower panel corrections only on their own y-scale. |  | results/04_grid/figures/primary/F1_classB_FP_excess.png |
| grid | F2 | Recovery of planted class A and class C genes vs f (y fixed 0-1). |  | results/04_grid/figures/primary/F2_recovery.png |
| grid | F3 | Trade-off: class C recovery (x) vs class B FP excess (y) at c6_f0.10, c6_f0.20, c1_f0.05; lower panel corrections only. |  | results/04_grid/figures/primary/F3_tradeoff.png |
| grid | F4 | Calibration: nominal FDR (0.01 / 0.05 / 0.10) vs observed FDP pooled over types and seeds, one panel per scenario. | Not zoomed: None and the OSCA filters reach ~0.8 at c6_f0.20, so the corrections (0.02-0.05) sit on the floor and their calibration differences are not visible. | results/04_grid/figures/primary/F4_calibration.png |
| grid | F5 | Class C log2FC bias vs f; lower panel corrections only. |  | results/04_grid/figures/primary/F5_classC_lfc_bias.png |
| grid | F6 | Rho gap: estimated D - D(f0) vs planted gap per seed x scenario (SoupX auto, DecontX all samples; marker-guided without pool 24); lower panel pool 24 marker-guided per sample. | Both panels share one axis range set by the largest value (pool 24 marker-guided overshoot up to ~0.34), which compresses the main panel (gaps 0.02-0.2). | results/04_grid/figures/primary/F6_rho_gap.png |
| legacy | F1 | Class B FP excess (no Hb) vs f, c = 1 and c = 6 panels; lower panel corrections only on their own y-scale. |  | results/04_sens/legacy/figures/primary/F1_classB_FP_excess.png |
| legacy | F2 | Recovery of planted class A and class C genes vs f (y fixed 0-1). |  | results/04_sens/legacy/figures/primary/F2_recovery.png |
| legacy | F3 | Trade-off: class C recovery (x) vs class B FP excess (y) at c6_f0.10, c6_f0.20, c1_f0.05; lower panel corrections only. |  | results/04_sens/legacy/figures/primary/F3_tradeoff.png |
| legacy | F4 | Calibration: nominal FDR (0.01 / 0.05 / 0.10) vs observed FDP pooled over types and seeds, one panel per scenario. | Not zoomed: None and the OSCA filters reach ~0.8 at c6_f0.20, so the corrections (0.02-0.05) sit on the floor and their calibration differences are not visible. | results/04_sens/legacy/figures/primary/F4_calibration.png |
| legacy | F5 | Class C log2FC bias vs f; lower panel corrections only. |  | results/04_sens/legacy/figures/primary/F5_classC_lfc_bias.png |
| legacy | F6 | Rho gap: estimated D - D(f0) vs planted gap per seed x scenario (SoupX auto, DecontX all samples; marker-guided without pool 24); lower panel pool 24 marker-guided per sample. | Both panels share one axis range set by the largest value (pool 24 marker-guided overshoot up to ~0.34), which compresses the main panel (gaps 0.02-0.2). | results/04_sens/legacy/figures/primary/F6_rho_gap.png |
| one_per_pool | F1 | Class B FP excess (no Hb) vs f, c = 1 and c = 6 panels; lower panel corrections only on their own y-scale. |  | results/04_sens/one_per_pool/figures/primary/F1_classB_FP_excess.png |
| one_per_pool | F2 | Recovery of planted class A and class C genes vs f (y fixed 0-1). |  | results/04_sens/one_per_pool/figures/primary/F2_recovery.png |
| one_per_pool | F3 | Trade-off: class C recovery (x) vs class B FP excess (y) at c6_f0.10, c6_f0.20, c1_f0.05; lower panel corrections only. |  | results/04_sens/one_per_pool/figures/primary/F3_tradeoff.png |
| one_per_pool | F4 | Calibration: nominal FDR (0.01 / 0.05 / 0.10) vs observed FDP pooled over types and seeds, one panel per scenario. | Not zoomed: None and the OSCA filters reach ~0.8 at c6_f0.20, so the corrections (0.02-0.05) sit on the floor and their calibration differences are not visible. | results/04_sens/one_per_pool/figures/primary/F4_calibration.png |
| one_per_pool | F5 | Class C log2FC bias vs f; lower panel corrections only. |  | results/04_sens/one_per_pool/figures/primary/F5_classC_lfc_bias.png |
| one_per_pool | F6 | Rho gap: estimated D - D(f0) vs planted gap per seed x scenario (SoupX auto, DecontX all samples; marker-guided without pool 24); lower panel pool 24 marker-guided per sample. | Both panels share one axis range set by the largest value (pool 24 marker-guided overshoot up to ~0.34), which compresses the main panel (gaps 0.02-0.2). | results/04_sens/one_per_pool/figures/primary/F6_rho_gap.png |
| no_pool24 | F1 | Class B FP excess (no Hb) vs f, c = 1 and c = 6 panels; lower panel corrections only on their own y-scale. |  | results/04_sens/no_pool24/figures/primary/F1_classB_FP_excess.png |
| no_pool24 | F2 | Recovery of planted class A and class C genes vs f (y fixed 0-1). |  | results/04_sens/no_pool24/figures/primary/F2_recovery.png |
| no_pool24 | F3 | Trade-off: class C recovery (x) vs class B FP excess (y) at c6_f0.10, c6_f0.20, c1_f0.05; lower panel corrections only. |  | results/04_sens/no_pool24/figures/primary/F3_tradeoff.png |
| no_pool24 | F4 | Calibration: nominal FDR (0.01 / 0.05 / 0.10) vs observed FDP pooled over types and seeds, one panel per scenario. | Not zoomed: None and the OSCA filters reach ~0.8 at c6_f0.20, so the corrections (0.02-0.05) sit on the floor and their calibration differences are not visible. | results/04_sens/no_pool24/figures/primary/F4_calibration.png |
| no_pool24 | F5 | Class C log2FC bias vs f; lower panel corrections only. |  | results/04_sens/no_pool24/figures/primary/F5_classC_lfc_bias.png |
| no_pool24 | F6 | Rho gap: estimated D - D(f0) vs planted gap per seed x scenario (SoupX auto, DecontX all samples; marker-guided without pool 24); lower panel pool 24 marker-guided per sample. | Both panels share one axis range set by the largest value (pool 24 marker-guided overshoot up to ~0.34), which compresses the main panel (gaps 0.02-0.2). | results/04_sens/no_pool24/figures/primary/F6_rho_gap.png |
| soupx_peak | F1 | Class B FP excess (no Hb) vs f, c = 1 and c = 6 panels; lower panel corrections only on their own y-scale. | Caption says c1_f0.10 default-range methods have seeds 3 and 4 only; in this set SoupX runs in all 5 seeds (hard-coded caption). | results/04_sens/soupx_peak/figures/primary/F1_classB_FP_excess.png |
| soupx_peak | F2 | Recovery of planted class A and class C genes vs f (y fixed 0-1). | Caption says c1_f0.10 default-range methods have seeds 3 and 4 only; in this set SoupX runs in all 5 seeds (hard-coded caption). | results/04_sens/soupx_peak/figures/primary/F2_recovery.png |
| soupx_peak | F3 | Trade-off: class C recovery (x) vs class B FP excess (y) at c6_f0.10, c6_f0.20, c1_f0.05; lower panel corrections only. | Caption says c1_f0.10 default-range methods have seeds 3 and 4 only; in this set SoupX runs in all 5 seeds (hard-coded caption). | results/04_sens/soupx_peak/figures/primary/F3_tradeoff.png |
| soupx_peak | F4 | Calibration: nominal FDR (0.01 / 0.05 / 0.10) vs observed FDP pooled over types and seeds, one panel per scenario. | Not zoomed: None and the OSCA filters reach ~0.8 at c6_f0.20, so the corrections (0.02-0.05) sit on the floor and their calibration differences are not visible. Caption says c1_f0.10 default-range methods have seeds 3 and 4 only; in this set SoupX runs in all 5 seeds (hard-coded caption). | results/04_sens/soupx_peak/figures/primary/F4_calibration.png |
| soupx_peak | F5 | Class C log2FC bias vs f; lower panel corrections only. | Caption says c1_f0.10 default-range methods have seeds 3 and 4 only; in this set SoupX runs in all 5 seeds (hard-coded caption). | results/04_sens/soupx_peak/figures/primary/F5_classC_lfc_bias.png |
| soupx_peak | F6 | Rho gap: estimated D - D(f0) vs planted gap per seed x scenario (SoupX auto, DecontX all samples; marker-guided without pool 24); lower panel pool 24 marker-guided per sample. | Both panels share one axis range set by the largest value (pool 24 marker-guided overshoot up to ~0.34), which compresses the main panel (gaps 0.02-0.2). Caption says c1_f0.10 default-range methods have seeds 3 and 4 only; in this set SoupX runs in all 5 seeds (hard-coded caption). | results/04_sens/soupx_peak/figures/primary/F6_rho_gap.png |
| soupx_low10 | F1 | Class B FP excess (no Hb) vs f, c = 1 and c = 6 panels; lower panel corrections only on their own y-scale. | c = 6 only (f0 and c6 scenarios); SoupX fails at c6_f0.20 and in most seeds at c6_f0.05-0.10. | results/04_sens/soupx_low10/figures/primary/F1_classB_FP_excess.png |
| soupx_low10 | F2 | Recovery of planted class A and class C genes vs f (y fixed 0-1). | c = 6 only (f0 and c6 scenarios); SoupX fails at c6_f0.20 and in most seeds at c6_f0.05-0.10. | results/04_sens/soupx_low10/figures/primary/F2_recovery.png |
| soupx_low10 | F3 | Trade-off: class C recovery (x) vs class B FP excess (y) at c6_f0.10, c6_f0.20, c1_f0.05; lower panel corrections only. | c = 6 only (f0 and c6 scenarios); SoupX fails at c6_f0.20 and in most seeds at c6_f0.05-0.10. | results/04_sens/soupx_low10/figures/primary/F3_tradeoff.png |
| soupx_low10 | F4 | Calibration: nominal FDR (0.01 / 0.05 / 0.10) vs observed FDP pooled over types and seeds, one panel per scenario. | Not zoomed: None and the OSCA filters reach ~0.8 at c6_f0.20, so the corrections (0.02-0.05) sit on the floor and their calibration differences are not visible. c = 6 only (f0 and c6 scenarios); SoupX fails at c6_f0.20 and in most seeds at c6_f0.05-0.10. | results/04_sens/soupx_low10/figures/primary/F4_calibration.png |
| soupx_low10 | F5 | Class C log2FC bias vs f; lower panel corrections only. | c = 6 only (f0 and c6 scenarios); SoupX fails at c6_f0.20 and in most seeds at c6_f0.05-0.10. | results/04_sens/soupx_low10/figures/primary/F5_classC_lfc_bias.png |
| soupx_low10 | F6 | Rho gap: estimated D - D(f0) vs planted gap per seed x scenario (SoupX auto, DecontX all samples; marker-guided without pool 24); lower panel pool 24 marker-guided per sample. | Both panels share one axis range set by the largest value (pool 24 marker-guided overshoot up to ~0.34), which compresses the main panel (gaps 0.02-0.2). c = 6 only (f0 and c6 scenarios); SoupX fails at c6_f0.20 and in most seeds at c6_f0.05-0.10. | results/04_sens/soupx_low10/figures/primary/F6_rho_gap.png |
| regress_default | F1 | Class B FP excess (no Hb) vs f, c = 1 and c = 6 panels; lower panel corrections only on their own y-scale. |  | results/04_sens/regress_default/figures/primary/F1_classB_FP_excess.png |
| regress_default | F2 | Recovery of planted class A and class C genes vs f (y fixed 0-1). |  | results/04_sens/regress_default/figures/primary/F2_recovery.png |
| regress_default | F3 | Trade-off: class C recovery (x) vs class B FP excess (y) at c6_f0.10, c6_f0.20, c1_f0.05; lower panel corrections only. |  | results/04_sens/regress_default/figures/primary/F3_tradeoff.png |
| regress_default | F4 | Calibration: nominal FDR (0.01 / 0.05 / 0.10) vs observed FDP pooled over types and seeds, one panel per scenario. | Not zoomed: None and the OSCA filters reach ~0.8 at c6_f0.20, so the corrections (0.02-0.05) sit on the floor and their calibration differences are not visible. | results/04_sens/regress_default/figures/primary/F4_calibration.png |
| regress_default | F5 | Class C log2FC bias vs f; lower panel corrections only. |  | results/04_sens/regress_default/figures/primary/F5_classC_lfc_bias.png |
| regress_default | F6 | Rho gap: estimated D - D(f0) vs planted gap per seed x scenario (SoupX auto, DecontX all samples; marker-guided without pool 24); lower panel pool 24 marker-guided per sample. | Both panels share one axis range set by the largest value (pool 24 marker-guided overshoot up to ~0.34), which compresses the main panel (gaps 0.02-0.2). | results/04_sens/regress_default/figures/primary/F6_rho_gap.png |

PNG size: F1 / F5 1800 x 1680, F2 1800 x 1300, F3 2000 x 1680, F4 2200 x 1200, F6 2000 x 1700 px (200 dpi at 9-11 in wide; report size, copied unchanged). Primary-version PNGs of the grid and the five sets are copied to results/04_report/figures/<set>_<file>.png; robust versions and PDFs stay in place (paths in csv/7_figures.csv). regress_default is the regression run of the sensitivity code (identical to the grid), not a result.
