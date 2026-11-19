# Phase 5 diagnostic: source numbers

Every number in the [Phase 5 report](../phase5_report.md) comes from this file. It is the Phase 5 pack compiled on 2026-10-24 (`results/05_report/phase5_pack.md`), edited for publication: references to private working notes were replaced by decision-log references, "user" was changed to "author", one phrase was corrected to match the reports (the 0.70 bar is the early-stop threshold), and vertical bars inside table cells were escaped so the tables display. No value was changed.

Paths under `results/` and `data/` are files that a full run writes; they are not in this repository (see `docs/REPRODUCE.md`). Commit identifiers refer to the development repository, which is archived privately (see the decision log). "Decision log" means `docs/decision_log.md`, cited by date.

**Status: STOPPED in development (early-stop rule, 2026-10-24).** The best development candidate, C1 (S1 bimodality OR the tools' capped SoupX automatic minus marker-guided disagreement), reached an out-of-fold sample-level sensitivity of **0.659** (cluster bootstrap 0.477-0.892) at 0.923 specificity on contaminated matched negatives, below the early-stop threshold of 0.70 (set before the candidates were computed). **No Tier 1 data was generated**; no rescue was attempted. Reported as "did not reach the bar in development".

Everything below is development data (Phase 4 / 4b / Phase 5 step-2 outputs, seeds 1-5, 11 physical samples). Tal1 was not touched in step 3. Numbers are copied from the source files named under each section by a script, not retyped.

## 1. Frozen design (summary) and amendments

Design `docs/phase5_design.md`, AGREED and frozen 2026-10-23 (decision 44 in the decision log).

- **Question.** From data a user has, can a corrected group comparison be trusted? Judged at the sample level (does a sample's empty-droplet soup misrepresent the ambient RNA in its cells?) and the comparison level (will correction leave inflated false positives, S2 failure, in one-group scenarios?). The E1 pattern and the gene level were descriptive only.
- **Sample truth.** Exposure = JSD (bits) between the soup composition added to cells and that added to empties. Positive: JSD >= tau_j (per sample, the 4b w_cell 0.25 level, 0.0038-0.0068 bits). Negative: matched (primary grid, equal contamination; f0 reported separately). Between: excluded.
- **Comparison truth.** A judged correction fails S2 if class B excess without Hb > 10% of None's AND > 5 genes. Judged: SoupX automatic, SoupX marker-guided, DecontX (data clusters), OSCA subtraction.
- **Signals.** S1 contamination estimates across marker sets (flat-prior full-range posteriors: Hb, SoupX automatic, data-derived sets); S2 residual soup after SoupX automatic; S3 between-sample soup distance; S4 estimate vs empty-droplet depth; S5 soup-range validity. Real-data-computable inputs only.
- **Go / no-go (Tier 1, never reached).** (a) sensitivity >= 0.80 at specificity >= 0.90, bootstrap lower bound >= 0.60; (b) >= 0.70 per unseen family; (c) comparison level flags >= 80% of S2 failures with <= 20% false alarms; (d) beats the best single signal; (e) Tal1 knockouts flagged.

**Amendments after the freeze** (dated decision-log entries; also listed in the design):

| Date | Amendment / decision |
|---|---|
| 2026-10-23 | FastCAR primary not run in Tier 1 (neither judged nor a signal input; saves ~8 h). |
| 2026-10-23 | Development reports the bootstrap CI width as information; the 0.60 floor stays unless changed before Tier 1 and only if structurally unreachable. |
| 2026-10-24 | Note, no rule change: data-derived marker sets can be absent at the heaviest contamination (recorded as a state, Hb still computed); Hb can have 0 usable cells; cells_passing (incl. 0) is an explicit feature value. |
| 2026-10-24 | Step-3 rules (author): development data only; Tal1 untouched; leave-one-physical-sample-out CV; few candidates, each logged before its performance is read; special states as explicit values. |
| 2026-10-24 | Uniform availability rule (author): no feature whose availability differs by scenario family may enter a score; data-arising states allowed. |
| 2026-10-24 | Before 3c (author): S4 and S5 dropped; no sample- or pool-specific features or exclusions; early-stop rule (best candidate < 0.70 -> stop before Tier 1); candidates C1-C4 and the comparison rule fixed. |
| 2026-10-24 | Phase 5 STOPPED in development: the early-stop rule triggered (C1 0.659). |

*Source: `docs/phase5_design.md`; decision log*

## 2. Decision timeline

| Date | Event | Commit(s) |
|---|---|---|
| 2026-10-21 | Phase 5 revised after 4b: trust diagnostic (soup mismatch, between-sample soup differences) | f6a4cf1 |
| 2026-10-23 | Design draft and feasibility checks 05a | b171456 |
| 2026-10-23 | Open items 1-10 decided; design AGREED and frozen | 6fb057a |
| 2026-10-23 | Step 2 code and checks; FastCAR out of Tier 1; bootstrap floor rule | 605d1f1 |
| 2026-10-24 | Step 2 stopped at c2_chk_de (check-script bug); fixed with controls | 1a2c026, 0b4ebb9 |
| 2026-10-24 | 10 signal units missing the Hb set found; summary-reading fixes | 699dcb5, d5bc64d, 5b1af93 |
| 2026-10-24 | Signal fix (zero qualifying sets = state; Hb always tabled); 10 units rerun; step 2 complete | 919b010, f1b9923, 6f21a94 |
| 2026-10-24 | Step-3 rules and 3a definitions logged; 3a tables built | 8280783, 4eab90b |
| 2026-10-24 | Availability rule; data-cluster methods on eq; 3a v2 | 5293503, 8bd2ff5, bf01fca |
| 2026-10-24 | 3a accepted; ceiling note; 3b plan logged (and clarified) before computing | 5b5339e, 70e7d9b |
| 2026-10-24 | 3b computed and logged | 3c62198, 9277344 |
| 2026-10-24 | 3c decisions logged before computing; 3c computed; early-stop rule triggered | 1456f79, e77e05e, 567c1ba |
| 2026-10-24 | Phase 5 closed (this pack) | 22d43d3 |

*Source: development repository history; decision log*

## 3. Checkpoint 3a: units, labels and availability

474 sample units (the step-2 signal units): primary grid 251 (f0 all 11 per seed; c1 / c6 group B), eq_c6_f0.05 55, mismatch 168. 260 comparison units (4 judged corrections x 13 one-group contaminated scenarios x 5 seeds).

### Sample units per scenario and label

| Set | Scenario | Units | Positive | Neg. contaminated matched | Neg. f0 | Excluded |
|---|---|---|---|---|---|---|
| f0 | f0 | 55 | 0 | 0 | 55 | 0 |
| primary | c1_f0.02 | 28 | 0 | 28 | 0 | 0 |
| primary | c1_f0.05 | 28 | 0 | 28 | 0 | 0 |
| primary | c1_f0.10 | 28 | 0 | 28 | 0 | 0 |
| primary | c6_f0.02 | 28 | 0 | 28 | 0 | 0 |
| primary | c6_f0.05 | 28 | 0 | 28 | 0 | 0 |
| primary | c6_f0.10 | 28 | 0 | 28 | 0 | 0 |
| primary | c6_f0.20 | 28 | 0 | 28 | 0 | 0 |
| eq | eq_c6_f0.05 | 55 | 0 | 55 | 0 | 0 |
| mm | mm_w0.00_c6_f0.10 | 28 | 28 | 0 | 0 | 0 |
| mm | mm_w0.25_c6_f0.10 | 28 | 28 | 0 | 0 | 0 |
| mm | mm_w0.75_c6_f0.10 | 28 | 7 | 0 | 0 | 21 |
| mm | mm_w1.00_c6_f0.10 | 28 | 28 | 0 | 0 | 0 |
| mm | mm_w0.25_c6_f0.05 | 28 | 28 | 0 | 0 | 0 |
| mm | mm_w0.75_c6_f0.05 | 28 | 7 | 0 | 0 | 21 |

Total: 474 units; 126 positive; 251 contaminated matched negatives; 55 f0 negatives; 42 excluded (mm_w0.75 below tau_j).

*Source: `results/05_dev/3a/counts_sample.csv`*

### Per physical sample

| Sample | Pool | Units | Positive | Neg. contaminated | Neg. f0 | Excluded |
|---|---|---|---|---|---|---|
| 16 | 13 | 49 | 12 | 26 | 5 | 6 |
| 17 | 14 | 36 | 8 | 19 | 5 | 4 |
| 24 | 19 | 62 | 16 | 33 | 5 | 8 |
| 25 | 19 | 23 | 4 | 12 | 5 | 2 |
| 28 | 21 | 49 | 12 | 26 | 5 | 6 |
| 29 | 22 | 23 | 4 | 12 | 5 | 2 |
| 33 | 24 | 49 | 12 | 26 | 5 | 6 |
| 34 | 24 | 49 | 12 | 26 | 5 | 6 |
| 35 | 24 | 23 | 4 | 12 | 5 | 2 |
| 36 | 25 | 62 | 24 | 33 | 5 | 0 |
| 37 | 26 | 49 | 18 | 26 | 5 | 0 |

*Source: `results/05_dev/3a/counts_physical.csv`*

### Comparison units: S2 status, matched vs mismatch

| Method | Scenarios | Units | S2 fails | S2 holds | Tool failure |
|---|---|---|---|---|---|
| decontx | matched (primary grid) | 35 | 1 | 34 | 0 |
| osca_subtract | matched (primary grid) | 35 | 1 | 31 | 3 |
| soupx_auto | matched (primary grid) | 35 | 4 | 28 | 3 |
| soupx_hb | matched (primary grid) | 35 | 1 | 31 | 3 |
| decontx | mismatch | 30 | 11 | 19 | 0 |
| osca_subtract | mismatch | 30 | 9 | 21 | 0 |
| soupx_auto | mismatch | 30 | 21 | 9 | 0 |
| soupx_hb | mismatch | 30 | 9 | 18 | 3 |

*Source: `results/05_dev/3a/counts_comparison_split.csv`; `results/05_dev/3a/counts_comparison.csv (per scenario)`*

### Availability rule

No feature whose availability differs by scenario family may enter a score; data-arising states are allowed. To make availability uniform, SoupX marker-guided and DecontX with data clusters were run on the 55 eq units (identity checks 55 / 55: cluster-independent parts = atlas run; clusters, SoupX automatic rho and S2 pseudo-bulks = the signal units). After the rebuild every NA arises from a data-arising state and **no feature is unavailable in a whole family**. Features available below 100% in some family:

| Feature | f0 | Primary | eq | mm |
|---|---|---|---|---|
| s1_rhoEst | 1 | 0.985 | 1 | 1 |
| s1_auto_peak | 1 | 0.985 | 1 | 1 |
| s1_auto_npeaks | 1 | 0.985 | 1 | 1 |
| s1_auto_peak2_ratio | 1 | 0.985 | 1 | 1 |
| s1_auto_mass_lt_0.01 | 1 | 0.985 | 1 | 1 |
| s1_hb_peak | 1 | 0.985 | 1 | 0.946 |
| s1_hb_npeaks | 1 | 0.985 | 1 | 0.946 |
| s1_hb_peak2_ratio | 1 | 0.985 | 1 | 0.946 |
| s1_hb_mass_lt_0.01 | 1 | 0.985 | 1 | 0.946 |
| s1_hb_cells | 1 | 0.985 | 1 | 1 |
| s1_p1_peak | 1 | 0.934 | 1 | 1 |
| s1_p1_npeaks | 1 | 0.934 | 1 | 1 |
| s1_p1_peak2_ratio | 1 | 0.934 | 1 | 1 |
| s1_p1_mass_lt_0.01 | 1 | 0.934 | 1 | 1 |
| s1_p1_cells | 1 | 0.934 | 1 | 1 |
| s1_p2_peak | 1 | 0.883 | 0.909 | 0.952 |
| s1_p2_npeaks | 1 | 0.883 | 0.909 | 0.952 |
| s1_p2_peak2_ratio | 1 | 0.883 | 0.909 | 0.952 |
| s1_p2_mass_lt_0.01 | 1 | 0.883 | 0.909 | 0.952 |
| s1_p2_cells | 1 | 0.883 | 0.909 | 0.952 |
| s1_p3_peak | 1 | 0.781 | 0.909 | 0.845 |
| s1_p3_npeaks | 1 | 0.781 | 0.909 | 0.845 |
| s1_p3_peak2_ratio | 1 | 0.781 | 0.909 | 0.845 |
| s1_p3_mass_lt_0.01 | 1 | 0.781 | 0.909 | 0.845 |
| s1_p3_cells | 1 | 0.781 | 0.909 | 0.845 |
| s1_n_candidate_sets | 1 | 0.985 | 1 | 1 |
| s1_sets_n_posterior | 1 | 0.985 | 1 | 1 |
| s1_sets_peak_min | 1 | 0.934 | 1 | 1 |
| s1_sets_peak_median | 1 | 0.934 | 1 | 1 |
| s1_sets_peak_max | 1 | 0.934 | 1 | 1 |
| s1_hb_minus_auto | 1 | 0.985 | 1 | 0.946 |
| s1_protomed_minus_auto | 1 | 0.934 | 1 | 1 |
| s1_spread | 1 | 0.985 | 1 | 1 |
| s2_removed_frac | 1 | 0.985 | 1 | 1 |
| s2_hb_resid_rho | 1 | 0.985 | 1 | 0.946 |
| s2_hb_resid_frac | 1 | 0.985 | 1 | 0.946 |
| s2_hb_resid_jsd | 0.964 | 0.985 | 1 | 0.911 |
| s2_sets_resid_rho | 1 | 0.934 | 1 | 1 |
| s2_sets_resid_frac | 1 | 0.934 | 1 | 1 |
| s2_sets_resid_jsd | 1 | 0.923 | 1 | 1 |
| s3_jsd | 1 | 0.985 | 1 | 1 |
| s3_cos | 1 | 0.985 | 1 | 1 |
| s3_n_rest | 1 | 0.985 | 1 | 1 |
| s3_z | 1 | 0.985 | 1 | 1 |
| s4_soupx_auto_log2ratio | 1 | 0.985 | 1 | 1 |
| s4_soupx_auto_z | 1 | 0.985 | 1 | 1 |
| s4_soupx_hb_log2ratio | 1 | 0.985 | 1 | 0.982 |
| s4_soupx_hb_z | 1 | 0.985 | 1 | 0.982 |
| b_auto_minus_hb | 1 | 0.985 | 1 | 0.982 |

*Source: `results/05_dev/3a/availability_by_family.csv`; `results/05_dev/3a/missingness.csv`; `results/checks/05c_eq_datacl/summary.txt`*

## 4. S2-failure ceiling for criterion (c)

7 of the 57 development S2 failures arise **without any mismatch** (matched primary grid), so a perfect mismatch detector reaches at most 50 / 57 = **0.877** on criterion (c) in development. All are at c1_f0.02 and only just clear the "> 5 genes" floor:

| Comparison | Excess (method) | Excess (None) | Ratio |
|---|---|---|---|
| seed2/c1_f0.02/soupx_auto | 6 | 59 | 0.102 |
| seed2/c1_f0.02/soupx_hb | 6 | 59 | 0.102 |
| seed2/c1_f0.02/osca_subtract | 7 | 59 | 0.119 |
| seed3/c1_f0.02/soupx_auto | 12 | 45 | 0.267 |
| seed4/c1_f0.02/soupx_auto | 8 | 30 | 0.267 |
| seed5/c1_f0.02/soupx_auto | 7 | 46 | 0.152 |
| seed5/c1_f0.02/decontx | 6 | 46 | 0.130 |

Tier 1 would have had no c1_f0.02 (its matched judged scenarios are c6_f0.05, c6_f0.10 and a_w0.50); development had 0 S2 failures in 40 units at c6_f0.05 / c6_f0.10, so no matched-failure ceiling was expected there (a_w0.50 has no development analogue). The sub-threshold mismatch scenarios could still produce comparison failures without a sample-level positive (development analogue mm_w0.75: 8 / 40).

*Source: `results/05_dev/3a/comparison_units.csv`; decision log, 2026-10-24 (ceiling)*

## 5. Checkpoint 3b: single-signal baselines (sample level)

Leave-one-physical-sample-out: for each held-out sample the threshold gives 0.90 specificity on the other 10 samples' contaminated matched negatives; sensitivity pooled over held-out positives. Excluded band not scored; the 3 soup-undefined units (sample 28 c1_f0.10, seeds 1, 2, 5) not scored by S1-S4 / (ii). Hb unusable (cells_passing 0; marker-guided tool failure) = flagged for the Hb-based baselines. Bootstrap: 11 physical samples, 2,000 resamples, seed 20261024. Plan logged before computing (decision log, 2026-10-24).

### 3b: overall (out-of-fold)

|  | Pos | Neg contam | Neg f0 | Sensitivity | Bootstrap CI | Wilson | Spec contam | Spec CI | Spec f0 | AUROC |
|---|---|---|---|---|---|---|---|---|---|---|
| S1 disagreement \|Hb - ref\| | 126 | 248 | 55 | 0.119 | 0.054-0.194 | 0.073-0.187 | 0.887 | 0.739-1 | 1 | 0.536 |
| S1 bimodality (auto peak2 ratio) | 126 | 248 | 55 | 0.516 | 0.324-0.778 | 0.429-0.601 | 0.879 | 0.773-0.954 | 0.836 | 0.679 |
| S2 residual | 126 | 248 | 55 | 0.175 | 0.123-0.229 | 0.118-0.25 | 0.871 | 0.721-1 | 1 | 0.544 |
| S3 robust z | 126 | 248 | 55 | 0.024 | 0-0.058 | 0.008-0.068 | 0.895 | 0.801-0.97 | 0.818 | 0.468 |
| S4 abs log2(rho / implied) | 126 | 248 | 55 | 0.032 | 0-0.07 | 0.012-0.079 | 0.887 | 0.824-0.948 | 1 | 0.381 |
| S5 peak outside range | 126 | 251 | 55 | 0 | 0-0 | 0-0.03 | 1 | 1-1 | 1 | 0.492 |
| (ii) tools' auto - Hb | 126 | 248 | 55 | 0.238 | 0.183-0.308 | 0.172-0.32 | 0.875 | 0.732-1 | 1 | 0.593 |

*Source: `results/05_dev/3b/overall.csv`*

### 3b: sensitivity per mismatch level

| Scenario | S1 disagreement \|Hb - ref\| | S1 bimodality (auto peak2 ratio) | S2 residual | S3 robust z | S4 abs log2(rho / implied) | S5 peak outside range | (ii) tools' auto - Hb |
|---|---|---|---|---|---|---|---|
| mm_w0.00_c6_f0.10 | 0 | 1 | 0 | 0 | 0 | 0 | 0.143 |
| mm_w0.25_c6_f0.10 | 0 | 0.536 | 0 | 0 | 0.107 | 0 | 0 |
| mm_w0.75_c6_f0.10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| mm_w1.00_c6_f0.10 | 0.536 | 0.321 | 0.786 | 0 | 0 | 0 | 0.929 |
| mm_w0.25_c6_f0.05 | 0 | 0.464 | 0 | 0.071 | 0.036 | 0 | 0 |
| mm_w0.75_c6_f0.05 | 0 | 0 | 0 | 0.143 | 0 | 0 | 0 |

*Source: `results/05_dev/3b/by_level.csv`*

### 3b: sensitivity per w side

| Side | S1 disagreement \|Hb - ref\| | S1 bimodality (auto peak2 ratio) | S2 residual | S3 robust z | S4 abs log2(rho / implied) | S5 peak outside range | (ii) tools' auto - Hb |
|---|---|---|---|---|---|---|---|
| w < 0.5 | 0 | 0.667 | 0 | 0.024 | 0.048 | 0 | 0.048 |
| w > 0.5 | 0.357 | 0.214 | 0.524 | 0.024 | 0 | 0 | 0.619 |

*Source: `results/05_dev/3b/by_side.csv`*

### 3b: per held-out physical sample (sensitivity / contaminated-matched specificity)

| Sample | S1 disagreement \|Hb - ref\| | S1 bimodality (auto peak2 ratio) | S2 residual | S3 robust z | S4 abs log2(rho / implied) | S5 peak outside range | (ii) tools' auto - Hb |
|---|---|---|---|---|---|---|---|
| 16 | 0 / 1 | 0.75 / 0.615 | 0 / 1 | 0 / 1 | 0 / 1 | 0 / 1 | 0.25 / 1 |
| 17 | 0 / 1 | 1 / 0.947 | 0 / 1 | 0.125 / 0.579 | 0 / 0.895 | 0 / 1 | 0 / 1 |
| 24 | 0.188 / 1 | 1 / 0.939 | 0.25 / 1 | 0 / 1 | 0 / 1 | 0 / 1 | 0.25 / 1 |
| 25 | 0 / 1 | 1 / 1 | 0.25 / 1 | 0 / 1 | 0 / 0.917 | 0 / 1 | 0.25 / 1 |
| 28 | 0.25 / 1 | 0.75 / 0.87 | 0.25 / 1 | 0 / 1 | 0.083 / 1 | 0 / 1 | 0.25 / 1 |
| 29 | 0.25 / 1 | 0.75 / 0.417 | 0.25 / 1 | 0 / 1 | 0 / 0.833 | 0 / 1 | 0.25 / 1 |
| 33 | 0.25 / 0.615 | 0.25 / 0.962 | 0.25 / 0.462 | 0 / 0.808 | 0 / 0.769 | 0 / 1 | 0.417 / 0.462 |
| 34 | 0.25 / 0.346 | 0.333 / 0.808 | 0.25 / 0.385 | 0 / 0.808 | 0 / 0.731 | 0 / 1 | 0.333 / 0.423 |
| 35 | 0.25 / 0.917 | 0.25 / 0.917 | 0.25 / 0.833 | 0 / 0.5 | 0 / 0.75 | 0 / 1 | 0.5 / 0.833 |
| 36 | 0 / 1 | 0.208 / 1 | 0.125 / 1 | 0 / 0.97 | 0.125 / 0.879 | 0 / 1 | 0.167 / 1 |
| 37 | 0.056 / 1 | 0.167 / 1 | 0.167 / 1 | 0.111 / 0.962 | 0 / 0.885 | 0 / 1 | 0.167 / 1 |

*Source: `results/05_dev/3b/by_sample.csv`*

Observations: out-of-fold specificity (0.871-0.895) falls below the 0.90 set in training because held-out samples differ; pool 24 (samples 33, 34, 35) drives it for the Hb-based baselines. Bimodality covers w < 0.5, the Hb-based signals w > 0.5; nothing covers the w0.75 positives (samples 36, 37). Best single signal: S1 bimodality (0.516).

## 6. Checkpoint 3c: candidates C1-C4

C1 = S1 bimodality OR (ii); C2 = S1 bimodality OR S2; C3 = S1 bimodality OR (ii) OR S2 (thresholds chosen jointly per training fold: highest training sensitivity with OR specificity >= 0.90); C4 = ridge logistic on S1 bimodality, (ii), S2, S1 disagreement, S3 + indicators (Hb cells_passing 0, no qualifying set), lambda by inner leave-one-sample-out log-loss. Same CV and bootstrap as 3b. Fixed and logged before computing (decision log, 2026-10-24, commit 1456f79).

### 3c: overall (out-of-fold)

|  | Pos | Neg contam | Neg f0 | Sensitivity | Bootstrap CI | Wilson | Spec contam | Spec CI | Spec f0 | AUROC |
|---|---|---|---|---|---|---|---|---|---|---|
| C1 bimodality OR (ii) | 126 | 248 | 55 | 0.659 | 0.477-0.892 | 0.572-0.736 | 0.923 | 0.857-0.973 | 0.873 | NA |
| C2 bimodality OR S2 | 126 | 248 | 55 | 0.595 | 0.394-0.85 | 0.508-0.677 | 0.863 | 0.733-0.968 | 0.909 | NA |
| C3 bimodality OR (ii) OR S2 | 126 | 248 | 55 | 0.659 | 0.477-0.892 | 0.572-0.736 | 0.907 | 0.808-0.973 | 0.873 | NA |
| C4 ridge logistic | 126 | 248 | 55 | 0.579 | 0.397-0.817 | 0.492-0.662 | 0.871 | 0.74-0.983 | 0.909 | 0.821 |

*Source: `results/05_dev/3c/overall.csv`*

### 3c: sensitivity per mismatch level

| Scenario | C1 bimodality OR (ii) | C2 bimodality OR S2 | C3 bimodality OR (ii) OR S2 | C4 ridge logistic |
|---|---|---|---|---|
| mm_w0.00_c6_f0.10 | 1 | 1 | 1 | 0.893 |
| mm_w0.25_c6_f0.10 | 0.5 | 0.5 | 0.5 | 0.571 |
| mm_w0.75_c6_f0.10 | 0 | 0 | 0 | 0 |
| mm_w1.00_c6_f0.10 | 1 | 0.714 | 1 | 0.679 |
| mm_w0.25_c6_f0.05 | 0.464 | 0.464 | 0.464 | 0.464 |
| mm_w0.75_c6_f0.05 | 0 | 0 | 0 | 0 |

*Source: `results/05_dev/3c/by_level.csv`*

### 3c: sensitivity per w side

| Side | C1 bimodality OR (ii) | C2 bimodality OR S2 | C3 bimodality OR (ii) OR S2 | C4 ridge logistic |
|---|---|---|---|---|
| w < 0.5 | 0.655 | 0.655 | 0.655 | 0.643 |
| w > 0.5 | 0.667 | 0.476 | 0.667 | 0.452 |

*Source: `results/05_dev/3c/by_side.csv`*

### 3c: per held-out physical sample (sensitivity / contaminated-matched specificity)

| Sample | C1 bimodality OR (ii) | C2 bimodality OR S2 | C3 bimodality OR (ii) OR S2 | C4 ridge logistic |
|---|---|---|---|---|
| 16 | 1 / 0.923 | 0.75 / 0.923 | 1 / 0.923 | 1 / 1 |
| 17 | 1 / 0.947 | 1 / 0.947 | 1 / 0.947 | 0.875 / 1 |
| 24 | 1 / 0.939 | 1 / 0.939 | 1 / 0.939 | 1 / 0.939 |
| 25 | 1 / 1 | 1 / 1 | 1 / 1 | 1 / 1 |
| 28 | 1 / 1 | 1 / 1 | 1 / 1 | 0.75 / 1 |
| 29 | 0.75 / 0.917 | 0.75 / 0.917 | 0.75 / 0.917 | 0.75 / 0.917 |
| 33 | 0.5 / 0.846 | 0.5 / 0.577 | 0.5 / 0.846 | 0.417 / 0.5 |
| 34 | 0.5 / 0.692 | 0.5 / 0.423 | 0.5 / 0.538 | 0.167 / 0.462 |
| 35 | 0.5 / 0.917 | 0.5 / 0.833 | 0.5 / 0.917 | 0.5 / 0.833 |
| 36 | 0.333 / 1 | 0.25 / 1 | 0.333 / 1 | 0.417 / 1 |
| 37 | 0.333 / 1 | 0.167 / 1 | 0.333 / 1 | 0.167 / 1 |

*Source: `results/05_dev/3c/by_sample.csv`*

### 3c: comparison level

A one-group comparison is flagged if any of its group B samples is flagged (each sample's own out-of-fold flag; excluded-band units included; not-scored units contribute no flag); tool-failure comparisons not judged.

| Candidate | Method | S2 failures flagged | False alarms on S2 holds |
|---|---|---|---|
| C1 | decontx | 11 / 12 (0.917) | 30 / 53 (0.566) |
| C1 | osca_subtract | 10 / 10 (1) | 31 / 52 (0.596) |
| C1 | soupx_auto | 22 / 25 (0.88) | 19 / 37 (0.514) |
| C1 | soupx_hb | 10 / 10 (1) | 28 / 49 (0.571) |
| C2 | decontx | 11 / 12 (0.917) | 36 / 53 (0.679) |
| C2 | osca_subtract | 10 / 10 (1) | 37 / 52 (0.712) |
| C2 | soupx_auto | 22 / 25 (0.88) | 25 / 37 (0.676) |
| C2 | soupx_hb | 10 / 10 (1) | 34 / 49 (0.694) |
| C3 | decontx | 11 / 12 (0.917) | 31 / 53 (0.585) |
| C3 | osca_subtract | 10 / 10 (1) | 32 / 52 (0.615) |
| C3 | soupx_auto | 22 / 25 (0.88) | 20 / 37 (0.541) |
| C3 | soupx_hb | 10 / 10 (1) | 29 / 49 (0.592) |
| C4 | decontx | 11 / 12 (0.917) | 38 / 53 (0.717) |
| C4 | osca_subtract | 10 / 10 (1) | 39 / 52 (0.75) |
| C4 | soupx_auto | 23 / 25 (0.92) | 26 / 37 (0.703) |
| C4 | soupx_hb | 10 / 10 (1) | 36 / 49 (0.735) |
| C1 | all | 53 / 57 (0.93) | 108 / 191 (0.565) |
| C2 | all | 53 / 57 (0.93) | 132 / 191 (0.691) |
| C3 | all | 53 / 57 (0.93) | 112 / 191 (0.586) |
| C4 | all | 54 / 57 (0.947) | 139 / 191 (0.728) |

*Source: `results/05_dev/3c/comparison.csv`; `results/05_dev/3c/comparison_units_flags.csv`*

| Candidate | Scenarios | S2 failures flagged | False alarms on S2 holds |
|---|---|---|---|
| C1 | matched (primary grid) | 3 / 7 | 41 / 124 |
| C1 | mismatch | 50 / 50 | 67 / 67 |
| C2 | matched (primary grid) | 3 / 7 | 65 / 124 |
| C2 | mismatch | 50 / 50 | 67 / 67 |
| C3 | matched (primary grid) | 3 / 7 | 45 / 124 |
| C3 | mismatch | 50 / 50 | 67 / 67 |
| C4 | matched (primary grid) | 4 / 7 | 72 / 124 |
| C4 | mismatch | 50 / 50 | 67 / 67 |

**Why the false-alarm share is high.** Two sources (C1): (1) *mismatch comparisons where the correction held S2* (67 / 67 flagged): their group B samples are genuine sample-level positives, so the comparison is flagged although the correction passed - a sample-level mismatch detector cannot separate mismatch that harms DE from mismatch that does not; (2) *matched comparisons* (41 / 124 flagged): a comparison contains 5-6 group B samples and is flagged if any one is a sample-level false positive; at C1's ~8% per-sample false-positive rate the chance is about 1 - 0.92^5-6 = 0.34-0.39. Criterion (c) allows <= 0.20 overall. Matched S2 failures are flagged only through (2) (3 / 7); mismatch failures 50 / 50.

*Source: `results/05_dev/3c/comparison_units_flags.csv`*

**Best candidate:** C1, out-of-fold sensitivity 0.659 (bootstrap 0.477-0.892), contaminated specificity 0.923. **Early-stop rule (< 0.70): triggered.**

*Source: `results/05_dev/3c/summary.txt`; `results/05_dev/3c/folds.csv (per-fold thresholds, lambda, coefficients)`*

## 7. Dropped signals

- **S4** (estimate vs empty-droplet depth). As defined, |log2(SoupX automatic rho / (peak_t / median cell library))| measures a near-constant tool / depth ratio, not mismatch: the depth-implied rho is 0.7e-3 to 2.3e-3 in every contaminated development scenario (peak_t 12-19 UMIs, 45 at f0) while SoupX rho is 0.05-0.23; tools also run 7-18x above the c = 1 depth-implied rho in Phase 4. 3b: sensitivity 0.032, AUROC 0.381, LOSO thresholds |log2| 7.5-7.8. Dropped before 3c (author).
- **S5** (soup-range validity). The peak window lies outside the default range in 60 / 251 contaminated matched negatives (24%) and 25 / 55 f0, so flagging "outside" cannot keep specificity >= 0.90; by rule it flags nothing (3b sensitivity 0.000, AUROC 0.492), equivalent to "always trust". Dropped before 3c (author).
- **S3** was kept for 3c (in C4 only) subject to its drop rule in 3d, which was never reached.
- **S2** drop rule (adds < 0.05 sensitivity over the other signals) was never formally applied (3d not reached); in 3c the S2 arm added nothing to C1 (C3 = C1 sensitivity, lower specificity).

*Source: `results/05_dev/3b/overall.csv`; `results/05_dev/3b/thresholds.csv`; `results/05_dev/3a/sample_units.csv`; `decision log, 2026-10-24`*

## 8. Data-arising states

- **Hb 0 usable cells** (9 units): estimateNonExpressingCells with maximum contamination 0.8 (frozen) finds no Hb-free cluster. Recorded as cells_passing 0 (explicit), no Hb curve. Scored as flagged by the Hb-based baselines. Units: seed1/mm_w0.75_c6_f0.10/sample34, seed1/mm_w1.00_c6_f0.10/sample33, seed1/mm_w1.00_c6_f0.10/sample34, seed3/mm_w0.75_c6_f0.10/sample34, seed3/mm_w1.00_c6_f0.10/sample34, seed4/mm_w0.75_c6_f0.10/sample34, seed4/mm_w1.00_c6_f0.10/sample33, seed4/mm_w1.00_c6_f0.10/sample34, seed5/mm_w1.00_c6_f0.10/sample33. The method step (SoupX default 1.0) fails only on sample 34 at w1.00 ("useToEst must not be all FALSE").
- **No qualifying data-derived set** (10 units, all c6_f0.20): no quickMarkers gene passes the soup >= 0.9-quantile filter; recorded as the state "no data-derived set qualifies" (after a script fix that also made the Hb set always computed; 10 units rerun, 3 unaffected units identical). Units: seed1/c6_f0.20/sample28, seed2/c6_f0.20/sample28, seed2/c6_f0.20/sample29, seed2/c6_f0.20/sample35, seed2/c6_f0.20/sample36, seed3/c6_f0.20/sample36, seed3/c6_f0.20/sample37, seed4/c6_f0.20/sample36, seed5/c6_f0.20/sample28, seed5/c6_f0.20/sample36.
- **Soup undefined** (3 units: seed1/c1_f0.10/sample28, seed2/c1_f0.10/sample28, seed5/c1_f0.10/sample28): no UMIs in 0 < UMIs < 100; S1-S4 not computed; not scored (counted); the same units are tool failures for SoupX automatic, marker-guided and OSCA at the comparison level.
- **Prototype sets absent** (p2 no_set 23, p3 no_set 61 units): fewer than 2 / 3 clusters with qualifying markers; availability differs by family only through the data.
- **S2 no leftover** (Hb 8, sets 2 units): SoupX removed every counted gene of the set; residual recorded as 0.

*Source: `results/05_dev/3a/sample_units.csv`; `results/checks/05b_step2/summary.txt`; `results/checks/05b_step2/sets_rerun.txt`*

## 9. Compute used (Phase 5 development)

| Step list (logs) | What | Steps | Hours | Max peak anon GiB |
|---|---|---|---|---|
| 2_checks | step-2 regression / determinism checks | 11 | 0.23 | 5.07 |
| 2_first5 | first 5 S2 signal units (timing) | 5 | 0.10 | 4.26 |
| 2_main | step 2: 168 mm data-cluster method units, 474 signal units, 5 DE, checks | 645 | 15.90 | 6.04 |
| 2_rerun_sets | 10 signal units rerun + 3 controls + check | 14 | 0.25 | 5.13 |
| 3a_depth | cell library per unit | 5 | 0.73 | 3.16 |
| 3a_tables | 3a table builds (incl. failed runs) | 5 | 0.07 | 0.60 |
| 3_eq_datacl | data-cluster methods on 55 eq units + check | 56 | 2.61 | 5.95 |
| 3b_single | 3b single signals | 1 | 0.01 | 0.06 |
| 3c_candidates | 3c candidates | 1 | 0.01 | 0.17 |
| total |  | 743 | 19.91 | 6.04 |

All steps ran in `ambient-r:0.4` under the 10 GiB cap, one R process per step. Disk: data/intermediate/05_dev 909 MB, results/05_dev 27 MB (plus the 55 eq and 168 mm data-cluster units under data/intermediate/04b_datacl). Tier 1 compute (~33 h methods, ~8 h generation) was not spent.

*Source: `results/05_dev/logs/*/steps_summary.txt`*
