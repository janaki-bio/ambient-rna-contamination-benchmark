# Phase 5 design: can a corrected group comparison be trusted?

**STOPPED in development (early-stop rule, 2026-10-24).** The best development candidate (C1) reached out-of-fold sample-level sensitivity 0.659 < 0.70 at 0.90 specificity; no Tier 1 data was generated (`docs/decision_log.md`, 2026-10-24).

**AGREED 2026-10-23 (frozen).** *Written 2026-10-23 from the author's Phase 5
design (decision 43, `docs/decision_log.md`, 2026-10-21); the ten open items raised
by the feasibility checks were decided by the author the same day (section
9) and applied before the freeze. Changes after the freeze only by a dated
`docs/decision_log.md` entry with the reason. Evidence: feasibility checks 05a
(`analysis/checks/05a_*`, outputs in `results/checks/05a_*/`;
`docs/decision_log.md`, 2026-10-23). No development code and no test data existed
at the freeze.*

## 0. Scope and shared rules

- **What Phase 5 is.** A diagnostic that says, from data a user has, whether
  a corrected group comparison can be trusted. Phase 4b showed that
  corrections work when the soup matches (S2, D1, E) and fail under
  composition mismatch (M2) and between-sample soup differences (E1 +
  common-profile control). Phase 5 tries to detect those conditions.
- **Tiers** (decision 43). **Tier 1** = this test: fresh held-out data
  from the same 11 samples (new seeds, unused splits, unseen mismatch
  families); the basis for go / no-go. **Tier 2** = a second base dataset
  through the same pipeline (>= 8 samples with raw matrices including
  empty droplets, no real condition difference, several well-populated cell
  types, a lysable population with distinctive markers); required before
  any generality claim. **Tier 3** = real data without ground truth (Tal1,
  dengue); face validity only. Tier 1 is internal held-out validation on
  the Phase 4 simulator and base data, not external validation.
- **Unchanged from Phase 4 / 4b** (`docs/phase4_design.md`,
  `docs/phase4b_design.md`): base data (EmbryoAtlasData E8.0-E8.5, 11
  samples), the DE test (`de_pseudobulk()`, `~ stage + batch + group`,
  edgeR `legacy = FALSE`, FDR 0.05), planting, gene classes and the
  scenario-truth class rule (4b C), scoring (`04_methods_de.R`), S2, the
  tool-failure rule, data-derived clusters (4b D settings), `save_atomic()`
  on every output. Phase 4 and 4b results are not re-opened.
- **Image:** `ambient-r:0.4` (SoupX 1.6.2, celda 1.28.0, FastCAR 0.1.0,
  Seurat 5.5.1). No new package is needed for the rule-based scores; a
  logistic model, if pre-specified, uses base R `glm()`.
- **RNG layers:** existing 0-16, 60-63, 70, 99 unchanged. New layers for
  the Tier 1 scenarios (including the fresh equal-contamination draw) and
  the bootstrap are assigned when the scenario rows are added (proposed
  17-30, one per new scenario), before any test data is generated, and
  recorded in `docs/decision_log.md`. Seeds 6-10 use `rng_seed(seed, layer,
  sample)` as before.

## 1. Question

Given a multi-sample droplet experiment with groups, can a corrected group
comparison be trusted?

| Level | Question | Phase 5 status |
|---|---|---|
| (a) Sample | Does a sample's empty-droplet soup misrepresent the ambient RNA in its cells (composition mismatch)? | judged |
| (b) Comparison | Will correction leave inflated false positives in this comparison (an M2-type failure)? | judged in one-group scenarios |
| (b') Comparison | ... including when samples' soups differ (the E1 pattern, both groups contaminated) | **descriptive only** in Phase 5 (decision OPEN 3) |
| (c) Gene | Which called genes are at risk? | **descriptive only**; a judged gene-level test may be pre-specified for Tier 2 |

## 2. Truth labels (simulation)

**Sample level.** Exposure = Jensen-Shannon divergence (bits) between the
soup composition added to the sample's cells and the soup composition added
to its empty droplets (as 4b C, check 04s).
- **Positive:** mismatch with exposure JSD >= tau_j, where tau_j is the
  exposure of sample j at the 4b w_cell = 0.25 level (erythroid, w = 0.5
  in empties), computed exactly per sample (the per-sample threshold is
  used, not a common value).
- **Negative:** matched samples (primary grid, equal contamination, w = 0.5
  anchors; in Tier 1 also the matched w = 0.50 anchor of family (a),
  section 6). Uncontaminated (f0) samples are negatives, but specificity
  for criteria 7(a), 7(b) and 7(d) is computed on the **contaminated
  matched negatives only** (decision OPEN 7); specificity including f0 is
  reported alongside. Development uses the same definition when thresholds
  are set.
- **Between 0 and tau_j:** reported, excluded from the go / no-go.

tau_j per sample (05a; bits): 16 0.00635, 33 0.00653, 34 0.00655, 35
0.00652, 24 0.00681, 25 0.00674, 28 0.00650, 17 0.00586, 29 0.00546, 36
0.00450, 37 0.00379 (range 0.0038-0.0068).

*Note (05a, development data):* exposure is not symmetric in w_cell. At
w_cell 0.75 only 2 of 11 samples reach tau_j (JSD 0.0043-0.0065), so most
4b mm_w0.75 units are "between" and excluded; w_cell 0, 0.25 and 1 are
positive for all 11.

**Comparison level** (per judged correction x scenario x seed), **in
one-group scenarios only** (only group B receives extra soup).
**Positive** = correction fails S2: class B excess (without Hb) > 10% of
None's at the same scenario and seed AND > 5 genes. **Negative** = S2
holds. Scored on the scenario-truth set (classes from the soup entering
cells, 4b C).
- **Judged corrections** (decision OPEN 4): SoupX automatic, SoupX
  marker-guided and DecontX (all with data-derived clusters, 4b D
  settings) and OSCA subtraction. **Reported, not judged:** FastCAR
  primary and the OSCA filters (maximum and control-gene). Reason: the
  filters never fail S2 under mismatch, and FastCAR fails S2 even when
  matched (4b F1), so neither gives an informative trust label.
- **The E1 pattern** (equal contamination, both groups, heterogeneous
  soups) is **descriptive** (decision OPEN 3): S2 is undefined without a
  dirtier group. In Tier 1 the eq scenario's calls per method (total,
  non-planted, direction by pool 24 allocation, as 4b E1 detail) and the
  diagnostic's flags are reported, not judged. S3 remains the sample-level
  signal for between-sample soup differences.

**Gene level** (descriptive). A class B gene called after correction
(false call remaining). Reported per scenario, not judged.

## 3. Signals

**Inputs allowed** (real-data-computable only): the observed raw matrix
including empty droplets; group labels; data-derived clusters (4b D
settings); user-supplied markers (the Hb set `^Hb[ab]-`, the only
user-supplied set, in development and test alike). **Never:** planted
truth, classes, f, k, c, atlas labels, oracle windows.

| # | Signal | Per | Features |
|---|---|---|---|
| S1 | Contamination estimates across marker sets | sample | Full-range posterior per marker set: (i) peak location; (ii) ambiguity / bimodality (posterior mass split across peaks). Disagreement between sets. |
| S2 | Residual soup signature after SoupX automatic (data clusters) | sample | Leftover counts in genes that should be absent per data cluster; their deviation from the soup profile (under-correction indicator). Subject to the drop rule below. |
| S3 | Between-sample soup differences | sample (and comparison) | Each sample's empty-droplet profile distance (cosine / JSD) from the others; outlier score |
| S4 | Outlying correction estimates | sample x correction | The sample's estimate vs what its empty-droplet depth predicts |
| S5 | Soup-range validity | sample | Empty-droplet peak inside / outside the default soup range |

**S1 in detail.** Per sample, contamination estimates from (1) Hb, (2)
SoupX automatic (its marker-cluster table), (3) 2-3 data-derived "absent
gene" sets (markers of other data clusters). SoupX's 0.01 floor alone can
create disagreement (Tal1 knockouts, 04zp: the global posterior maximum is
at 0.004 / 0.005, below the floor), so S1 uses the **flat-prior posterior
over the full range [0, 1]** (rho = 0, 0.001, ..., 1): mean over the
cluster-level estimates of Gamma(1 + obs, scale 1 / exp). SoupX's capped
estimate is reported only as a reference. The data-derived sets carry S1
when the extra soup has no Hb (family (a), section 6).
- **Implementation check** (decision OPEN 1): on every unit, the
  default-prior posterior recomputed from SoupX's fit table must equal
  SoupX's `fit$posterior` exactly, and its maximum on [0.01, 0.8] must
  equal SoupX's rho exactly; otherwise the run stops. The flat-prior
  in-range maximum is recorded with its difference from SoupX's rho
  (04zl: up to 0.003); a match is not required. 05a: the default-prior
  check passed on 2 / 2 samples (seed 1 f0, samples 29 and 37, data
  clusters).
- **Marker-set posteriors** (Hb and data-derived sets): per set,
  `estimateNonExpressingCells()` on the data clusters (maximum
  contamination 0.8); per passing cluster, obs = summed counts of the set's
  genes in its passing cells, exp = summed soup fraction of the set x their
  UMIs; posterior as above. The prototype rule for choosing the sets (05a:
  `quickMarkers()` on data clusters; markers with tfidf > 1 and soup
  expression >= the soup's 0.9 quantile, Hb removed; per cluster its top 5;
  the 3 clusters with the most such markers) is a development choice,
  fixed and frozen with the thresholds.

**S2 restriction and drop rule** (decision OPEN 10). S2 is computed for
SoupX automatic with data clusters only. Fixed now: if, in development,
adding S2 raises sample-level sensitivity (at specificity 0.90, on the
contaminated matched negatives) by < 0.05 over the other signals combined
(the development score without S2), S2 is dropped before the freeze of the
model and thresholds. The comparison is recorded in `docs/decision_log.md` either
way.

**Cost note (05a).** S1, S3, S4 and S5 can be computed from the stored
inputs plus one pass over each unit's droplets. S2 needs SoupX automatic's
corrected counts per data cluster, which no stored output holds (stored
corrected pseudo-bulks are per atlas tested type, which signals may not
use), so SoupX automatic is re-run with that extra output (section 10).

## 4. Methods

- Transparent rule-based scores first (per level: which signals, combined
  how, with which thresholds).
- A small logistic model only if pre-specified before development ends.
- Thresholds set on development data; model and thresholds frozen and
  committed before any test data exists.

## 5. Baselines

1. "Always trust the correction."
2. Each single signal alone, including the capped automatic-vs-Hb
   disagreement (SoupX automatic rho vs marker-guided rho as reported by
   the tools).

The diagnostic must beat the best single-signal baseline (criterion 7d).

## 6. Data

### Development (existing outputs, seeds 1-5; may be explored freely)

| Set | Scenarios | Sample units (group B; f0 all 11) | Data clusters stored? | S2 status stored? |
|---|---|---|---|---|
| Primary grid (matched) | f0, c1_f0.02/0.05/0.10, c6_f0.02/0.05/0.10/0.20 | 251 | yes (4b D, labels in the rds) | yes (atlas and data clusters) |
| Equal contamination (planted) | eq_c6_f0.05 | 55 | no | not defined (descriptive, OPEN 3) |
| Common-profile control (null) | eqcp_null_c6_f0.05 | 11 | no | - |
| Mismatch, all levels | mm_w0.00 / 0.25 / 0.75 / 1.00 at f 0.10; mm_w0.25 / 0.75 at f 0.05 | 168 | no | atlas clusters only |

Development S2 failures stored (seed_values.csv, method x scenario x seed,
f > 0; 05a): with atlas clusters, mm set: SoupX automatic 20 / 40, DecontX
11 / 40, OSCA subtraction 9 / 40, SoupX marker-guided 8 / 35, OSCA filters
0 / 80; matched primary grid: 0-1 per correction; data clusters (primary
grid): SoupX automatic 4 / 32, DecontX 1 / 35, marker-guided 1 / 32.
Because the judged corrections use data clusters (OPEN 4), the three
cluster-taking tools are run with data clusters on the 168 mm units in
development (the S2 status there is otherwise available with atlas
clusters only); section 10.

### Tier 1 test (generated only after the design is frozen)

**Seeds and splits.** The 36 batch-balanced splits in the seeded
permutation of 04_sim_plan.R: positions 1-5 are seeds 1-5, positions 1-10
the null / eq_null / eqcp_null splits; positions 11-36 (26 splits) are
unused. **Seeds 6-10 = positions 11-15** (split indices 26, 30, 19, 1, 34;
each puts 2 of the 3 pool 24 samples on one side, as every balanced split
does). Group B on the 6-sample side in 3 of 5 seeds (seed 6 plus 2 of 7-10,
drawn with a new side seed), as in Phase 4. 28 group B sample slots over
the 5 seeds.

**Scenarios** (c = 6 throughout; 05a exposure from profiles only):

| Scenario | Rule | Role (sample level) | Comparison level | Sample units | Share >= tau_j |
|---|---|---|---|---|---|
| f0 | planted, no added soup | negative (not in 7(a)/(b) specificity) | - | 55 | - |
| c6_f0.05, c6_f0.10 | primary rule (w = 0.5) | negative (contaminated matched) | judged | 28 + 28 | - |
| eq_c6_f0.05 | equal contamination, own soups, both groups; **fresh draw, new RNG layer** (OPEN 8) | negative (contaminated matched) | descriptive (E1 pattern) | 55 | - |
| mm_w0.10, mm_w0.90 at f 0.10 and 0.05 | 4b mismatch at new levels (composition-only on the seed's c6 anchors) | positive (4b-type) | judged | 4 x 28 | 11 / 11 each (JSD 0.0098-0.0199 at 0.10; 0.0123-0.0178 at 0.90) |
| mm_w0.40, mm_w0.60 at f 0.10 | 4b mismatch, sub-threshold | reported, excluded | judged | 2 x 28 | 0 / 11 (JSD <= 0.0010) |
| a_w0.50 at f 0.10 | family (a) anchor: lysed type X in empties and cells | negative (contaminated matched) | judged | 28 | - |
| a_w0.10, a_w0.90 at f 0.10 | **family (a)**, composition-only on the a_w0.50 anchor | positive (family a) | judged | 2 x 28 | 11 / 11 each |
| b_l0.75, b_l1.00 at f 0.10 | **family (b)**, composition-only on the c6_f0.10 anchor | positive (family b) where JSD >= tau_j; else excluded | judged | 2 x 28 | 5 / 11 at 0.75; 10 / 11 at 1.00 |

**Family (a): a different lysed cell type supplies the extra soup**
(decision OPEN 5). X = **ExE endoderm** (05a): present in all 11 samples
(>= 39 cells per sample, median 146); the most distinctive of the types
present in all 11 (11.3% of its profile in genes >= 10x the rest of the
cells; 105 such genes; top Ttr, Rbp4, Apoa1, Apoe, Apom); JSD to the
erythroid profile 0.18; Hb share 0.03%; 11-13% of its profile in genes with
r >= 10 against each tested type (so it creates class B genes). e_X = the
type's pooled counts over the 11 base samples, normalised (the code
reproduces shared.rds `e` exactly for erythroid). Rule: empties get 0.5
s_j + 0.5 e_X; cells get (1 - w_cell) s_j + w_cell e_X; k_j and totals as
the primary rule. Users supply Hb markers only, as in development (the
marker-guided tools and the Hb set of S1 keep `^Hb[ab]-`); the data-derived
marker sets carry S1.

**Family (b): cross-sample soup** (decision OPEN 6). Empties keep their own
q_j = 0.5 s_j + 0.5 e; cells get (1 - lambda) q_j + lambda q_pi(j), at
lambda = 0.75 and 1 (full swap). **Partner pi(j) = the sample with the most
different soup** (largest JSD between the normalised peak-window soups
s_j, s_pi). This is the **easiest partner choice** for a diagnostic: it
gives the largest exposure any partner can give under this rule, so family
(b) results are a best case for cross-sample detection. Partners (05a; the
same with or without excluding the sample's own pool): 16, 33, 34, 35, 28,
36 -> 17; 24, 17, 29, 37 -> 33; 25 -> 37. Exposure: lambda 0.75 JSD
0.0029-0.0073 (5 / 11 >= tau_j), lambda 1.00 0.0052-0.0127 (10 / 11;
sample 25 misses). Units below tau_j go to the excluded band. (A random
different-pool partner would give only 51% of pairs >= tau_j at lambda 1,
because the shared erythroid half dominates the added soup.)

**Equal contamination with heterogeneous soups**: eq_c6_f0.05 at seeds
6-10, from a fresh per-sample draw (new RNG layer; the 4b eq layer was used
in development). Sample level: contaminated matched negatives. Comparison
level: descriptive (E1 pattern).

**Expected test size (05a).** Sample level: 139 contaminated matched
negatives (c6_f0.05 28, c6_f0.10 28, eq 55, a_w0.50 28) plus 55 f0; ~206
positives (4b-type 112, family (a) 56, family (b) ~38). Naive Wilson 95% CI
at observed sensitivity 0.80: n = 206 -> [0.74, 0.85]; at n = 11 (one unit
per physical sample) -> [0.51, 0.94]. Specificity 0.90 at n = 139 -> [0.84,
0.95]. Family (b) at 0.70 with n = 38 -> [0.54, 0.82]. The primary CI is a
cluster bootstrap over the 11 physical samples (section 7); its width is
not known until the test is read.
Comparison level: 4 judged corrections x 13 one-group contaminated
scenarios x 5 seeds = 260 units; from the development failure rates, ~50 S2
failures expected (mostly in mismatch scenarios).

### Real-data check (Tier 3)

Tal1: knockouts (samples 1, 2) expected flagged as likely mismatch /
ambiguous; wild types (3, 4) not. Necessary, not sufficient. Stored (05a):
`data/intermediate/03_soupx/sample<1-4>_filtered.rds` (toc, 13,520-14,751
cells; meta: sample, tomato, celltype.mapped), the Phase 3 SoupX corrected
matrices (atlas `celltype.mapped` clusters), `results/03_soupx/`
contamination fractions, 04zp posteriors (atlas clusters); the raw droplets
are in the local ExperimentHub cache (EH2961-EH2964). **Needed:** data
clusters (4b D settings) per sample; S1 with data clusters (04zp used the
atlas labels, which signals may not use); empty-droplet profiles and depth
(S3-S5) from the raw droplets via the one-pass soup helper; for S2, SoupX
automatic re-run with data clusters (Phase 3 peaked at 8.86-9.35 GiB under
the 10 GiB cap; per-cluster `adjustCounts` fallback per decision 5).

## 7. Go / no-go (Tier 1, judged once)

| # | Criterion |
|---|---|
| (a) | Sample level: sensitivity >= 0.80 at specificity >= 0.90 overall, on the moderate case (JSD >= tau_j), AND the lower bound of the 95% cluster-bootstrap CI of sensitivity >= 0.60 |
| (b) | Sensitivity >= 0.70 on EACH unseen family at the same specificity |
| (c) | Comparison level (one-group scenarios, judged corrections): flags >= 80% of S2 failures with false alarms on <= 20% of S2-passing comparisons |
| (d) | Beats the best single-signal baseline on sample-level sensitivity at the same specificity |
| (e) | Tal1 knockouts flagged |

Any criterion failing = **NO-GO**: Phase 5 stops; the benchmark stands
alone.
- **Specificity** in (a), (b) and (d) = at the frozen threshold, on the
  Tier 1 contaminated matched negatives (139 units); specificity
  including f0 is reported alongside (OPEN 7).
- **CI for (a)** (decision OPEN 2): primary = percentile cluster bootstrap
  over the 11 physical samples (each resample draws 11 samples with
  replacement and keeps all of each drawn sample's units across scenarios
  and seeds), >= 2,000 resamples, seeded (RNG seed recorded before the
  test is read); the >= 0.60 floor applies to its lower bound. The naive
  Wilson interval on units is reported alongside.
- **E1 pattern:** reported (section 2), not part of the go / no-go.

## 8. Rules

- Design, test scenarios, metrics and thresholds frozen before any test
  data is generated.
- Development may explore development data freely; the model and
  thresholds are frozen and committed before test generation.
- No retuning after the test is read.
- Known-exception policy as in 4b (allowance: reproduces identically,
  isolated, plausible as chance) for the Tier 1 simulation checks, with a
  **fresh cap of 2 for Tier 1** (decision OPEN 9), separate from 4b's.
- All results reported with seeds and CIs.
- Tool failures as in Phase 4: counted, shown, excluded from averages,
  nothing substituted.

## 9. Decisions on the feasibility open items (author, 2026-10-23)

| # | Item | Decision |
|---|---|---|
| 1 | S1 implementation check | Exact match to SoupX required for the default-prior posterior (curve and in-range maximum); flat-prior difference recorded (<= 0.003 in 04zl), not required |
| 2 | Dependence and the CI | Primary CI = percentile cluster bootstrap over the 11 physical samples, >= 2,000 resamples, seeded; 7(a)'s 0.60 floor applies to its lower bound; naive Wilson alongside |
| 3 | E1 pattern | Descriptive in Phase 5, not in go / no-go; comparison truth (fails S2) applies to one-group scenarios only; S3 remains the sample-level signal for between-sample soup differences |
| 4 | Comparison units | Judged: SoupX automatic, SoupX marker-guided, DecontX (data clusters), OSCA subtraction. Reported: FastCAR, OSCA filters (filters never fail S2 under mismatch; FastCAR fails S2 even when matched, F1) |
| 5 | Family (a) | ExE endoderm, rule as proposed (A1); users supply Hb markers only; data-derived marker sets carry S1 |
| 6 | Family (b) | Partner = the sample with the most different soup (largest JSD); lambda 0.75 and 1; units below tau_j excluded; stated as the easiest partner choice |
| 7 | f0 negatives | f0 samples are negatives, but 7(a)/(b) specificity uses contaminated matched negatives only; both reported |
| 8 | Equal contamination draw | Fresh draw for Tier 1 (new RNG layer) |
| 9 | Known-exception cap | Fresh cap of 2 for Tier 1 |
| 10 | S2 | SoupX automatic with data clusters only; dropped before the freeze if it adds < 0.05 sample-level sensitivity at 0.90 specificity over the other signals combined |

Also decided: the per-sample tau_j (0.0038-0.0068 bits) is the sample-level
threshold; the family (a) w = 0.50 anchor is kept as extra negatives.

## 10. Order of work, compute and disk

**Order.**
1. Freeze this design (done 2026-10-23).
2. Development inputs: data-cluster runs of SoupX automatic, SoupX
   marker-guided and DecontX on the 168 mm units (with SoupX automatic's
   per-cluster output for S2) and their DE; one signal pass (S1, S3-S5,
   and S2 via a SoupX automatic re-run with per-cluster output) over the
   primary grid and eq units (data clusters computed where not stored).
3. Development of the rule-based scores (and the logistic model if
   pre-specified); thresholds; baselines; the S2 drop rule applied.
4. Freeze and commit model and thresholds.
5. Tier 1: RNG layers and scenario rows recorded; generation (seeds
   6-10), checks (04k-style; composition-only checks for composition-only
   scenarios), methods with data clusters (SoupX automatic writing its
   per-cluster output, so S2 needs no extra run), signals, DE and
   scoring. FastCAR is not run in Tier 1 (amendment 2026-10-23, below).
6. Read the test once; go / no-go with the cluster bootstrap; Tal1 check.

**Compute and disk** (per-unit figures: generation ~64 s, checks ~54 s,
methods ~160-175 s per unit (stored logs: median 171 s atlas, 159 s data
clusters, clustering ~10 s); S1 prototype 23-30 s per unit incl. loading,
<= 3.0 GiB (05a); SoupX automatic alone with adjustCounts ~40 s per unit
(estimate from the unit total minus clustering, loading, DecontX 60-90 s
and marker-guided; not timed); DE ~1.1 min per scenario x seed).

| Part | Units | Generation | Checks | Methods | Signals | DE / analysis | Disk |
|---|---|---|---|---|---|---|---|
| Development: mm with data clusters (3 tools, incl. S2 output) | 168 | - | - | ~7.7 h | incl. | ~0.6 h | < 1 GB |
| Development: signal pass (S1, S3-S5; S2 via SoupX automatic re-run) | 306 (primary 251, eq 55) + 168 mm (S1, S3-S5 only) | - | - | ~3.4 h (SoupX automatic, 306 units) | ~5.3 h | ~2 h | < 1 GB |
| Tier 1 generation | 5 seeds planted; 364 group B + 55 eq (fresh layer) | ~8 h | ~6.3 h | - | - | - | ~56 GB (scenario files ~0.13 GB per group B unit) |
| Tier 1 methods + signals | ~474 (f0 55, group B 364, eq 55) | - | - | ~22 h | ~5.3 h | ~1.5 h | < 1 GB |
| Tal1 (Tier 3) | 4 samples | - | - | ~0.2 h (SoupX automatic with data clusters, near the cap) | ~0.2 h | - | < 1 GB |
| **Total** | | **~8 h** | **~6.3 h** | **~33 h** | **~11 h** | **~4 h** | **~58 GB** (864 GB free) |

**Amendments after the freeze** (dated `docs/decision_log.md` entries):
- 2026-10-23: FastCAR primary is not run in Tier 1 (it is neither a judged
  comparison unit nor a signal input); this removes ~8 h. Section 2's
  "reported, not judged" for FastCAR therefore refers to the development
  (4b) results only. The OSCA filters are still reported (post-DE, no run).
- 2026-10-23: during development the cluster-bootstrap CI width of the
  development predictions is reported as information. The 0.60 floor of
  7(a) stays unless the author decides otherwise, by a dated entry, before any
  Tier 1 data exists, and only if the floor proves structurally
  unreachable (not because a score is weak).
- 2026-10-24 (note, no rule change): data-derived marker sets can be
  absent at the heaviest contamination. In development step 2, 10 c6_f0.20
  units had no quickMarkers gene passing the prototype filters (soup >=
  0.9 quantile), so no data-derived set exists there; this is recorded as a
  state ("no data-derived set qualifies"), and the Hb set is still
  computed. How such units are scored on the data-derived-set signals is a
  development choice, fixed before the model / threshold freeze. Likewise
  the Hb set can have 0 usable cells (estimateNonExpressingCells with
  maximum contamination 0.8, as frozen above); development carries
  cells_passing (including 0) as an explicit feature value.
- 2026-10-24: S4 and S5 dropped before 3c (S4 as defined measures a
  near-constant tool / depth ratio, not mismatch; S5 flags nothing at 0.90
  specificity); no sample- or pool-specific features; early-stop rule
  (best development candidate < 0.70 sensitivity -> stop before Tier 1).
  The rule triggered (C1 0.659); Phase 5 stopped in development.
