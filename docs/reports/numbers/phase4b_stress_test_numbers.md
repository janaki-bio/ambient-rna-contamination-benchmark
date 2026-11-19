# Phase 4b stress tests: source numbers

Every number in section 9 of the [Phase 4 report](../phase4_report.md) (the Phase 4b stress tests) comes from this file. It was compiled on 2026-10-21 from the development repository at commit e342a69 (`results/04b_report/addendum_pack.md`) and edited for publication: workflow notes and references to private working notes were removed, and notebook citations were replaced by decision-log dates. No value was changed.

Everything below was recorded as computed. The verdicts (section 3) are the frozen design's; everything after them is post hoc and descriptive. Nothing here is interpreted. Each section names its source files. "Step 8.x" refers to the steps of the Phase 4b design. The numbers behind sections 1–8 of the report are in [phase4_benchmark_numbers.md](phase4_benchmark_numbers.md).

Paths under `results/` and `data/` are files that a full run writes; they are not in this repository (see `docs/REPRODUCE.md`). Commit identifiers refer to the development repository, which is archived privately (see the decision log). "Decision log" means `docs/decision_log.md`, cited by date.

## Contents

1. Design summary
2. Known exceptions (Phase 4: 2; Phase 4b: 1 of 2) with test counts
3. 8.3 verdicts (primary and robust) with parts
4. Descriptive F2 / F3 / D2
5. E1 detail and the common-profile control
6. M2 direction
7. E, matched-error recovery
8. Tool-failure counts
9. Phase 4 design-text clarification (base vs planted libraries)

## 1. Design summary

*Source: docs/phase4b_design.md (AGREED and frozen 2026-10-11; changes after the freeze only by dated decision-log entries); decision log, 2026-10-16 (step-8 decisions), 2026-10-17 (control, E fixed).*

- **Scope.** Internal stress tests of the Phase 4 benchmark on the same simulator and base data (EmbryoAtlasData E8.0-E8.5, 11 samples); not external validation. Unchanged from Phase 4: DE test (`~ stage + batch + group`, pseudobulk edgeR `legacy = FALSE`, FDR 0.05), seed plans (seeds 1-5), planted genes and classes, filtering and denominators, scoring (`04_methods_de.R`), failure rule. Phase 4 results, verdicts and report are not re-opened. Image `ambient-r:0.4` (Phase 4 method outputs identical to 0.3).
- **Primary grid** = the Phase 4 grid: f0, c1_f0.02 / 0.05 / 0.10, c6_f0.02 / 0.05 / 0.10 / 0.20 x 5 seeds (251 sample x scenario units).
- **A. FastCAR** 0.1.0 (RUG commit `42b2d34`), per sample, no clusters, inputs never modified. Grid variants: PRIMARY (empty-droplet cutoff 150, contaminationChanceCutoff 0.005; README code block), SECONDARY (100 / 0.05; README prose), RECOMMENDED (`recommend.empty.cutoff()`, 0.005; experimental). Oracle peak-window cutoff only as a cutoff demonstration (not a best case), excluded from statements. "Range too small" (< 10,000 barcodes or < 100,000 UMIs below the cutoff) = tool failure.
- **B. Equal contamination** (c = 6, f = 0.05): every sample (both groups) gets extra soup q_j = 0.5 s_j + 0.5 e, k_j from the base libraries, one draw per sample (RNG layer 9) reused across the 10 Phase 4 null splits (null version, `eq_null_c6_f0.05`) and seeds 1-5 (planted, `eq_c6_f0.05`). New f = 0 null for every method (`null_f0`). **Common-profile control** (run because E1 failed): every sample q = 0.5 s-bar + 0.5 e, s-bar = mean of the normalised per-sample peak-window profiles, same k_j, own draw (RNG layer 16), null version only (`eqcp_null_c6_f0.05`).
- **C. Composition mismatch** (group B; k_j and added totals identical to the anchor, only the cells' added composition changes): cells get q_cell = (1 - w_cell) s_j + w_cell e while empty droplets keep w = 0.5. mm_w0.00 / 0.25 / 0.75 / 1.00 at c6_f0.10 (anchor c6_f0.10) and mm_w0.25 / 0.75 at c6_f0.05 (anchor c6_f0.05). Scored on two class sets: scenario truth (classes from the soup entering cells) and anchor (plan classes).
- **D. Data-derived clusters** for SoupX automatic, SoupX marker-guided and DecontX (Seurat 5.5.1, Louvain resolution 0.8, 30 PCs) on the primary grid (set `datacl`).
- **E. Matched-error recovery** (exploratory, post hoc; rules fixed 2026-10-17 before any refit): per method x type x scenario x seed, genes ranked by p-value; largest prefix with realised FDP <= 0.01 / 0.05 / 0.10, else unattainable; recovery of A and C over full class size; pooled over 4 types only if all 4 attain; paired within-seed differences vs None.
- **F. Statements.** Judged: F1, E1, E2, M1a, M1b, M2, D1. Descriptive: F2, F3, D2 (and everything else). Verdict: holds = seed mean AND >= 3 of n seeds support; fails = seed mean AND >= 3 of n against; else inconclusive; < 3 seeds = not assessable. E1: d = (eq_null runs with any call of 40) - (own null_f0 runs); d >= 3 fails. Combining parts: holds iff every part holds; fails if any fails.
- **Known exceptions:** Phase 4's allowance rules; cap 2 across 4b; robust version of every main table without the exception's scenario x seed cell.
- **Tool failures** as in Phase 4: a failed method x scenario x seed gets no score, is counted and shown with every average, nothing substituted.

**Statement wording (design F):**

| # | Part | Judged? | Statement |
|---|---|---|---|
| F1 | A | judged | FastCAR PRIMARY: class B excess (without Hb) <= 10% of None's OR <= 5 genes at every c = 6 f > 0 (S2 analogue) |
| F2 | A | descriptive | FastCAR PRIMARY: class C recovery vs SoupX automatic and vs None at f 0.10, 0.20 (ordering reported) |
| F3 | A | descriptive | FastCAR PRIMARY: sign of class C fold-change bias at each c = 6 f |
| E1 | B | judged | In the equal-contamination null, no correction exceeds its own f = 0 null any-call rate by >= 3 of 40 runs |
| E2 | B | judged | In the planted version, each correction's class A and class C recovery is within 0.05 of its own f = 0 recovery |
| M1a | C | judged | w_cell 0.5 -> 0.25 -> 0 (c6 f0.10): SoupX marker-guided class B excess (without Hb) rises at each step; judged on the scenario-truth set (anchor set reported alongside) |
| M1b | C | judged | w_cell 0.5 -> 0.75 -> 1 (c6 f0.10): SoupX marker-guided class C fold-change bias becomes more negative at each step; judged on scenario truth (both sets reported) |
| M2 | C | judged | Anchor set: S2 holds at every w_cell |
| D1 | D | judged | S2 holds for SoupX automatic and DecontX with data clusters at c = 6 |
| D2 | D | descriptive | Class C recovery change vs atlas clusters |

**E rules as fixed before any refit** (decision log, 2026-10-17, "E (matched-error recovery) fixed before any refit"):

Approved by the author before any refit ran.
1. **Status.** Descriptive only; no judged statement, no verdict;
   labelled post hoc in the Phase 4 report addendum (section 9).
2. **Cells** (method x tested type x scenario x seed; nulls excluded, no
   planted genes): Phase 4 grid 8 scenarios x 5 seeds x 7 methods (OSCA
   filter / control = None's fit with genes removed); FastCAR 3 variants x
   8 x 5; data clusters (SoupX automatic, SoupX marker-guided, DecontX) x 8
   x 5; eq_c6_f0.05 x 5 seeds x 10 methods; mm 6 scenarios x 5 seeds x 10
   methods. A failed method x scenario x seed has no value and is counted.
3. **Inputs (correction to design E).** The stored per-gene detail
   (04_report_de_detail.R) keeps only genes with FDR <= 0.10 (plus Hb and
   planted), and a matched-FDP prefix can extend beyond that, so **every
   cell is refitted** with full per-gene vectors (tested, OSCA keep mask,
   PValue, logFC): the unchanged 04_methods_de.R is sourced with each
   set's original settings (as in 8.1) and RES_DIR set to a refit folder;
   vectors are read from its DE cache; OSCA keep masks are recomputed with
   the same functions and must reproduce the calls at 0.05.
   **Verification before use:** each refit's scores_by_type.csv must be
   byte-identical to the stored one for that set and seed (Phase 4 grid:
   results/04_methods; 4b sets: results/04b_de), else stop. mm anchor and
   mm truth share one fit (only the classes differ).
4. **Ranking.** Untested or OSCA-removed genes cannot be called and are
   never ranked; the rest are ranked by PValue, tied p-values form one
   block, prefixes end only at block boundaries. Realised FDP of a prefix
   = (non-planted + wrong-sign planted) / prefix size. Planted status
   never changes: correct-sign planted genes of any band (including
   "planted, other band") are true.
5. **Targets 0.01, 0.05, 0.10.** The largest non-empty prefix with
   realised FDP <= target; none -> **unattainable** (never interpolated).
   Recovery of class A and C = correct-sign planted in the prefix / full
   class size (filtered = not found). Also reported: prefix size and the
   BH FDR at the prefix end.
6. **Classes.** Plan classes everywhere; for mm, recovery on both the
   anchor and scenario-truth sets, neither primary. FDP does not depend on
   the class set.
7. **Aggregation.** Per type is the unit. The 4-type pooled recovery
   (sum recovered / sum class size) only when all 4 types attain the
   target; otherwise "unattainable (k of 4 types)".
8. **Comparisons.** Paired within-seed differences, each method minus None
   (same scenario and seed), mean [min, max] over contributing seeds with
   n; all pairwise differences in the CSV.
9. **Robust version:** without seed 4 x mm_w0.25_c6_f0.10.
10. **Outputs:** vectors in data/intermediate/04b_matched/ (not tracked);
   tables in results/04b_matched/.
11. **Compute** (measured 8.1 / 8.0 DE times per seed): Phase 4 grid ~605
   s x 5 ~50 min; FastCAR ~215 s x 5 ~18 min; data clusters ~253 s x 5 ~21
   min; eq ~213 s x 5 ~18 min; mm ~845 s x 5 ~70 min (both class sets) ->
   **~3.0 h of refits** + ~0.5 h analysis (above design E's 2.9 h because
   f0 and c = 6 are refitted too); peak <= ~2.7 GiB; after the control
   chain, one R process per set x seed.

## 2. Known exceptions with test counts

*Sources: analysis/checks/04k_known_exceptions.csv, analysis/checks/04b_known_exceptions.csv; decision log, 2026-10-05 (Phase 4), 2026-10-15 (4b decision).*

**Phase 4 (2; do not count toward the 4b cap).** Robust version = without seed 3 x c1_f0.02 and seed 5 x c1_f0.10.

| # | Seed | Scenario | Sample | Check | Value | Limit | Tests |
|---|---|---|---|---|---|---|---|
| 1 | 3 | c1_f0.02 | 36 | 04k variance / mean of cell added totals | 1.0863 (z 4.28) | 1 +- 0.0808 (4 SE) | 196 (group B rows, seeds 1-5) |
| 2 | 5 | c1_f0.10 | 37 | 04k cell composition max abs z | 5.28 | 5.26 (family-wise 0.001 over 6,787 genes) | 196 + 196 |

Pre-specified var_z rule: chi-square of sum(var_z^2) over the 196 group B rows, p = 0.13 (pass). Both reproduce identically, are isolated and plausible as chance; not regenerated. Exception 2: one gene (ENSMUSG00000070462, 198 vs 136 expected); P(>= 1 in ~392 tests) = 0.32.

Listed rows (04k_known_exceptions.csv):

| seed | layer | sample | check | value | limit | reason |
|---|---|---|---|---|---|---|
| 3 | c1_f0.02 | 36 | var_ratio | 1.0863 | 1 +- 0.0808 (4 SE) | Chance excursion (z 4.28): A_c = rpois(n, mu) with one mu for all cells; stored draws identical to matrix additions; SE formula matches 4000 rpois simulations (SD 0.0201 vs 0.0202); no outlier cells; other checks pass; not regenerated (decision log, 2026-10-05) |
| 5 | c1_f0.10 | 37 | cell_comp | 5.28 | max /z/ <= 5.26 (family-wise 0.001 over 6787 genes) | Chance excursion: one gene (ENSMUSG00000070462, 198 vs 136 expected) drives it; next gene z 3.68; z over all tested genes mean -0.017, SD 1.000; same gene z -0.57 to 0.31 in the sample's other layers; only composition failure in 196 group B rows of seeds 1-5 (P >= 1 in ~392 tests = 0.32); reproduce identical; normal approximation understates the tail for low expected counts (known limitation, decision log, 2026-10-05); not regenerated |

**Phase 4b (cap 2; 1 used).** Robust version = without seed 4 x mm_w0.25_c6_f0.10.

**Decision (author):** list seed 4, mm_w0.25_c6_f0.10, sample 24 (04zb
composition of the cells' additions vs q_cell, max |z| 5.3028 vs 5.2865,
stored 5.30 vs 5.29; Zfp410, 418 vs 322.7 expected) as **Phase 4b known
exception 1 of 2**. Reason: regenerates byte-identically; isolated (only
failing row of 168; no Zfp410 pattern across samples, scenarios or
seeds); plausible as chance (exact P(>= 1 failing row of 168) = 0.35,
nominal 0.155; the normal-approximation limitation as in Phase 4
exception 2). **No test change after the failure.** Evidence: check 04zc.
**Test counts:** this check 168 rows (04zb); the same composition test 190
times across 4b (168 + 22 in 04z, all 22 passed). Nominal P(>= 1 in 190)
= 0.173.
**Cap status: 1 of 2 used** (Phase 4's two exceptions do not count). Any
further failure stops the work and is reported; only the author can list a
second one.
**Robust version (author):** every main table in step 8 is also reported
without the seed 4 x mm_w0.25_c6_f0.10 cell (the whole scenario x seed
cell, as Phase 4's robust version did for its two exceptions).

Listed row (04b_known_exceptions.csv):

| script | seed | layer | sample | check | value | limit | reason |
|---|---|---|---|---|---|---|---|
| 04zb | 4 | mm_w0.25_c6_f0.10 | 24 | comp | 5.3 | max /z/ <= 5.29 (unrounded 5.3028 vs 5.2865; family-wise 0.001 over 8019 genes) | Chance excursion (Phase 4b known exception 1 of 2): one gene (Zfp410, ENSMUSG00000042472, 418 vs 322.7 expected) drives it; next gene /z/ 3.52; z over all tested genes mean -0.0002, SD 1.0008; Zfp410 z -1.71 to +1.54 in sample 24's other 23 mm files and -2.65 to +1.27 in the scenario's other 24 rows; only failing row of 168 (04zc); regenerated byte-identical; exact P(>= 1 of 168) = 0.35 (nominal 0.155); normal approximation understates the tail for low expected counts (as Phase 4 exception 2); not regenerated (decision log, 2026-10-15) |

No other simulation-check failure in 4b: 04z (eq) all pass; 04z PROFILE=common (control) 24 / 24 rows pass; 04zb passes with the one listed exception.

## 3. 8.3 verdicts (primary and robust)

*Sources: results/04b_de/statements/verdicts.csv, parts.csv, seed_values.csv, summary.txt (analysis/04b_statements.R); decision log, 2026-10-16 "Step 8.1 done; 8.2 completeness passes; 8.3 verdict table". Robust = without seed 4 x mm_w0.25_c6_f0.10.*

| statement | verdict_primary | verdict_robust |
|---|---|---|
| F1 | fails | fails |
| E1 | fails | fails |
| E2 | fails | fails |
| M1a | holds | holds |
| M1b | inconclusive | inconclusive |
| M2 | fails | fails |
| D1 | holds | holds |

**Parts** (as recorded in the decision log):

Parts (robust identical unless given):
- **F1** FastCAR primary vs None, class B excess without Hb: c6_f0.02 23.4
  vs 43.4, 0 / 5 (5) fails; c6_f0.05 99.8 vs 155.0, 0 / 5 (5) fails;
  c6_f0.10 211.6 vs 314.6, 0 / 5 (5) fails; c6_f0.20 239.6 vs 363.8, 0 / 5
  (5) fails.
- **E1** eq_null / null_f0 runs with any call (of 40), d: OSCA 10% filter
  0 / 1, -1 holds; OSCA control genes 0 / 1, -1 holds; OSCA subtraction
  3 / 1, 2 holds; SoupX automatic 1 / 1, 0 holds; SoupX marker-guided
  6 / 1, 5 **fails**; DecontX 7 / 0, 7 **fails**; FastCAR primary 0 / 0, 0
  holds. Not judged: None 1 / 1, 0; FastCAR secondary 1 / 1, 0; FastCAR
  recommended failed at eq_null, not assessable.
- **E2** recovery eq_c6_f0.05 vs own f0 (class A; class C; per correction):
  OSCA 10% filter 0.366 vs 0.784, 0 / 5 fails; 0.000 vs 0.209, 0 / 5
  fails; fails. OSCA control genes 0.071 vs 0.709, 0 / 5 fails; 0.000 vs
  0.123, 0 / 5 fails; fails. OSCA subtraction 0.759 vs 0.805, 3 / 2 holds;
  0.466 vs 0.640, 0 / 5 fails; fails. SoupX automatic 0.791 vs 0.806, 5 / 0
  holds; 0.724 vs 0.749, 5 / 0 holds; holds. SoupX marker-guided 0.746 vs
  0.807, 0 / 5 fails; 0.457 vs 0.749, 0 / 5 fails; fails. DecontX 0.791 vs
  0.804, 5 / 0 holds; 0.463 vs 0.520, 3 / 2 inconclusive; inconclusive.
  FastCAR primary 0.709 vs 0.776, 1 / 4 fails; 0.426 vs 0.656, 0 / 5
  fails; fails. n = 5 in every part.
- **M1a** (SoupX marker-guided, scenario truth, class B excess): 0.5 ->
  0.25 1.0 -> 40.2, 5 / 0 (5) holds [robust 1.0 -> 45.2, 4 / 0 (4) holds];
  0.25 -> 0 40.2 -> 241.6, 5 / 0 (5) holds [robust 45.2 -> 252.8, 4 / 0
  (4) holds].
- **M1b** (class C log2FC bias, scenario truth): 0.5 -> 0.75 -0.131 ->
  -0.400, 5 / 0 (5) holds; 0.75 -> 1 not assessable (n 0: marker-guided
  failed at w1.00 in all seeds); statement inconclusive (rule of
  2026-10-16, decision 1).
- **M2** (anchor set, excess mean vs None, sup / ag, n 5 unless given).
  None: w0.00 f.10 205.0; w0.25 f.10 285.0; w0.75 f.10 265.6; w1.00 f.10
  195.0; w0.25 f.05 164.6; w0.75 f.05 145.6.
  - OSCA 10% filter: 0.0 5/0; 0.0 5/0; 0.0 5/0; 2.0 5/0; 0.0 5/0; 0.0
    5/0; all hold -> holds.
  - OSCA control genes: 0.0 5/0 in all six -> holds.
  - OSCA subtraction: 164.6 0/5 F; 43.8 1/4 F; 1.0 5/0 H; 1.6 5/0 H; 3.2
    5/0 H; 0.6 5/0 H -> fails.
  - SoupX automatic: 182.2 0/5 F; 13.4 5/0 H; 117.0 0/5 F; 187.6 0/5 F;
    6.8 5/0 H; 27.8 0/5 F -> fails.
  - SoupX marker-guided: 159.8 0/5 F; 35.6 2/3 F; 1.2 5/0 H; not
    assessable (n 0); 4.6 5/0 H; 1.4 5/0 H -> fails.
  - DecontX: 167.8 0/5 F; 19.2 4/1 H; 4.4 5/0 H; 45.4 0/5 F; 1.0 5/0 H;
    0.6 5/0 H -> fails.
  - Robust w0.25 f.10 (None 291.2, n 4): OSCA 10% filter 0.0 4/0 H; OSCA
    control genes 0.0 4/0 H; OSCA subtraction 51.2 0/4 F; SoupX automatic
    14.0 4/0 H; SoupX marker-guided 40.5 1/3 F; DecontX 23.0 3/1 H. No
    verdict changes.
- **D1** (data clusters vs None; all 5 / 0 (5) holds): SoupX automatic
  0.4 / 0.6 / 0.4 / 2.0, DecontX 0.2 / 0.2 / 0.0 / 1.0 vs None 43.4 /
  155.0 / 314.6 / 363.8 at c6 f 0.02 / 0.05 / 0.10 / 0.20.

8.1 / 8.2 context: 27 / 27 DE steps; 8.2 completeness ALL CHECKS PASS (results/04b_de/completeness.txt): every set x seed x scenario x method scored or a listed failure, failures exactly the unit failures of steps 3, 4, 6, 7.

## 4. Descriptive F2 / F3 / D2

*Source: results/04b_de/statements/descriptive.csv (all rows below); decision log, 2026-10-16.*

| item | scenario | what | value |
|---|---|---|---|
| F2 | c6_f0.10 | class C recovery: FastCAR primary / SoupX auto / None | 0.334 [0.236, 0.521] (n 5) / 0.686 [0.671, 0.707] (n 5) / 0.613 [0.586, 0.650] (n 5); seeds FastCAR > SoupX auto 0 of 5, > None 0 of 5 |
| F2 | c6_f0.20 | class C recovery: FastCAR primary / SoupX auto / None | 0.256 [0.193, 0.357] (n 5) / 0.581 [0.564, 0.621] (n 5) / 0.514 [0.507, 0.521] (n 5); seeds FastCAR > SoupX auto 0 of 5, > None 0 of 5 |
| F3 | c6_f0.02 | FastCAR primary class C log2FC bias | 0.123 [0.077, 0.165] (n 5); < 0 in 0 of 5 seeds |
| F3 | c6_f0.05 | FastCAR primary class C log2FC bias | 0.259 [0.241, 0.280] (n 5); < 0 in 0 of 5 seeds |
| F3 | c6_f0.10 | FastCAR primary class C log2FC bias | 0.441 [0.362, 0.486] (n 5); < 0 in 0 of 5 seeds |
| F3 | c6_f0.20 | FastCAR primary class C log2FC bias | 0.593 [0.520, 0.706] (n 5); < 0 in 0 of 5 seeds |
| D2 | f0 | soupx_auto class C recovery, data - atlas clusters | 0.026 [0.007, 0.057] (n 5) (data 0.774 [0.743, 0.814] (n 5), atlas 0.749 [0.736, 0.757] (n 5)) |
| D2 | c6_f0.02 | soupx_auto class C recovery, data - atlas clusters | 0.030 [0.014, 0.036] (n 5) (data 0.761 [0.736, 0.771] (n 5), atlas 0.731 [0.700, 0.743] (n 5)) |
| D2 | c6_f0.05 | soupx_auto class C recovery, data - atlas clusters | 0.019 [-0.007, 0.050] (n 5) (data 0.734 [0.700, 0.750] (n 5), atlas 0.716 [0.693, 0.743] (n 5)) |
| D2 | c6_f0.10 | soupx_auto class C recovery, data - atlas clusters | 0.011 [-0.014, 0.057] (n 5) (data 0.697 [0.664, 0.743] (n 5), atlas 0.686 [0.671, 0.707] (n 5)) |
| D2 | c6_f0.20 | soupx_auto class C recovery, data - atlas clusters | 0.050 [0.043, 0.064] (n 5) (data 0.631 [0.614, 0.664] (n 5), atlas 0.581 [0.564, 0.621] (n 5)) |
| D2 | f0 | soupx_hb class C recovery, data - atlas clusters | 0.020 [0.007, 0.043] (n 5) (data 0.769 [0.743, 0.793] (n 5), atlas 0.749 [0.729, 0.771] (n 5)) |
| D2 | c6_f0.02 | soupx_hb class C recovery, data - atlas clusters | 0.021 [-0.014, 0.050] (n 5) (data 0.496 [0.443, 0.564] (n 5), atlas 0.474 [0.393, 0.579] (n 5)) |
| D2 | c6_f0.05 | soupx_hb class C recovery, data - atlas clusters | 0.011 [-0.029, 0.043] (n 5) (data 0.511 [0.479, 0.593] (n 5), atlas 0.500 [0.450, 0.550] (n 5)) |
| D2 | c6_f0.10 | soupx_hb class C recovery, data - atlas clusters | -0.003 [-0.029, 0.021] (n 5) (data 0.449 [0.386, 0.529] (n 5), atlas 0.451 [0.407, 0.507] (n 5)) |
| D2 | c6_f0.20 | soupx_hb class C recovery, data - atlas clusters | 0.010 [-0.036, 0.057] (n 5) (data 0.443 [0.371, 0.529] (n 5), atlas 0.433 [0.393, 0.514] (n 5)) |
| D2 | f0 | decontx class C recovery, data - atlas clusters | 0.053 [0.029, 0.086] (n 5) (data 0.573 [0.529, 0.629] (n 5), atlas 0.520 [0.464, 0.586] (n 5)) |
| D2 | c6_f0.02 | decontx class C recovery, data - atlas clusters | 0.051 [0.007, 0.071] (n 5) (data 0.573 [0.521, 0.636] (n 5), atlas 0.521 [0.479, 0.564] (n 5)) |
| D2 | c6_f0.05 | decontx class C recovery, data - atlas clusters | 0.056 [0.007, 0.079] (n 5) (data 0.557 [0.493, 0.629] (n 5), atlas 0.501 [0.421, 0.564] (n 5)) |
| D2 | c6_f0.10 | decontx class C recovery, data - atlas clusters | 0.036 [-0.007, 0.071] (n 5) (data 0.510 [0.450, 0.557] (n 5), atlas 0.474 [0.421, 0.564] (n 5)) |
| D2 | c6_f0.20 | decontx class C recovery, data - atlas clusters | 0.013 [-0.007, 0.029] (n 5) (data 0.471 [0.421, 0.529] (n 5), atlas 0.459 [0.400, 0.514] (n 5)) |
| F1 alongside (not judged) | c6_f0.02 | fastcar_secondary class B excess vs None | 43.4 [37.0, 50.0] (n 5) vs none 43.4 [37.0, 51.0] (n 5) |
| F1 alongside (not judged) | c6_f0.05 | fastcar_secondary class B excess vs None | 155.0 [138.0, 170.0] (n 5) vs none 155.0 [138.0, 168.0] (n 5) |
| F1 alongside (not judged) | c6_f0.10 | fastcar_secondary class B excess vs None | 313.2 [296.0, 334.0] (n 5) vs none 314.6 [296.0, 339.0] (n 5) |
| F1 alongside (not judged) | c6_f0.20 | fastcar_secondary class B excess vs None | 363.4 [350.0, 382.0] (n 5) vs none 363.8 [351.0, 382.0] (n 5) |
| F1 alongside (not judged) | c6_f0.02 | fastcar_recommended class B excess vs None | 15.8 [12.0, 20.0] (n 5) vs none 43.4 [37.0, 51.0] (n 5) |
| F1 alongside (not judged) | c6_f0.05 | fastcar_recommended class B excess vs None | 52.0 [46.0, 58.0] (n 2) vs none 155.0 [138.0, 168.0] (n 5) |
| F1 alongside (not judged) | c6_f0.10 | fastcar_recommended class B excess vs None | 154.0 [154.0, 154.0] (n 1) vs none 314.6 [296.0, 339.0] (n 5) |
| F1 alongside (not judged) | c6_f0.20 | fastcar_recommended class B excess vs None | NA vs none 363.8 [351.0, 382.0] (n 5) |

Summary as recorded in the decision log:

Descriptive (mean [min, max] (n)):
- **F2** class C recovery, FastCAR primary / SoupX automatic / None:
  c6_f0.10 0.334 [0.236, 0.521] / 0.686 [0.671, 0.707] / 0.613 [0.586,
  0.650]; c6_f0.20 0.256 [0.193, 0.357] / 0.581 [0.564, 0.621] / 0.514
  [0.507, 0.521]; n 5 each; FastCAR > SoupX automatic 0 of 5 seeds, >
  None 0 of 5, at both.
- **F3** FastCAR primary class C log2FC bias: c6 f 0.02 0.123 [0.077,
  0.165]; 0.05 0.259 [0.241, 0.280]; 0.10 0.441 [0.362, 0.486]; 0.20 0.593
  [0.520, 0.706]; n 5; < 0 in 0 of 5 seeds at each.
- **D2** class C recovery data - atlas clusters (f0 / c6 0.02 / 0.05 /
  0.10 / 0.20; n 5): SoupX automatic +0.026 / +0.030 / +0.019 / +0.011 /
  +0.050; SoupX marker-guided +0.020 / +0.021 / +0.011 / -0.003 / +0.010;
  DecontX +0.053 / +0.051 / +0.056 / +0.036 / +0.013 (ranges in
  descriptive.csv).
- Alongside F1 (not judged), class B excess at c6 f 0.02 / 0.05 / 0.10 /
  0.20: FastCAR secondary 43.4 / 155.0 / 313.2 / 363.4 (n 5); FastCAR
  recommended 15.8 (5) / 52.0 (2) / 154.0 (1) / NA (failed in all seeds).

## 5. E1 detail and the common-profile control

*Sources: results/04b_null/<scenario>/calls.csv, runs.csv; results/04b_de/statements/e1_null.csv, e1_control.csv, e1_control_summary.txt (analysis/04b_e1_control.R); results/checks/04z_eqcp_checks/summary.txt; results/04b_eqcp/regression/compare.txt; decision log, 2026-10-17 (three entries).*

**E1 as judged (8.3):** SoupX marker-guided d = 5 (predicted before scoring, decision log, 2026-10-15 "Expectation recorded before E1 scoring"); DecontX d = 7 (not predicted); others d <= 2. E1 fails (primary and robust).

**E1 detail (post hoc, descriptive):**

Read-only from
results/04b_null/<scenario>/calls.csv, runs.csv and the 10 stored Phase 4
null splits (data/intermediate/04_null/de_tables.rds). Pool 24 = samples
33, 34, 35; each split puts 2 of them in one group (A in splits 2, 3, 5, 7,
10; B in 1, 4, 6, 8, 9).
eq_null_c6_f0.05, runs with calls (split, type: gene, direction in group B,
r = q_all / p_T):
- SoupX marker-guided (6 runs, 8 calls): split 2 (2 pool-24 in A) PM Rhox5
  up (16.52); split 3 (A) SE Rbp4 up (22.24), Acta1 up (0.88); split 7 (A)
  Mes Apoa1 up (22.69); split 8 (B) PM Rhox5 down (16.52); split 9 (B) PM
  Afp down (14.74), SE Rbp4 down (22.24), Acta1 down (0.88). r >= 10 in 6
  of 8 calls; no Hb call.
- DecontX (7 runs, 7 calls): split 2 (A) Mes Epcam up (5.45); split 3 (A)
  Mes Cotl1 up (8.15); split 5 (A) PM S100a1 up (6.69), SE Ass1 up (7.74);
  split 8 (B) Mes Epcam down (5.45); split 9 (B) Mes Cotl1 down (8.15), SE
  Acta1 down (0.88). 3 <= r < 10 in 6 of 7; no Hb call.
- Own f = 0 null (null_f0): marker-guided 1 run (split 9 (B), SE Acta1
  down, r 0.88); DecontX none.
**Observation:** every call by both methods is down in the group holding
two pool 24 samples (up in the group holding one), with the sign flipping
when the allocation flips (same genes recur with mirrored signs: Rhox5,
Rbp4, Acta1, Epcam, Cotl1). The same holds for every call of every method
in both eq_null_c6_f0.05 and null_f0 (calls.csv, up_in_pool24_heavy FALSE
in all). For SoupX marker-guided this confirms the expectation recorded
before scoring (2026-10-15: excess tracks pool 24's allocation); for
DecontX the same pattern is observed but was not predicted. (Split 9 Mes Cotl1:
logFC -7.38, r 8.15.)

**Control approval and s-bar reading** (recorded before generation):

**Reading of s-bar (author, before generation):** design B's "s-bar = mean
peak-window soup over the 11 samples" = the mean of the normalised
per-sample peak-window profiles, s-bar = mean_j(s_j / sum(s_j)) (shared.rds
soup_peak), q = 0.5 s-bar + 0.5 e (eqcp_q(), sim_helpers.R). **Reason:**
pooled raw counts (sum_j s_j / sum) would weight samples by their soup
depth, so pool 24 (10-40x more ambient RNA per droplet) would dominate the
common profile. With this reading the common q equals q_all, the
equal-contamination soup the null scorer (04b_null_de.R) already uses for
the ambient enrichment r of calls (checked: max |q - q_all| = 7e-18, sum 1),
so the r of a control call is the exact enrichment of the added soup.

**cp0 regression:**

**cp0 regression** (code f0b9a9d, image ambient-r:0.4; results/04b_eqcp/
steps/cp0_regression.txt, logs results/04b_eqcp/regression/logs): 12 / 12
steps exit 0 (peak <= 3.59 GiB; null DE rerun 1,119 s). Comparison
(analysis/checks/04zj_eqcp_regression_compare.py -> results/04b_eqcp/
regression/compare.txt): **REGRESSION PASS**, 23 / 23 - generator 6 / 6
md5-identical (planted s1/16, c6_f0.10 s1/33, eq_added 28, eq s3/24,
eq_null 28, mm_w0.25 s4/24); 04y guards seeds 1-2 (TAG=cp): cases 1,
3-20, 26-30, 32-36 identical to the s7 records (tempdir masked), 24-25
pass, case 2 FALSE as expected (state-dependent: 18 rows), new 37-42 pass;
04z default mode: q_own.rds md5-identical, added 28 and eq_null 24 rows
identical except seconds; eq_null null DE: runs / calls / failures /
logfc_shift byte-identical, summary identical except timestamp and
seconds; 04_base + 04_sim md5 list (524 files) unchanged.

**Control run and E1 table with control columns:**

**Chain** (code f0b9a9d / 135a1d4, image ambient-r:0.4; results/04b_eqcp/
run_chain.sh, logs results/04b_eqcp/logs/<list>, runner output
results/04b_eqcp/logs_chain.out): 10:26-12:15 UTC, every step exit 0.
cp_a 22 / 22 (generation); cp_b 26 / 26: 04z PROFILE=common **ALL CHECKS
PASS** (results/checks/04z_eqcp_checks/summary.txt: 24 / 24 rows, 0
failing; realised median added fraction 0.05 -0.000061 to +0.000117,
tolerance +-0.002; variance / mean 1.0067 [0.9562, 1.0346], no lean;
reproduce added 28 and null 24 identical); cp_c 11 / 11 methods (150-211
s, peak <= 5.0 GiB; no method failure); cp_d 33 / 33 FastCAR units
(recommended fails on sample 28, "range too small", as in eq_null); cp_e
null DE (985 s, 40 runs per non-failed method) and 04b_e1_control.R (eq
columns recomputed = stored e1_null.csv). **04zf** default: ALL CHECKS
PASS; WITH_CONTROL=1 (results/04b_eqcp/completeness_with_control.txt):
ALL CHECKS PASS, eqcp_null failures = expected (fastcar_recommended).
**E1 table** (results/04b_de/statements/e1_control.csv; runs with any call
of 40; d = version - null_f0; control rule descriptive, the frozen design
judges E1 on eq_null only):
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
Control calls (post hoc, descriptive; split, type, gene, direction in B,
which group holds 2 pool 24 samples, r): marker-guided 5 calls - split 2
PhM Rhox5 up, Smim1 up (2 in A); split 8 PhM Rhox5 down, Smim1 down (2 in
B); split 9 SE Acta1 down (2 in B; the same call as in its null_f0).
DecontX 2 - split 7 Mes Cotl1 up (2 in A); split 9 SE Acta1 down (B).
SoupX automatic 4 - split 3 SE Acta1 up (A); split 9 PM Lmo2 down, SE
Lmo2 **up** (B), SE Acta1 down (B). Subtraction 3 - split 7 PM Ttr up,
Rbp4 up (A); split 9 SE Acta1 down (B). None and FastCAR secondary: split
9 SE Acta1 down (B). All control calls are down in the group holding two
pool 24 samples except SoupX automatic's split 9 SE Lmo2 (up in it).
Recorded without interpretation.

e1_control.csv as stored:

| method | judged_in_E1 | f0_runs_with_call | eq_runs_with_call | d_eq | E1_verdict_8.3 | cp_runs_with_call | d_cp | control_rule | cp_calls | cp_calls_up_in_pool24_heavy | cp_runs_with_call_heavy_B | cp_runs_with_call_heavy_A | eq_calls | eq_calls_up_in_pool24_heavy | failed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| none | FALSE | 1 | 1 | 0 | holds | 1 | 0 | holds (control; not judged) | 1 | 0 | 1 | 0 | 1 | 0 |  |
| osca_filter | TRUE | 1 | 0 | -1 | holds | 0 | -1 | holds (control; not judged) | 0 | 0 | 0 | 0 | 0 | 0 |  |
| osca_control | TRUE | 1 | 0 | -1 | holds | 0 | -1 | holds (control; not judged) | 0 | 0 | 0 | 0 | 0 | 0 |  |
| osca_subtract | TRUE | 1 | 3 | 2 | holds | 2 | 1 | holds (control; not judged) | 3 | 0 | 1 | 1 | 5 | 0 |  |
| soupx_auto | TRUE | 1 | 1 | 0 | holds | 3 | 2 | holds (control; not judged) | 4 | 1 | 2 | 1 | 1 | 0 |  |
| soupx_hb | TRUE | 1 | 6 | 5 | fails | 3 | 2 | holds (control; not judged) | 5 | 0 | 2 | 1 | 8 | 0 |  |
| decontx | TRUE | 0 | 7 | 7 | fails | 2 | 2 | holds (control; not judged) | 2 | 0 | 1 | 1 | 7 | 0 |  |
| fastcar_primary | TRUE | 0 | 0 | 0 | holds | 0 | 0 | holds (control; not judged) | 0 | 0 | 0 | 0 | 0 | 0 |  |
| fastcar_secondary | FALSE | 1 | 1 | 0 | holds | 1 | 0 | holds (control; not judged) | 1 | 0 | 1 | 0 | 1 | 0 |  |
| fastcar_recommended | FALSE | 0 | NA | NA | not assessable | NA | NA | not assessable | NA | NA | NA | NA | NA | NA | eq_null,eqcp_null |

## 6. M2 direction (post hoc, descriptive)

*Sources: results/04b_de/posthoc/m2_direction.csv (analysis/checks/04zk_m2_direction_posthoc.R); decision log, 2026-10-17 "M2 direction".*

Per correction x mm scenario x seed, the class B false calls (without Hb)
of the step-8 mm sets split by direction in group B. Method:
analysis/checks/04zk_m2_direction_posthoc.R sources the unchanged
04_methods_de.R (anchor classes; scenarios f0 + the 6 mm; None + the six
S2 corrections; project mounted read-only, outputs in a scratch folder),
then reads its in-memory calls and DE tables; truth classes from
scenario_truth_classes(). **Check:** recomputed B_FP and B_FP_noHb equal
the stored mm_anchor and mm_truth scores_by_type.csv in all 1,920 rows (5
seeds x 384); ~8.5 min per seed. Output results/04b_de/posthoc/
m2_direction.csv.
Anchor set, seed mean (n 5) of calls up / down in group B, summed over the
4 types (totals; M2's excess subtracts f0's 0-0.4):
| Correction | w0.00 f.10 | w0.25 f.10 | w0.75 f.10 | w1.00 f.10 | w0.25 f.05 | w0.75 f.05 | f0 |
|---|---|---|---|---|---|---|---|
| None | 205.0 / 0 | 285.0 / 0 | 265.6 / 0 | 194.8 / 0.2 | 164.6 / 0 | 145.6 / 0 | 0 / 0 |
| OSCA 10% filter | 0 / 0 | 0 / 0 | 0 / 0 | 2.0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| OSCA control genes | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| OSCA subtraction | 164.8 / 0 | 43.8 / 0.2 | 0 / 1.2 | 0 / 1.8 | 3.4 / 0 | 0 / 0.8 | 0 / 0.2 |
| SoupX automatic | 182.6 / 0 | 12.0 / 1.8 | 117.0 / 0.4 | 187.4 / 0.6 | 7.0 / 0.2 | 28.0 / 0.2 | 0 / 0.4 |
| SoupX marker-guided | 160.0 / 0 | 35.4 / 0.4 | 0 / 1.4 | failed | 4.4 / 0.4 | 0 / 1.6 | 0 / 0.2 |
| DecontX | 167.8 / 0 | 17.0 / 2.2 | 4.4 / 0 | 45.4 / 0 | 0.6 / 0.4 | 0.6 / 0 | 0 / 0 |
Scenario-truth set: same direction pattern with higher counts at w0.00
(None 291.6; subtraction 249.4, SoupX automatic 264.8, marker-guided
241.8, DecontX 228.4; all up, 0 down) and w1.00 (None 256.8; OSCA 10%
filter 14.6; SoupX automatic 231.2 / 0; DecontX 50.6 / 0); other columns
within ~6 of the anchor values.
**Observation:** in every failing M2 cell (subtraction, both SoupX and
DecontX at w0.00; SoupX automatic at w0.75 and w1.00 and f.05 w0.75;
DecontX at w1.00; subtraction / marker-guided at w0.25 f.10) the class B
calls are almost all up in group B (under-correction); calls down in B
are at most ~2 per cell (seed mean), mainly subtraction and marker-guided
at w0.75. Same on the scenario-truth set. An over-correction explanation
of the M2 failures is not supported by these counts.

## 7. E, matched-error recovery (exploratory, post hoc; descriptive)

*Sources: results/04b_matched/summary.txt, cells.csv, pooled.csv, diff_vs_none.csv, pairwise.csv (analysis/04b_matched_error.R, code 4e4510c); refit logs results/04b_matched/logs/e_refit/, results/04b_matched/check_logs/refit_mm_s1.log; decision log, 2026-10-17 (seed-1 check) and 2026-10-21. Tables below were built read-only from those CSVs.*

**Identity checks: 25 / 25 refits pass** (scores_by_type.csv md5-identical to the stored Phase 4 / 4b scores; mm truth-set scoring equals stored mm_truth; OSCA keep masks reproduce the 0.05 calls). Consistency (seed-1 check): in all 289 plan-class cells whose stored FDP at FDR 0.05 is <= the target, the matched prefix is attainable and at least as long as the BH call set (0 violations).

Reading the tables: values are method - None in pooled (4-type) recovery, within seed, mean [min, max] (n contributing seeds). A seed contributes only if both the method and None attain the target in all 4 types. "–" = no contributing seed. The *None (absolute)* row gives None's own pooled recovery over the seeds where it attains.

### Unattainable per-type cells (plan rows; unique method x type x scenario x seed cells)

| Set | cells per target | 0.01 | 0.05 | 0.10 |
|---|---|---|---|---|
| phase4 | 1060 | 30 | 28 | 27 |
| fastcar | 520 | 83 | 80 | 78 |
| datacl | 616 | 28 | 26 | 25 |
| eq | 380 | 0 | 0 | 0 |
| mm | 1664 | 192 | 185 | 173 |

### Unattainable per-type cells by set and method (plan rows; 0.01 / 0.05 / 0.10, of n cells per target)

| Set | Method | n | 0.01 | 0.05 | 0.10 |
|---|---|---|---|---|---|
| phase4 | None | 160 | 28 | 26 | 25 |
| phase4 | OSCA 10% filter | 148 | 1 | 1 | 1 |
| phase4 | OSCA control genes | 148 | 1 | 1 | 1 |
| fastcar | None | 160 | 28 | 26 | 25 |
| fastcar | FastCAR primary | 160 | 31 | 30 | 29 |
| fastcar | FastCAR secondary | 148 | 24 | 24 | 24 |
| datacl | None | 160 | 28 | 26 | 25 |
| mm | None | 180 | 39 | 36 | 34 |
| mm | OSCA subtraction | 180 | 1 | 0 | 0 |
| mm | SoupX automatic | 180 | 40 | 40 | 39 |
| mm | DecontX | 180 | 25 | 24 | 23 |
| mm | FastCAR primary | 180 | 46 | 44 | 37 |
| mm | FastCAR secondary | 180 | 38 | 38 | 37 |
| mm | FastCAR recommended | 64 | 3 | 3 | 3 |

(Methods not listed: 0 unattainable at every target.)

### Unattainable per-type cells by set, scenario and method (plan rows; 0.01 / 0.05 / 0.10; only nonzero)

| Set | Scenario | Method | n | 0.01 | 0.05 | 0.10 |
|---|---|---|---|---|---|---|
| phase4 | c1_f0.05 | None | 20 | 1 | 0 | 0 |
| phase4 | c1_f0.10 | None | 20 | 6 | 6 | 6 |
| phase4 | c6_f0.05 | None | 20 | 1 | 0 | 0 |
| phase4 | c6_f0.10 | None | 20 | 5 | 5 | 4 |
| phase4 | c6_f0.20 | None | 20 | 15 | 15 | 15 |
| phase4 | c6_f0.20 | OSCA 10% filter | 20 | 1 | 1 | 1 |
| phase4 | c6_f0.20 | OSCA control genes | 20 | 1 | 1 | 1 |
| fastcar | c1_f0.05 | None | 20 | 1 | 0 | 0 |
| fastcar | c1_f0.10 | None | 20 | 6 | 6 | 6 |
| fastcar | c1_f0.10 | FastCAR primary | 20 | 6 | 6 | 6 |
| fastcar | c6_f0.05 | None | 20 | 1 | 0 | 0 |
| fastcar | c6_f0.05 | FastCAR primary | 20 | 1 | 0 | 0 |
| fastcar | c6_f0.10 | None | 20 | 5 | 5 | 4 |
| fastcar | c6_f0.10 | FastCAR primary | 20 | 6 | 6 | 5 |
| fastcar | c6_f0.10 | FastCAR secondary | 20 | 6 | 6 | 6 |
| fastcar | c6_f0.20 | None | 20 | 15 | 15 | 15 |
| fastcar | c6_f0.20 | FastCAR primary | 20 | 18 | 18 | 18 |
| fastcar | c6_f0.20 | FastCAR secondary | 20 | 16 | 16 | 16 |
| fastcar | c1_f0.10 | FastCAR secondary | 8 | 2 | 2 | 2 |
| datacl | c1_f0.05 | None | 20 | 1 | 0 | 0 |
| datacl | c1_f0.10 | None | 20 | 6 | 6 | 6 |
| datacl | c6_f0.05 | None | 20 | 1 | 0 | 0 |
| datacl | c6_f0.10 | None | 20 | 5 | 5 | 4 |
| datacl | c6_f0.20 | None | 20 | 15 | 15 | 15 |
| mm | c6_f0.05 | None | 20 | 1 | 0 | 0 |
| mm | c6_f0.05 | FastCAR primary | 20 | 1 | 0 | 0 |
| mm | c6_f0.10 | None | 20 | 5 | 5 | 4 |
| mm | c6_f0.10 | FastCAR primary | 20 | 6 | 6 | 5 |
| mm | c6_f0.10 | FastCAR secondary | 20 | 6 | 6 | 6 |
| mm | mm_w0.00_c6_f0.10 | SoupX automatic | 20 | 12 | 12 | 12 |
| mm | mm_w0.00_c6_f0.10 | DecontX | 20 | 17 | 17 | 17 |
| mm | mm_w0.00_c6_f0.10 | FastCAR primary | 20 | 1 | 1 | 0 |
| mm | mm_w0.25_c6_f0.10 | None | 20 | 1 | 0 | 0 |
| mm | mm_w0.25_c6_f0.10 | DecontX | 20 | 1 | 1 | 1 |
| mm | mm_w0.25_c6_f0.10 | FastCAR primary | 20 | 2 | 1 | 0 |
| mm | mm_w0.75_c6_f0.10 | None | 20 | 12 | 12 | 12 |
| mm | mm_w0.75_c6_f0.10 | SoupX automatic | 20 | 9 | 9 | 8 |
| mm | mm_w0.75_c6_f0.10 | FastCAR primary | 20 | 15 | 15 | 14 |
| mm | mm_w0.75_c6_f0.10 | FastCAR secondary | 20 | 13 | 13 | 13 |
| mm | mm_w1.00_c6_f0.10 | None | 20 | 18 | 18 | 18 |
| mm | mm_w1.00_c6_f0.10 | OSCA subtraction | 20 | 1 | 0 | 0 |
| mm | mm_w1.00_c6_f0.10 | SoupX automatic | 20 | 19 | 19 | 19 |
| mm | mm_w1.00_c6_f0.10 | DecontX | 20 | 7 | 6 | 5 |
| mm | mm_w1.00_c6_f0.10 | FastCAR primary | 20 | 17 | 17 | 17 |
| mm | mm_w1.00_c6_f0.10 | FastCAR secondary | 20 | 18 | 18 | 18 |
| mm | mm_w0.25_c6_f0.05 | None | 20 | 1 | 0 | 0 |
| mm | mm_w0.75_c6_f0.05 | None | 20 | 1 | 1 | 0 |
| mm | mm_w0.75_c6_f0.05 | FastCAR primary | 20 | 4 | 4 | 1 |
| mm | mm_w0.75_c6_f0.05 | FastCAR secondary | 20 | 1 | 1 | 0 |
| mm | mm_w0.75_c6_f0.10 | FastCAR recommended | 4 | 2 | 2 | 2 |
| mm | mm_w1.00_c6_f0.10 | FastCAR recommended | 4 | 1 | 1 | 1 |

### Pooled (4-type) cells not attained, by set and target (method x scenario x seed x class set; failures excluded)

| Set | class set | pooled cells per target | 0.01 | 0.05 | 0.10 |
|---|---|---|---|---|---|
| phase4 | plan | 265 | 15 | 13 | 13 |
| fastcar | plan | 130 | 35 | 32 | 31 |
| datacl | plan | 154 | 13 | 11 | 11 |
| eq | plan | 95 | 0 | 0 | 0 |
| mm | plan | 416 | 79 | 73 | 65 |
| mm | truth | 273 | 67 | 63 | 56 |


**phase4 — class A — plan classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| f0 | *None (absolute)* | 0.764 [0.723, 0.807] (5) | 0.844 [0.795, 0.905] (5) | 0.869 [0.830, 0.917] (5) |
| f0 | OSCA 10% filter | -0.043 [-0.065, -0.013] (5) | -0.022 [-0.030, -0.010] (5) | -0.024 [-0.030, -0.013] (5) |
| f0 | OSCA control genes | -0.119 [-0.145, -0.102] (5) | -0.101 [-0.113, -0.083] (5) | -0.105 [-0.120, -0.085] (5) |
| f0 | OSCA subtraction | -0.001 [-0.037, +0.015] (5) | +0.003 [-0.003, +0.013] (5) | +0.001 [-0.002, +0.005] (5) |
| f0 | SoupX automatic | +0.006 [-0.048, +0.052] (5) | +0.001 [-0.008, +0.010] (5) | -0.002 [-0.005, +0.003] (5) |
| f0 | SoupX marker-guided | +0.000 [-0.015, +0.015] (5) | -0.001 [-0.010, +0.007] (5) | -0.002 [-0.010, +0.005] (5) |
| f0 | DecontX | +0.003 [-0.020, +0.033] (5) | +0.006 [-0.015, +0.018] (5) | +0.004 [-0.005, +0.010] (5) |
| c6_f0.02 | *None (absolute)* | 0.366 [0.188, 0.477] (5) | 0.587 [0.487, 0.675] (5) | 0.753 [0.725, 0.812] (5) |
| c6_f0.02 | OSCA 10% filter | +0.291 [+0.110, +0.468] (5) | +0.162 [+0.100, +0.225] (5) | +0.020 [+0.003, +0.040] (5) |
| c6_f0.02 | OSCA control genes | +0.030 [-0.268, +0.305] (5) | -0.142 [-0.380, +0.050] (5) | -0.283 [-0.470, -0.155] (5) |
| c6_f0.02 | OSCA subtraction | +0.335 [+0.152, +0.502] (5) | +0.224 [+0.147, +0.305] (5) | +0.097 [+0.068, +0.140] (5) |
| c6_f0.02 | SoupX automatic | +0.420 [+0.305, +0.570] (5) | +0.258 [+0.193, +0.318] (5) | +0.116 [+0.097, +0.147] (5) |
| c6_f0.02 | SoupX marker-guided | +0.312 [+0.105, +0.487] (5) | +0.212 [+0.142, +0.287] (5) | +0.086 [+0.045, +0.135] (5) |
| c6_f0.02 | DecontX | +0.384 [+0.250, +0.502] (5) | +0.257 [+0.205, +0.305] (5) | +0.117 [+0.097, +0.147] (5) |
| c6_f0.05 | *None (absolute)* | 0.120 [0.065, 0.207] (4) | 0.151 [0.095, 0.242] (5) | 0.298 [0.210, 0.410] (5) |
| c6_f0.05 | OSCA 10% filter | +0.428 [+0.265, +0.497] (4) | +0.474 [+0.378, +0.535] (5) | +0.352 [+0.250, +0.422] (5) |
| c6_f0.05 | OSCA control genes | +0.199 [-0.045, +0.362] (4) | +0.224 [-0.033, +0.395] (5) | +0.096 [-0.180, +0.302] (5) |
| c6_f0.05 | OSCA subtraction | +0.567 [+0.383, +0.680] (4) | +0.676 [+0.573, +0.743] (5) | +0.560 [+0.455, +0.613] (5) |
| c6_f0.05 | SoupX automatic | +0.657 [+0.545, +0.730] (4) | +0.692 [+0.608, +0.743] (5) | +0.567 [+0.472, +0.618] (5) |
| c6_f0.05 | SoupX marker-guided | +0.562 [+0.310, +0.685] (4) | +0.664 [+0.568, +0.735] (5) | +0.548 [+0.427, +0.608] (5) |
| c6_f0.05 | DecontX | +0.644 [+0.550, +0.695] (4) | +0.692 [+0.615, +0.752] (5) | +0.571 [+0.475, +0.623] (5) |
| c6_f0.10 | *None (absolute)* | 0.015 [0.013, 0.018] (2) | 0.015 [0.013, 0.018] (2) | 0.025 [0.018, 0.033] (2) |
| c6_f0.10 | OSCA 10% filter | +0.356 [+0.315, +0.398] (2) | +0.415 [+0.390, +0.440] (2) | +0.425 [+0.400, +0.450] (2) |
| c6_f0.10 | OSCA control genes | +0.165 [+0.077, +0.253] (2) | +0.181 [+0.092, +0.270] (2) | +0.179 [+0.075, +0.282] (2) |
| c6_f0.10 | OSCA subtraction | +0.654 [+0.627, +0.680] (2) | +0.781 [+0.777, +0.785] (2) | +0.806 [+0.795, +0.818] (2) |
| c6_f0.10 | SoupX automatic | +0.681 [+0.657, +0.705] (2) | +0.796 [+0.785, +0.807] (2) | +0.829 [+0.820, +0.838] (2) |
| c6_f0.10 | SoupX marker-guided | +0.550 [+0.468, +0.632] (2) | +0.770 [+0.755, +0.785] (2) | +0.801 [+0.782, +0.820] (2) |
| c6_f0.10 | DecontX | +0.724 [+0.708, +0.740] (2) | +0.814 [+0.797, +0.830] (2) | +0.830 [+0.820, +0.840] (2) |
| c6_f0.20 | *None (absolute)* | – | – | – |
| c6_f0.20 | OSCA 10% filter | – | – | – |
| c6_f0.20 | OSCA control genes | – | – | – |
| c6_f0.20 | OSCA subtraction | – | – | – |
| c6_f0.20 | SoupX automatic | – | – | – |
| c6_f0.20 | SoupX marker-guided | – | – | – |
| c6_f0.20 | DecontX | – | – | – |

**phase4 — class C — plan classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| f0 | *None (absolute)* | 0.729 [0.679, 0.771] (5) | 0.806 [0.771, 0.843] (5) | 0.839 [0.800, 0.864] (5) |
| f0 | OSCA 10% filter | -0.554 [-0.579, -0.521] (5) | -0.584 [-0.621, -0.557] (5) | -0.604 [-0.657, -0.579] (5) |
| f0 | OSCA control genes | -0.624 [-0.664, -0.586] (5) | -0.676 [-0.707, -0.643] (5) | -0.697 [-0.714, -0.686] (5) |
| f0 | OSCA subtraction | -0.123 [-0.143, -0.100] (5) | -0.130 [-0.143, -0.114] (5) | -0.126 [-0.143, -0.114] (5) |
| f0 | SoupX automatic | -0.029 [-0.129, +0.014] (5) | -0.030 [-0.064, +0.007] (5) | -0.026 [-0.036, +0.000] (5) |
| f0 | SoupX marker-guided | -0.011 [-0.021, +0.000] (5) | -0.020 [-0.043, +0.007] (5) | -0.014 [-0.029, +0.000] (5) |
| f0 | DecontX | -0.239 [-0.307, -0.200] (5) | -0.239 [-0.271, -0.207] (5) | -0.240 [-0.286, -0.214] (5) |
| c6_f0.02 | *None (absolute)* | 0.289 [0.114, 0.421] (5) | 0.510 [0.414, 0.614] (5) | 0.690 [0.650, 0.750] (5) |
| c6_f0.02 | OSCA 10% filter | -0.244 [-0.350, -0.079] (5) | -0.446 [-0.514, -0.379] (5) | -0.621 [-0.643, -0.600] (5) |
| c6_f0.02 | OSCA control genes | -0.284 [-0.414, -0.107] (5) | -0.504 [-0.607, -0.407] (5) | -0.683 [-0.743, -0.636] (5) |
| c6_f0.02 | OSCA subtraction | +0.144 [-0.079, +0.357] (5) | +0.013 [-0.136, +0.157] (5) | -0.124 [-0.193, -0.057] (5) |
| c6_f0.02 | SoupX automatic | +0.417 [+0.314, +0.564] (5) | +0.261 [+0.193, +0.314] (5) | +0.116 [+0.079, +0.143] (5) |
| c6_f0.02 | SoupX marker-guided | +0.140 [-0.079, +0.379] (5) | +0.031 [-0.093, +0.171] (5) | -0.114 [-0.193, -0.043] (5) |
| c6_f0.02 | DecontX | +0.190 [+0.050, +0.371] (5) | +0.049 [-0.036, +0.157] (5) | -0.103 [-0.143, -0.086] (5) |
| c6_f0.05 | *None (absolute)* | 0.068 [0.036, 0.107] (4) | 0.100 [0.064, 0.150] (5) | 0.211 [0.143, 0.300] (5) |
| c6_f0.05 | OSCA 10% filter | -0.066 [-0.107, -0.036] (4) | -0.097 [-0.150, -0.064] (5) | -0.209 [-0.300, -0.136] (5) |
| c6_f0.05 | OSCA control genes | -0.066 [-0.107, -0.036] (4) | -0.099 [-0.150, -0.064] (5) | -0.210 [-0.300, -0.136] (5) |
| c6_f0.05 | OSCA subtraction | +0.348 [+0.186, +0.443] (4) | +0.449 [+0.314, +0.529] (5) | +0.373 [+0.207, +0.479] (5) |
| c6_f0.05 | SoupX automatic | +0.625 [+0.550, +0.679] (4) | +0.671 [+0.636, +0.729] (5) | +0.583 [+0.514, +0.643] (5) |
| c6_f0.05 | SoupX marker-guided | +0.336 [+0.121, +0.429] (4) | +0.460 [+0.371, +0.521] (5) | +0.384 [+0.257, +0.479] (5) |
| c6_f0.05 | DecontX | +0.395 [+0.343, +0.443] (4) | +0.444 [+0.393, +0.486] (5) | +0.371 [+0.300, +0.429] (5) |
| c6_f0.10 | *None (absolute)* | 0.036 [0.021, 0.050] (2) | 0.036 [0.021, 0.050] (2) | 0.043 [0.036, 0.050] (2) |
| c6_f0.10 | OSCA 10% filter | -0.036 [-0.050, -0.021] (2) | -0.036 [-0.050, -0.021] (2) | -0.043 [-0.050, -0.036] (2) |
| c6_f0.10 | OSCA control genes | -0.036 [-0.050, -0.021] (2) | -0.036 [-0.050, -0.021] (2) | -0.043 [-0.050, -0.036] (2) |
| c6_f0.10 | OSCA subtraction | +0.329 [+0.243, +0.414] (2) | +0.471 [+0.407, +0.536] (2) | +0.511 [+0.464, +0.557] (2) |
| c6_f0.10 | SoupX automatic | +0.539 [+0.529, +0.550] (2) | +0.689 [+0.636, +0.743] (2) | +0.718 [+0.679, +0.757] (2) |
| c6_f0.10 | SoupX marker-guided | +0.271 [+0.193, +0.350] (2) | +0.446 [+0.443, +0.450] (2) | +0.511 [+0.486, +0.536] (2) |
| c6_f0.10 | DecontX | +0.393 [+0.379, +0.407] (2) | +0.471 [+0.464, +0.479] (2) | +0.514 [+0.507, +0.521] (2) |
| c6_f0.20 | *None (absolute)* | – | – | – |
| c6_f0.20 | OSCA 10% filter | – | – | – |
| c6_f0.20 | OSCA control genes | – | – | – |
| c6_f0.20 | OSCA subtraction | – | – | – |
| c6_f0.20 | SoupX automatic | – | – | – |
| c6_f0.20 | SoupX marker-guided | – | – | – |
| c6_f0.20 | DecontX | – | – | – |

**fastcar — class A — plan classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| f0 | *None (absolute)* | 0.764 [0.723, 0.807] (5) | 0.844 [0.795, 0.905] (5) | 0.869 [0.830, 0.917] (5) |
| f0 | FastCAR primary | -0.025 [-0.055, +0.000] (5) | -0.011 [-0.025, +0.010] (5) | -0.010 [-0.020, +0.010] (5) |
| f0 | FastCAR secondary | +0.000 [+0.000, +0.000] (5) | +0.001 [+0.000, +0.002] (5) | +0.000 [-0.005, +0.003] (5) |
| f0 | FastCAR recommended | -0.096 [-0.122, -0.043] (5) | -0.071 [-0.122, -0.040] (5) | -0.065 [-0.098, -0.040] (5) |
| c6_f0.02 | *None (absolute)* | 0.366 [0.188, 0.477] (5) | 0.587 [0.487, 0.675] (5) | 0.753 [0.725, 0.812] (5) |
| c6_f0.02 | FastCAR primary | +0.079 [-0.005, +0.182] (5) | +0.072 [-0.020, +0.130] (5) | -0.011 [-0.125, +0.070] (5) |
| c6_f0.02 | FastCAR secondary | +0.035 [+0.000, +0.147] (5) | +0.033 [+0.000, +0.105] (5) | +0.016 [+0.000, +0.035] (5) |
| c6_f0.02 | FastCAR recommended | +0.072 [+0.050, +0.105] (5) | +0.011 [-0.070, +0.080] (5) | -0.052 [-0.177, +0.035] (5) |
| c6_f0.05 | *None (absolute)* | 0.120 [0.065, 0.207] (4) | 0.151 [0.095, 0.242] (5) | 0.298 [0.210, 0.410] (5) |
| c6_f0.05 | FastCAR primary | +0.022 [-0.022, +0.065] (3) | +0.102 [+0.020, +0.203] (5) | +0.117 [+0.005, +0.207] (5) |
| c6_f0.05 | FastCAR secondary | -0.001 [-0.003, +0.000] (4) | -0.004 [-0.028, +0.022] (5) | +0.003 [-0.005, +0.010] (5) |
| c6_f0.05 | FastCAR recommended | +0.120 [+0.102, +0.138] (2) | +0.210 [+0.205, +0.215] (2) | +0.231 [+0.182, +0.280] (2) |
| c6_f0.10 | *None (absolute)* | 0.015 [0.013, 0.018] (2) | 0.015 [0.013, 0.018] (2) | 0.025 [0.018, 0.033] (2) |
| c6_f0.10 | FastCAR primary | – | – | – |
| c6_f0.10 | FastCAR secondary | +0.000 [+0.000, +0.000] (2) | +0.000 [+0.000, +0.000] (2) | +0.001 [+0.000, +0.003] (2) |
| c6_f0.10 | FastCAR recommended | – | – | – |
| c6_f0.20 | *None (absolute)* | – | – | – |
| c6_f0.20 | FastCAR primary | – | – | – |
| c6_f0.20 | FastCAR secondary | – | – | – |
| c6_f0.20 | FastCAR recommended | – | – | – |

**fastcar — class C — plan classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| f0 | *None (absolute)* | 0.729 [0.679, 0.771] (5) | 0.806 [0.771, 0.843] (5) | 0.839 [0.800, 0.864] (5) |
| f0 | FastCAR primary | -0.106 [-0.136, -0.050] (5) | -0.110 [-0.150, -0.079] (5) | -0.109 [-0.157, -0.086] (5) |
| f0 | FastCAR secondary | +0.000 [+0.000, +0.000] (5) | +0.000 [+0.000, +0.000] (5) | -0.001 [-0.007, +0.000] (5) |
| f0 | FastCAR recommended | -0.233 [-0.314, -0.157] (5) | -0.217 [-0.271, -0.200] (5) | -0.230 [-0.321, -0.186] (5) |
| c6_f0.02 | *None (absolute)* | 0.289 [0.114, 0.421] (5) | 0.510 [0.414, 0.614] (5) | 0.690 [0.650, 0.750] (5) |
| c6_f0.02 | FastCAR primary | +0.016 [-0.057, +0.129] (5) | -0.024 [-0.107, +0.050] (5) | -0.129 [-0.193, -0.079] (5) |
| c6_f0.02 | FastCAR secondary | +0.031 [-0.007, +0.136] (5) | +0.039 [+0.000, +0.086] (5) | +0.014 [+0.000, +0.036] (5) |
| c6_f0.02 | FastCAR recommended | -0.020 [-0.057, +0.043] (5) | -0.134 [-0.193, -0.086] (5) | -0.233 [-0.386, -0.150] (5) |
| c6_f0.05 | *None (absolute)* | 0.068 [0.036, 0.107] (4) | 0.100 [0.064, 0.150] (5) | 0.211 [0.143, 0.300] (5) |
| c6_f0.05 | FastCAR primary | -0.019 [-0.036, +0.000] (3) | +0.021 [-0.014, +0.057] (5) | +0.019 [-0.029, +0.150] (5) |
| c6_f0.05 | FastCAR secondary | +0.000 [+0.000, +0.000] (4) | -0.003 [-0.029, +0.029] (5) | +0.003 [-0.007, +0.014] (5) |
| c6_f0.05 | FastCAR recommended | +0.043 [-0.007, +0.093] (2) | +0.107 [+0.079, +0.136] (2) | +0.107 [+0.079, +0.136] (2) |
| c6_f0.10 | *None (absolute)* | 0.036 [0.021, 0.050] (2) | 0.036 [0.021, 0.050] (2) | 0.043 [0.036, 0.050] (2) |
| c6_f0.10 | FastCAR primary | – | – | – |
| c6_f0.10 | FastCAR secondary | +0.000 [+0.000, +0.000] (2) | +0.000 [+0.000, +0.000] (2) | +0.000 [+0.000, +0.000] (2) |
| c6_f0.10 | FastCAR recommended | – | – | – |
| c6_f0.20 | *None (absolute)* | – | – | – |
| c6_f0.20 | FastCAR primary | – | – | – |
| c6_f0.20 | FastCAR secondary | – | – | – |
| c6_f0.20 | FastCAR recommended | – | – | – |

**datacl — class A — plan classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| f0 | *None (absolute)* | 0.764 [0.723, 0.807] (5) | 0.844 [0.795, 0.905] (5) | 0.869 [0.830, 0.917] (5) |
| f0 | SoupX automatic | -0.013 [-0.080, +0.018] (5) | +0.003 [-0.010, +0.010] (5) | -0.003 [-0.007, +0.002] (5) |
| f0 | SoupX marker-guided | -0.021 [-0.102, +0.013] (5) | -0.003 [-0.013, +0.005] (5) | -0.002 [-0.013, +0.008] (5) |
| f0 | DecontX | -0.024 [-0.077, +0.003] (5) | -0.001 [-0.015, +0.013] (5) | -0.000 [-0.007, +0.005] (5) |
| c6_f0.02 | *None (absolute)* | 0.366 [0.188, 0.477] (5) | 0.587 [0.487, 0.675] (5) | 0.753 [0.725, 0.812] (5) |
| c6_f0.02 | SoupX automatic | +0.398 [+0.255, +0.568] (5) | +0.252 [+0.190, +0.315] (5) | +0.113 [+0.098, +0.147] (5) |
| c6_f0.02 | SoupX marker-guided | +0.354 [+0.140, +0.537] (5) | +0.227 [+0.147, +0.305] (5) | +0.096 [+0.060, +0.145] (5) |
| c6_f0.02 | DecontX | +0.342 [+0.235, +0.395] (5) | +0.253 [+0.200, +0.300] (5) | +0.114 [+0.100, +0.150] (5) |
| c6_f0.05 | *None (absolute)* | 0.120 [0.065, 0.207] (4) | 0.151 [0.095, 0.242] (5) | 0.298 [0.210, 0.410] (5) |
| c6_f0.05 | SoupX automatic | +0.638 [+0.527, +0.718] (4) | +0.684 [+0.595, +0.745] (5) | +0.569 [+0.465, +0.630] (5) |
| c6_f0.05 | SoupX marker-guided | +0.587 [+0.422, +0.690] (4) | +0.667 [+0.542, +0.745] (5) | +0.549 [+0.430, +0.608] (5) |
| c6_f0.05 | DecontX | +0.631 [+0.540, +0.700] (4) | +0.684 [+0.603, +0.740] (5) | +0.566 [+0.465, +0.625] (5) |
| c6_f0.10 | *None (absolute)* | 0.015 [0.013, 0.018] (2) | 0.015 [0.013, 0.018] (2) | 0.025 [0.018, 0.033] (2) |
| c6_f0.10 | SoupX automatic | +0.686 [+0.662, +0.710] (2) | +0.797 [+0.787, +0.807] (2) | +0.821 [+0.807, +0.835] (2) |
| c6_f0.10 | SoupX marker-guided | +0.630 [+0.557, +0.703] (2) | +0.770 [+0.762, +0.777] (2) | +0.806 [+0.797, +0.815] (2) |
| c6_f0.10 | DecontX | +0.654 [+0.630, +0.677] (2) | +0.806 [+0.792, +0.820] (2) | +0.826 [+0.815, +0.838] (2) |
| c6_f0.20 | *None (absolute)* | – | – | – |
| c6_f0.20 | SoupX automatic | – | – | – |
| c6_f0.20 | SoupX marker-guided | – | – | – |
| c6_f0.20 | DecontX | – | – | – |

**datacl — class C — plan classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| f0 | *None (absolute)* | 0.729 [0.679, 0.771] (5) | 0.806 [0.771, 0.843] (5) | 0.839 [0.800, 0.864] (5) |
| f0 | SoupX automatic | -0.016 [-0.107, +0.029] (5) | +0.001 [-0.014, +0.036] (5) | -0.004 [-0.029, +0.014] (5) |
| f0 | SoupX marker-guided | -0.016 [-0.114, +0.021] (5) | -0.011 [-0.029, +0.000] (5) | -0.014 [-0.036, +0.000] (5) |
| f0 | DecontX | -0.216 [-0.229, -0.193] (5) | -0.194 [-0.229, -0.150] (5) | -0.194 [-0.221, -0.164] (5) |
| c6_f0.02 | *None (absolute)* | 0.289 [0.114, 0.421] (5) | 0.510 [0.414, 0.614] (5) | 0.690 [0.650, 0.750] (5) |
| c6_f0.02 | SoupX automatic | +0.431 [+0.293, +0.614] (5) | +0.284 [+0.229, +0.350] (5) | +0.139 [+0.100, +0.179] (5) |
| c6_f0.02 | SoupX marker-guided | +0.153 [-0.050, +0.393] (5) | +0.023 [-0.086, +0.136] (5) | -0.114 [-0.164, -0.064] (5) |
| c6_f0.02 | DecontX | +0.196 [+0.086, +0.321] (5) | +0.087 [-0.043, +0.200] (5) | -0.056 [-0.136, -0.014] (5) |
| c6_f0.05 | *None (absolute)* | 0.068 [0.036, 0.107] (4) | 0.100 [0.064, 0.150] (5) | 0.211 [0.143, 0.300] (5) |
| c6_f0.05 | SoupX automatic | +0.623 [+0.543, +0.700] (4) | +0.673 [+0.636, +0.714] (5) | +0.599 [+0.514, +0.664] (5) |
| c6_f0.05 | SoupX marker-guided | +0.364 [+0.207, +0.429] (4) | +0.457 [+0.357, +0.507] (5) | +0.380 [+0.286, +0.421] (5) |
| c6_f0.05 | DecontX | +0.418 [+0.371, +0.457] (4) | +0.490 [+0.436, +0.564] (5) | +0.420 [+0.307, +0.521] (5) |
| c6_f0.10 | *None (absolute)* | 0.036 [0.021, 0.050] (2) | 0.036 [0.021, 0.050] (2) | 0.043 [0.036, 0.050] (2) |
| c6_f0.10 | SoupX automatic | +0.575 [+0.543, +0.607] (2) | +0.671 [+0.636, +0.707] (2) | +0.700 [+0.671, +0.729] (2) |
| c6_f0.10 | SoupX marker-guided | +0.307 [+0.221, +0.393] (2) | +0.436 [+0.386, +0.486] (2) | +0.507 [+0.493, +0.521] (2) |
| c6_f0.10 | DecontX | +0.379 [+0.343, +0.414] (2) | +0.504 [+0.500, +0.507] (2) | +0.536 [+0.514, +0.557] (2) |
| c6_f0.20 | *None (absolute)* | – | – | – |
| c6_f0.20 | SoupX automatic | – | – | – |
| c6_f0.20 | SoupX marker-guided | – | – | – |
| c6_f0.20 | DecontX | – | – | – |

**eq — class A — plan classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| f0 | *None (absolute)* | 0.764 [0.723, 0.807] (5) | 0.844 [0.795, 0.905] (5) | 0.869 [0.830, 0.917] (5) |
| f0 | OSCA 10% filter | -0.043 [-0.065, -0.013] (5) | -0.022 [-0.030, -0.010] (5) | -0.024 [-0.030, -0.013] (5) |
| f0 | OSCA control genes | -0.119 [-0.145, -0.102] (5) | -0.101 [-0.113, -0.083] (5) | -0.105 [-0.120, -0.085] (5) |
| f0 | OSCA subtraction | -0.001 [-0.037, +0.015] (5) | +0.003 [-0.003, +0.013] (5) | +0.001 [-0.002, +0.005] (5) |
| f0 | SoupX automatic | +0.006 [-0.048, +0.052] (5) | +0.001 [-0.008, +0.010] (5) | -0.002 [-0.005, +0.003] (5) |
| f0 | SoupX marker-guided | +0.000 [-0.015, +0.015] (5) | -0.001 [-0.010, +0.007] (5) | -0.002 [-0.010, +0.005] (5) |
| f0 | DecontX | +0.003 [-0.020, +0.033] (5) | +0.006 [-0.015, +0.018] (5) | +0.004 [-0.005, +0.010] (5) |
| f0 | FastCAR primary | -0.025 [-0.055, +0.000] (5) | -0.011 [-0.025, +0.010] (5) | -0.010 [-0.020, +0.010] (5) |
| f0 | FastCAR secondary | +0.000 [+0.000, +0.000] (5) | +0.001 [+0.000, +0.002] (5) | +0.000 [-0.005, +0.003] (5) |
| f0 | FastCAR recommended | -0.096 [-0.122, -0.043] (5) | -0.071 [-0.122, -0.040] (5) | -0.065 [-0.098, -0.040] (5) |
| eq_c6_f0.05 | *None (absolute)* | 0.749 [0.693, 0.805] (5) | 0.828 [0.782, 0.877] (5) | 0.855 [0.812, 0.895] (5) |
| eq_c6_f0.05 | OSCA 10% filter | -0.422 [-0.432, -0.407] (5) | -0.449 [-0.477, -0.430] (5) | -0.459 [-0.472, -0.440] (5) |
| eq_c6_f0.05 | OSCA control genes | -0.683 [-0.723, -0.620] (5) | -0.762 [-0.797, -0.730] (5) | -0.782 [-0.812, -0.752] (5) |
| eq_c6_f0.05 | OSCA subtraction | -0.062 [-0.095, -0.038] (5) | -0.022 [-0.040, -0.013] (5) | -0.015 [-0.028, -0.005] (5) |
| eq_c6_f0.05 | SoupX automatic | +0.018 [-0.008, +0.085] (5) | +0.003 [-0.015, +0.015] (5) | +0.005 [-0.007, +0.013] (5) |
| eq_c6_f0.05 | SoupX marker-guided | -0.114 [-0.200, -0.028] (5) | -0.035 [-0.058, -0.022] (5) | -0.025 [-0.052, -0.010] (5) |
| eq_c6_f0.05 | DecontX | -0.001 [-0.045, +0.020] (5) | +0.007 [-0.002, +0.020] (5) | +0.006 [+0.002, +0.015] (5) |
| eq_c6_f0.05 | FastCAR primary | -0.061 [-0.075, -0.045] (5) | -0.041 [-0.058, -0.010] (5) | -0.028 [-0.045, +0.000] (5) |
| eq_c6_f0.05 | FastCAR secondary | -0.000 [-0.002, +0.000] (5) | +0.002 [+0.000, +0.005] (5) | +0.000 [-0.005, +0.005] (5) |
| eq_c6_f0.05 | FastCAR recommended | – | – | – |

**eq — class C — plan classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| f0 | *None (absolute)* | 0.729 [0.679, 0.771] (5) | 0.806 [0.771, 0.843] (5) | 0.839 [0.800, 0.864] (5) |
| f0 | OSCA 10% filter | -0.554 [-0.579, -0.521] (5) | -0.584 [-0.621, -0.557] (5) | -0.604 [-0.657, -0.579] (5) |
| f0 | OSCA control genes | -0.624 [-0.664, -0.586] (5) | -0.676 [-0.707, -0.643] (5) | -0.697 [-0.714, -0.686] (5) |
| f0 | OSCA subtraction | -0.123 [-0.143, -0.100] (5) | -0.130 [-0.143, -0.114] (5) | -0.126 [-0.143, -0.114] (5) |
| f0 | SoupX automatic | -0.029 [-0.129, +0.014] (5) | -0.030 [-0.064, +0.007] (5) | -0.026 [-0.036, +0.000] (5) |
| f0 | SoupX marker-guided | -0.011 [-0.021, +0.000] (5) | -0.020 [-0.043, +0.007] (5) | -0.014 [-0.029, +0.000] (5) |
| f0 | DecontX | -0.239 [-0.307, -0.200] (5) | -0.239 [-0.271, -0.207] (5) | -0.240 [-0.286, -0.214] (5) |
| f0 | FastCAR primary | -0.106 [-0.136, -0.050] (5) | -0.110 [-0.150, -0.079] (5) | -0.109 [-0.157, -0.086] (5) |
| f0 | FastCAR secondary | +0.000 [+0.000, +0.000] (5) | +0.000 [+0.000, +0.000] (5) | -0.001 [-0.007, +0.000] (5) |
| f0 | FastCAR recommended | -0.233 [-0.314, -0.157] (5) | -0.217 [-0.271, -0.200] (5) | -0.230 [-0.321, -0.186] (5) |
| eq_c6_f0.05 | *None (absolute)* | 0.631 [0.564, 0.693] (5) | 0.739 [0.686, 0.793] (5) | 0.773 [0.707, 0.821] (5) |
| eq_c6_f0.05 | OSCA 10% filter | -0.631 [-0.693, -0.564] (5) | -0.739 [-0.793, -0.686] (5) | -0.773 [-0.821, -0.707] (5) |
| eq_c6_f0.05 | OSCA control genes | -0.631 [-0.693, -0.564] (5) | -0.739 [-0.793, -0.686] (5) | -0.773 [-0.821, -0.707] (5) |
| eq_c6_f0.05 | OSCA subtraction | -0.239 [-0.307, -0.164] (5) | -0.206 [-0.271, -0.157] (5) | -0.203 [-0.257, -0.164] (5) |
| eq_c6_f0.05 | SoupX automatic | +0.059 [+0.014, +0.157] (5) | +0.017 [-0.050, +0.100] (5) | +0.021 [-0.057, +0.086] (5) |
| eq_c6_f0.05 | SoupX marker-guided | -0.283 [-0.386, -0.214] (5) | -0.201 [-0.229, -0.171] (5) | -0.193 [-0.221, -0.171] (5) |
| eq_c6_f0.05 | DecontX | -0.219 [-0.293, -0.171] (5) | -0.224 [-0.300, -0.179] (5) | -0.220 [-0.286, -0.186] (5) |
| eq_c6_f0.05 | FastCAR primary | -0.231 [-0.264, -0.164] (5) | -0.247 [-0.286, -0.221] (5) | -0.251 [-0.286, -0.221] (5) |
| eq_c6_f0.05 | FastCAR secondary | -0.004 [-0.014, +0.000] (5) | -0.004 [-0.014, +0.000] (5) | -0.004 [-0.021, +0.014] (5) |
| eq_c6_f0.05 | FastCAR recommended | – | – | – |

**mm — class A — plan classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| f0 | *None (absolute)* | 0.764 [0.723, 0.807] (5) | 0.844 [0.795, 0.905] (5) | 0.869 [0.830, 0.917] (5) |
| f0 | OSCA 10% filter | -0.043 [-0.065, -0.013] (5) | -0.022 [-0.030, -0.010] (5) | -0.024 [-0.030, -0.013] (5) |
| f0 | OSCA control genes | -0.119 [-0.145, -0.102] (5) | -0.101 [-0.113, -0.083] (5) | -0.105 [-0.120, -0.085] (5) |
| f0 | OSCA subtraction | -0.001 [-0.037, +0.015] (5) | +0.003 [-0.003, +0.013] (5) | +0.001 [-0.002, +0.005] (5) |
| f0 | SoupX automatic | +0.006 [-0.048, +0.052] (5) | +0.001 [-0.008, +0.010] (5) | -0.002 [-0.005, +0.003] (5) |
| f0 | SoupX marker-guided | +0.000 [-0.015, +0.015] (5) | -0.001 [-0.010, +0.007] (5) | -0.002 [-0.010, +0.005] (5) |
| f0 | DecontX | +0.003 [-0.020, +0.033] (5) | +0.006 [-0.015, +0.018] (5) | +0.004 [-0.005, +0.010] (5) |
| f0 | FastCAR primary | -0.025 [-0.055, +0.000] (5) | -0.011 [-0.025, +0.010] (5) | -0.010 [-0.020, +0.010] (5) |
| f0 | FastCAR secondary | +0.000 [+0.000, +0.000] (5) | +0.001 [+0.000, +0.002] (5) | +0.000 [-0.005, +0.003] (5) |
| f0 | FastCAR recommended | -0.096 [-0.122, -0.043] (5) | -0.071 [-0.122, -0.040] (5) | -0.065 [-0.098, -0.040] (5) |
| c6_f0.05 | *None (absolute)* | 0.120 [0.065, 0.207] (4) | 0.151 [0.095, 0.242] (5) | 0.298 [0.210, 0.410] (5) |
| c6_f0.05 | OSCA 10% filter | +0.428 [+0.265, +0.497] (4) | +0.474 [+0.378, +0.535] (5) | +0.352 [+0.250, +0.422] (5) |
| c6_f0.05 | OSCA control genes | +0.199 [-0.045, +0.362] (4) | +0.224 [-0.033, +0.395] (5) | +0.096 [-0.180, +0.302] (5) |
| c6_f0.05 | OSCA subtraction | +0.567 [+0.383, +0.680] (4) | +0.676 [+0.573, +0.743] (5) | +0.560 [+0.455, +0.613] (5) |
| c6_f0.05 | SoupX automatic | +0.657 [+0.545, +0.730] (4) | +0.692 [+0.608, +0.743] (5) | +0.567 [+0.472, +0.618] (5) |
| c6_f0.05 | SoupX marker-guided | +0.562 [+0.310, +0.685] (4) | +0.664 [+0.568, +0.735] (5) | +0.548 [+0.427, +0.608] (5) |
| c6_f0.05 | DecontX | +0.644 [+0.550, +0.695] (4) | +0.692 [+0.615, +0.752] (5) | +0.571 [+0.475, +0.623] (5) |
| c6_f0.05 | FastCAR primary | +0.022 [-0.022, +0.065] (3) | +0.102 [+0.020, +0.203] (5) | +0.117 [+0.005, +0.207] (5) |
| c6_f0.05 | FastCAR secondary | -0.001 [-0.003, +0.000] (4) | -0.004 [-0.028, +0.022] (5) | +0.003 [-0.005, +0.010] (5) |
| c6_f0.05 | FastCAR recommended | +0.120 [+0.102, +0.138] (2) | +0.210 [+0.205, +0.215] (2) | +0.231 [+0.182, +0.280] (2) |
| c6_f0.10 | *None (absolute)* | 0.015 [0.013, 0.018] (2) | 0.015 [0.013, 0.018] (2) | 0.025 [0.018, 0.033] (2) |
| c6_f0.10 | OSCA 10% filter | +0.356 [+0.315, +0.398] (2) | +0.415 [+0.390, +0.440] (2) | +0.425 [+0.400, +0.450] (2) |
| c6_f0.10 | OSCA control genes | +0.165 [+0.077, +0.253] (2) | +0.181 [+0.092, +0.270] (2) | +0.179 [+0.075, +0.282] (2) |
| c6_f0.10 | OSCA subtraction | +0.654 [+0.627, +0.680] (2) | +0.781 [+0.777, +0.785] (2) | +0.806 [+0.795, +0.818] (2) |
| c6_f0.10 | SoupX automatic | +0.681 [+0.657, +0.705] (2) | +0.796 [+0.785, +0.807] (2) | +0.829 [+0.820, +0.838] (2) |
| c6_f0.10 | SoupX marker-guided | +0.550 [+0.468, +0.632] (2) | +0.770 [+0.755, +0.785] (2) | +0.801 [+0.782, +0.820] (2) |
| c6_f0.10 | DecontX | +0.724 [+0.708, +0.740] (2) | +0.814 [+0.797, +0.830] (2) | +0.830 [+0.820, +0.840] (2) |
| c6_f0.10 | FastCAR primary | – | – | – |
| c6_f0.10 | FastCAR secondary | +0.000 [+0.000, +0.000] (2) | +0.000 [+0.000, +0.000] (2) | +0.001 [+0.000, +0.003] (2) |
| c6_f0.10 | FastCAR recommended | – | – | – |
| mm_w0.00_c6_f0.10 | *None (absolute)* | 0.126 [0.060, 0.170] (5) | 0.158 [0.107, 0.200] (5) | 0.194 [0.122, 0.242] (5) |
| mm_w0.00_c6_f0.10 | OSCA 10% filter | +0.486 [+0.450, +0.527] (5) | +0.537 [+0.477, +0.570] (5) | +0.570 [+0.525, +0.635] (5) |
| mm_w0.00_c6_f0.10 | OSCA control genes | +0.489 [+0.422, +0.537] (5) | +0.544 [+0.475, +0.593] (5) | +0.568 [+0.507, +0.635] (5) |
| mm_w0.00_c6_f0.10 | OSCA subtraction | -0.015 [-0.062, +0.035] (5) | -0.025 [-0.075, +0.068] (5) | -0.037 [-0.107, +0.068] (5) |
| mm_w0.00_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w0.00_c6_f0.10 | SoupX marker-guided | -0.005 [-0.043, +0.040] (5) | -0.018 [-0.062, +0.050] (5) | -0.004 [-0.068, +0.075] (5) |
| mm_w0.00_c6_f0.10 | DecontX | – | – | – |
| mm_w0.00_c6_f0.10 | FastCAR primary | +0.007 [-0.035, +0.115] (4) | +0.019 [-0.022, +0.085] (4) | +0.055 [-0.008, +0.095] (5) |
| mm_w0.00_c6_f0.10 | FastCAR secondary | -0.001 [-0.005, +0.005] (5) | -0.002 [-0.007, +0.005] (5) | -0.004 [-0.013, +0.000] (5) |
| mm_w0.00_c6_f0.10 | FastCAR recommended | -0.003 [-0.003, -0.003] (1) | -0.005 [-0.005, -0.005] (1) | -0.013 [-0.013, -0.013] (1) |
| mm_w0.25_c6_f0.10 | *None (absolute)* | 0.068 [0.040, 0.110] (4) | 0.086 [0.040, 0.152] (5) | 0.148 [0.075, 0.228] (5) |
| mm_w0.25_c6_f0.10 | OSCA 10% filter | +0.404 [+0.315, +0.438] (4) | +0.463 [+0.362, +0.522] (5) | +0.428 [+0.320, +0.502] (5) |
| mm_w0.25_c6_f0.10 | OSCA control genes | +0.343 [+0.188, +0.432] (4) | +0.405 [+0.233, +0.515] (5) | +0.371 [+0.182, +0.497] (5) |
| mm_w0.25_c6_f0.10 | OSCA subtraction | +0.403 [+0.318, +0.445] (4) | +0.529 [+0.455, +0.680] (5) | +0.564 [+0.500, +0.642] (5) |
| mm_w0.25_c6_f0.10 | SoupX automatic | +0.452 [+0.330, +0.585] (4) | +0.648 [+0.560, +0.745] (5) | +0.693 [+0.632, +0.760] (5) |
| mm_w0.25_c6_f0.10 | SoupX marker-guided | +0.411 [+0.280, +0.530] (4) | +0.570 [+0.463, +0.703] (5) | +0.606 [+0.545, +0.688] (5) |
| mm_w0.25_c6_f0.10 | DecontX | +0.282 [+0.052, +0.427] (4) | +0.581 [+0.237, +0.767] (4) | +0.682 [+0.618, +0.723] (4) |
| mm_w0.25_c6_f0.10 | FastCAR primary | +0.056 [+0.022, +0.090] (2) | +0.088 [+0.013, +0.182] (4) | +0.100 [+0.025, +0.155] (5) |
| mm_w0.25_c6_f0.10 | FastCAR secondary | +0.000 [-0.003, +0.003] (4) | +0.000 [-0.007, +0.007] (5) | +0.010 [-0.003, +0.035] (5) |
| mm_w0.25_c6_f0.10 | FastCAR recommended | +0.085 [+0.085, +0.085] (1) | +0.142 [+0.142, +0.142] (1) | +0.068 [+0.068, +0.068] (1) |
| mm_w0.75_c6_f0.10 | *None (absolute)* | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA 10% filter | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA control genes | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA subtraction | – | – | – |
| mm_w0.75_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w0.75_c6_f0.10 | SoupX marker-guided | – | – | – |
| mm_w0.75_c6_f0.10 | DecontX | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR primary | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR secondary | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR recommended | – | – | – |
| mm_w1.00_c6_f0.10 | *None (absolute)* | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA 10% filter | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA control genes | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA subtraction | – | – | – |
| mm_w1.00_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w1.00_c6_f0.10 | SoupX marker-guided | – | – | – |
| mm_w1.00_c6_f0.10 | DecontX | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR primary | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR secondary | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR recommended | – | – | – |
| mm_w0.25_c6_f0.05 | *None (absolute)* | 0.224 [0.177, 0.300] (4) | 0.321 [0.220, 0.375] (5) | 0.438 [0.335, 0.507] (5) |
| mm_w0.25_c6_f0.05 | OSCA 10% filter | +0.372 [+0.200, +0.465] (4) | +0.349 [+0.270, +0.460] (5) | +0.264 [+0.160, +0.372] (5) |
| mm_w0.25_c6_f0.05 | OSCA control genes | +0.307 [+0.105, +0.443] (4) | +0.293 [+0.172, +0.438] (5) | +0.207 [+0.058, +0.352] (5) |
| mm_w0.25_c6_f0.05 | OSCA subtraction | +0.474 [+0.380, +0.583] (4) | +0.500 [+0.455, +0.585] (5) | +0.423 [+0.350, +0.502] (5) |
| mm_w0.25_c6_f0.05 | SoupX automatic | +0.457 [+0.333, +0.540] (4) | +0.499 [+0.438, +0.583] (5) | +0.419 [+0.350, +0.492] (5) |
| mm_w0.25_c6_f0.05 | SoupX marker-guided | +0.481 [+0.352, +0.603] (4) | +0.497 [+0.458, +0.580] (5) | +0.419 [+0.362, +0.500] (5) |
| mm_w0.25_c6_f0.05 | DecontX | +0.458 [+0.388, +0.598] (4) | +0.501 [+0.430, +0.588] (5) | +0.420 [+0.352, +0.492] (5) |
| mm_w0.25_c6_f0.05 | FastCAR primary | +0.082 [+0.045, +0.128] (4) | +0.112 [+0.087, +0.130] (5) | +0.077 [+0.037, +0.102] (5) |
| mm_w0.25_c6_f0.05 | FastCAR secondary | -0.004 [-0.013, +0.000] (4) | +0.009 [-0.003, +0.043] (5) | +0.004 [-0.003, +0.015] (5) |
| mm_w0.25_c6_f0.05 | FastCAR recommended | +0.189 [+0.165, +0.212] (2) | +0.194 [+0.117, +0.270] (2) | +0.163 [+0.085, +0.240] (2) |
| mm_w0.75_c6_f0.05 | *None (absolute)* | 0.055 [0.028, 0.080] (4) | 0.076 [0.028, 0.152] (4) | 0.136 [0.090, 0.188] (5) |
| mm_w0.75_c6_f0.05 | OSCA 10% filter | +0.487 [+0.422, +0.527] (4) | +0.544 [+0.460, +0.615] (4) | +0.534 [+0.477, +0.583] (5) |
| mm_w0.75_c6_f0.05 | OSCA control genes | +0.141 [+0.000, +0.198] (4) | +0.136 [-0.072, +0.215] (4) | +0.070 [-0.098, +0.188] (5) |
| mm_w0.75_c6_f0.05 | OSCA subtraction | +0.516 [+0.383, +0.708] (4) | +0.657 [+0.562, +0.800] (4) | +0.663 [+0.615, +0.780] (5) |
| mm_w0.75_c6_f0.05 | SoupX automatic | +0.268 [+0.155, +0.367] (4) | +0.511 [+0.438, +0.632] (4) | +0.651 [+0.625, +0.703] (5) |
| mm_w0.75_c6_f0.05 | SoupX marker-guided | +0.492 [+0.367, +0.672] (4) | +0.649 [+0.560, +0.767] (4) | +0.643 [+0.598, +0.757] (5) |
| mm_w0.75_c6_f0.05 | DecontX | +0.690 [+0.652, +0.728] (4) | +0.758 [+0.693, +0.843] (4) | +0.733 [+0.680, +0.802] (5) |
| mm_w0.75_c6_f0.05 | FastCAR primary | +0.033 [+0.033, +0.033] (1) | +0.033 [+0.033, +0.033] (1) | +0.091 [+0.013, +0.140] (4) |
| mm_w0.75_c6_f0.05 | FastCAR secondary | -0.001 [-0.003, +0.000] (4) | +0.000 [-0.003, +0.003] (4) | +0.000 [+0.000, +0.000] (5) |
| mm_w0.75_c6_f0.05 | FastCAR recommended | +0.068 [+0.068, +0.068] (1) | +0.133 [+0.133, +0.133] (1) | +0.193 [+0.175, +0.210] (2) |

**mm — class C — plan classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| f0 | *None (absolute)* | 0.729 [0.679, 0.771] (5) | 0.806 [0.771, 0.843] (5) | 0.839 [0.800, 0.864] (5) |
| f0 | OSCA 10% filter | -0.554 [-0.579, -0.521] (5) | -0.584 [-0.621, -0.557] (5) | -0.604 [-0.657, -0.579] (5) |
| f0 | OSCA control genes | -0.624 [-0.664, -0.586] (5) | -0.676 [-0.707, -0.643] (5) | -0.697 [-0.714, -0.686] (5) |
| f0 | OSCA subtraction | -0.123 [-0.143, -0.100] (5) | -0.130 [-0.143, -0.114] (5) | -0.126 [-0.143, -0.114] (5) |
| f0 | SoupX automatic | -0.029 [-0.129, +0.014] (5) | -0.030 [-0.064, +0.007] (5) | -0.026 [-0.036, +0.000] (5) |
| f0 | SoupX marker-guided | -0.011 [-0.021, +0.000] (5) | -0.020 [-0.043, +0.007] (5) | -0.014 [-0.029, +0.000] (5) |
| f0 | DecontX | -0.239 [-0.307, -0.200] (5) | -0.239 [-0.271, -0.207] (5) | -0.240 [-0.286, -0.214] (5) |
| f0 | FastCAR primary | -0.106 [-0.136, -0.050] (5) | -0.110 [-0.150, -0.079] (5) | -0.109 [-0.157, -0.086] (5) |
| f0 | FastCAR secondary | +0.000 [+0.000, +0.000] (5) | +0.000 [+0.000, +0.000] (5) | -0.001 [-0.007, +0.000] (5) |
| f0 | FastCAR recommended | -0.233 [-0.314, -0.157] (5) | -0.217 [-0.271, -0.200] (5) | -0.230 [-0.321, -0.186] (5) |
| c6_f0.05 | *None (absolute)* | 0.068 [0.036, 0.107] (4) | 0.100 [0.064, 0.150] (5) | 0.211 [0.143, 0.300] (5) |
| c6_f0.05 | OSCA 10% filter | -0.066 [-0.107, -0.036] (4) | -0.097 [-0.150, -0.064] (5) | -0.209 [-0.300, -0.136] (5) |
| c6_f0.05 | OSCA control genes | -0.066 [-0.107, -0.036] (4) | -0.099 [-0.150, -0.064] (5) | -0.210 [-0.300, -0.136] (5) |
| c6_f0.05 | OSCA subtraction | +0.348 [+0.186, +0.443] (4) | +0.449 [+0.314, +0.529] (5) | +0.373 [+0.207, +0.479] (5) |
| c6_f0.05 | SoupX automatic | +0.625 [+0.550, +0.679] (4) | +0.671 [+0.636, +0.729] (5) | +0.583 [+0.514, +0.643] (5) |
| c6_f0.05 | SoupX marker-guided | +0.336 [+0.121, +0.429] (4) | +0.460 [+0.371, +0.521] (5) | +0.384 [+0.257, +0.479] (5) |
| c6_f0.05 | DecontX | +0.395 [+0.343, +0.443] (4) | +0.444 [+0.393, +0.486] (5) | +0.371 [+0.300, +0.429] (5) |
| c6_f0.05 | FastCAR primary | -0.019 [-0.036, +0.000] (3) | +0.021 [-0.014, +0.057] (5) | +0.019 [-0.029, +0.150] (5) |
| c6_f0.05 | FastCAR secondary | +0.000 [+0.000, +0.000] (4) | -0.003 [-0.029, +0.029] (5) | +0.003 [-0.007, +0.014] (5) |
| c6_f0.05 | FastCAR recommended | +0.043 [-0.007, +0.093] (2) | +0.107 [+0.079, +0.136] (2) | +0.107 [+0.079, +0.136] (2) |
| c6_f0.10 | *None (absolute)* | 0.036 [0.021, 0.050] (2) | 0.036 [0.021, 0.050] (2) | 0.043 [0.036, 0.050] (2) |
| c6_f0.10 | OSCA 10% filter | -0.036 [-0.050, -0.021] (2) | -0.036 [-0.050, -0.021] (2) | -0.043 [-0.050, -0.036] (2) |
| c6_f0.10 | OSCA control genes | -0.036 [-0.050, -0.021] (2) | -0.036 [-0.050, -0.021] (2) | -0.043 [-0.050, -0.036] (2) |
| c6_f0.10 | OSCA subtraction | +0.329 [+0.243, +0.414] (2) | +0.471 [+0.407, +0.536] (2) | +0.511 [+0.464, +0.557] (2) |
| c6_f0.10 | SoupX automatic | +0.539 [+0.529, +0.550] (2) | +0.689 [+0.636, +0.743] (2) | +0.718 [+0.679, +0.757] (2) |
| c6_f0.10 | SoupX marker-guided | +0.271 [+0.193, +0.350] (2) | +0.446 [+0.443, +0.450] (2) | +0.511 [+0.486, +0.536] (2) |
| c6_f0.10 | DecontX | +0.393 [+0.379, +0.407] (2) | +0.471 [+0.464, +0.479] (2) | +0.514 [+0.507, +0.521] (2) |
| c6_f0.10 | FastCAR primary | – | – | – |
| c6_f0.10 | FastCAR secondary | +0.000 [+0.000, +0.000] (2) | +0.000 [+0.000, +0.000] (2) | +0.000 [+0.000, +0.000] (2) |
| c6_f0.10 | FastCAR recommended | – | – | – |
| mm_w0.00_c6_f0.10 | *None (absolute)* | 0.116 [0.057, 0.171] (5) | 0.156 [0.093, 0.207] (5) | 0.179 [0.136, 0.221] (5) |
| mm_w0.00_c6_f0.10 | OSCA 10% filter | +0.009 [-0.071, +0.079] (5) | +0.010 [-0.086, +0.064] (5) | +0.011 [-0.086, +0.071] (5) |
| mm_w0.00_c6_f0.10 | OSCA control genes | -0.059 [-0.114, +0.000] (5) | -0.080 [-0.143, -0.014] (5) | -0.094 [-0.143, -0.064] (5) |
| mm_w0.00_c6_f0.10 | OSCA subtraction | -0.057 [-0.114, -0.007] (5) | -0.071 [-0.136, +0.007] (5) | -0.076 [-0.136, -0.007] (5) |
| mm_w0.00_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w0.00_c6_f0.10 | SoupX marker-guided | -0.043 [-0.100, +0.000] (5) | -0.064 [-0.136, -0.007] (5) | -0.040 [-0.100, +0.036] (5) |
| mm_w0.00_c6_f0.10 | DecontX | – | – | – |
| mm_w0.00_c6_f0.10 | FastCAR primary | -0.066 [-0.121, -0.014] (4) | -0.091 [-0.143, -0.050] (4) | -0.081 [-0.136, -0.043] (5) |
| mm_w0.00_c6_f0.10 | FastCAR secondary | -0.004 [-0.014, +0.007] (5) | -0.011 [-0.014, -0.007] (5) | -0.006 [-0.014, +0.000] (5) |
| mm_w0.00_c6_f0.10 | FastCAR recommended | -0.064 [-0.064, -0.064] (1) | -0.079 [-0.079, -0.079] (1) | -0.093 [-0.093, -0.093] (1) |
| mm_w0.25_c6_f0.10 | *None (absolute)* | 0.064 [0.043, 0.093] (4) | 0.080 [0.043, 0.121] (5) | 0.133 [0.071, 0.186] (5) |
| mm_w0.25_c6_f0.10 | OSCA 10% filter | -0.062 [-0.093, -0.043] (4) | -0.079 [-0.121, -0.043] (5) | -0.131 [-0.186, -0.064] (5) |
| mm_w0.25_c6_f0.10 | OSCA control genes | -0.064 [-0.093, -0.043] (4) | -0.080 [-0.121, -0.043] (5) | -0.133 [-0.186, -0.071] (5) |
| mm_w0.25_c6_f0.10 | OSCA subtraction | +0.239 [+0.150, +0.293] (4) | +0.371 [+0.271, +0.507] (5) | +0.399 [+0.329, +0.529] (5) |
| mm_w0.25_c6_f0.10 | SoupX automatic | +0.179 [+0.129, +0.250] (4) | +0.343 [+0.293, +0.450] (5) | +0.406 [+0.329, +0.550] (5) |
| mm_w0.25_c6_f0.10 | SoupX marker-guided | +0.270 [+0.157, +0.379] (4) | +0.414 [+0.307, +0.529] (5) | +0.451 [+0.357, +0.550] (5) |
| mm_w0.25_c6_f0.10 | DecontX | +0.109 [+0.007, +0.171] (4) | +0.327 [+0.093, +0.464] (4) | +0.409 [+0.379, +0.464] (4) |
| mm_w0.25_c6_f0.10 | FastCAR primary | +0.018 [+0.014, +0.021] (2) | +0.002 [-0.079, +0.079] (4) | -0.020 [-0.071, +0.064] (5) |
| mm_w0.25_c6_f0.10 | FastCAR secondary | +0.000 [+0.000, +0.000] (4) | +0.003 [+0.000, +0.014] (5) | +0.007 [+0.000, +0.014] (5) |
| mm_w0.25_c6_f0.10 | FastCAR recommended | +0.021 [+0.021, +0.021] (1) | +0.057 [+0.057, +0.057] (1) | -0.043 [-0.043, -0.043] (1) |
| mm_w0.75_c6_f0.10 | *None (absolute)* | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA 10% filter | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA control genes | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA subtraction | – | – | – |
| mm_w0.75_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w0.75_c6_f0.10 | SoupX marker-guided | – | – | – |
| mm_w0.75_c6_f0.10 | DecontX | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR primary | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR secondary | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR recommended | – | – | – |
| mm_w1.00_c6_f0.10 | *None (absolute)* | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA 10% filter | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA control genes | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA subtraction | – | – | – |
| mm_w1.00_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w1.00_c6_f0.10 | SoupX marker-guided | – | – | – |
| mm_w1.00_c6_f0.10 | DecontX | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR primary | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR secondary | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR recommended | – | – | – |
| mm_w0.25_c6_f0.05 | *None (absolute)* | 0.145 [0.100, 0.193] (4) | 0.229 [0.136, 0.279] (5) | 0.344 [0.286, 0.407] (5) |
| mm_w0.25_c6_f0.05 | OSCA 10% filter | -0.141 [-0.186, -0.093] (4) | -0.220 [-0.271, -0.121] (5) | -0.334 [-0.400, -0.264] (5) |
| mm_w0.25_c6_f0.05 | OSCA control genes | -0.143 [-0.193, -0.093] (4) | -0.221 [-0.271, -0.121] (5) | -0.337 [-0.407, -0.271] (5) |
| mm_w0.25_c6_f0.05 | OSCA subtraction | +0.368 [+0.257, +0.471] (4) | +0.427 [+0.343, +0.529] (5) | +0.353 [+0.250, +0.400] (5) |
| mm_w0.25_c6_f0.05 | SoupX automatic | +0.388 [+0.336, +0.450] (4) | +0.467 [+0.364, +0.543] (5) | +0.394 [+0.343, +0.450] (5) |
| mm_w0.25_c6_f0.05 | SoupX marker-guided | +0.409 [+0.300, +0.507] (4) | +0.449 [+0.350, +0.536] (5) | +0.377 [+0.343, +0.429] (5) |
| mm_w0.25_c6_f0.05 | DecontX | +0.257 [+0.186, +0.343] (4) | +0.307 [+0.250, +0.436] (5) | +0.236 [+0.150, +0.314] (5) |
| mm_w0.25_c6_f0.05 | FastCAR primary | +0.014 [-0.043, +0.100] (4) | +0.007 [-0.093, +0.079] (5) | -0.057 [-0.100, -0.007] (5) |
| mm_w0.25_c6_f0.05 | FastCAR secondary | -0.004 [-0.007, +0.000] (4) | +0.011 [-0.007, +0.050] (5) | -0.003 [-0.021, +0.029] (5) |
| mm_w0.25_c6_f0.05 | FastCAR recommended | +0.111 [+0.107, +0.114] (2) | +0.089 [+0.036, +0.143] (2) | +0.011 [-0.021, +0.043] (2) |
| mm_w0.75_c6_f0.05 | *None (absolute)* | 0.048 [0.036, 0.057] (4) | 0.061 [0.036, 0.086] (4) | 0.091 [0.050, 0.121] (5) |
| mm_w0.75_c6_f0.05 | OSCA 10% filter | -0.046 [-0.057, -0.036] (4) | -0.059 [-0.086, -0.036] (4) | -0.087 [-0.121, -0.043] (5) |
| mm_w0.75_c6_f0.05 | OSCA control genes | -0.048 [-0.057, -0.036] (4) | -0.061 [-0.086, -0.036] (4) | -0.091 [-0.121, -0.050] (5) |
| mm_w0.75_c6_f0.05 | OSCA subtraction | +0.298 [+0.186, +0.371] (4) | +0.404 [+0.343, +0.436] (4) | +0.407 [+0.364, +0.486] (5) |
| mm_w0.75_c6_f0.05 | SoupX automatic | +0.146 [+0.036, +0.207] (4) | +0.382 [+0.321, +0.414] (4) | +0.603 [+0.507, +0.636] (5) |
| mm_w0.75_c6_f0.05 | SoupX marker-guided | +0.286 [+0.164, +0.371] (4) | +0.420 [+0.386, +0.450] (4) | +0.417 [+0.343, +0.471] (5) |
| mm_w0.75_c6_f0.05 | DecontX | +0.386 [+0.321, +0.429] (4) | +0.463 [+0.407, +0.507] (4) | +0.477 [+0.414, +0.536] (5) |
| mm_w0.75_c6_f0.05 | FastCAR primary | -0.021 [-0.021, -0.021] (1) | -0.021 [-0.021, -0.021] (1) | +0.027 [-0.014, +0.071] (4) |
| mm_w0.75_c6_f0.05 | FastCAR secondary | -0.004 [-0.007, +0.000] (4) | -0.002 [-0.007, +0.000] (4) | +0.001 [+0.000, +0.007] (5) |
| mm_w0.75_c6_f0.05 | FastCAR recommended | -0.007 [-0.007, -0.007] (1) | +0.021 [+0.021, +0.021] (1) | +0.100 [+0.086, +0.114] (2) |

**mm — class A — truth classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| mm_w0.00_c6_f0.10 | *None (absolute)* | 0.127 [0.063, 0.171] (5) | 0.157 [0.100, 0.194] (5) | 0.191 [0.115, 0.224] (5) |
| mm_w0.00_c6_f0.10 | OSCA 10% filter | +0.491 [+0.445, +0.552] (5) | +0.547 [+0.484, +0.596] (5) | +0.583 [+0.532, +0.655] (5) |
| mm_w0.00_c6_f0.10 | OSCA control genes | +0.502 [+0.428, +0.566] (5) | +0.563 [+0.496, +0.619] (5) | +0.590 [+0.540, +0.658] (5) |
| mm_w0.00_c6_f0.10 | OSCA subtraction | -0.014 [-0.065, +0.041] (5) | -0.023 [-0.074, +0.077] (5) | -0.033 [-0.094, +0.074] (5) |
| mm_w0.00_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w0.00_c6_f0.10 | SoupX marker-guided | -0.005 [-0.048, +0.047] (5) | -0.016 [-0.056, +0.062] (5) | +0.001 [-0.044, +0.080] (5) |
| mm_w0.00_c6_f0.10 | DecontX | – | – | – |
| mm_w0.00_c6_f0.10 | FastCAR primary | +0.004 [-0.041, +0.099] (4) | +0.018 [-0.013, +0.075] (4) | +0.064 [+0.006, +0.099] (5) |
| mm_w0.00_c6_f0.10 | FastCAR secondary | -0.001 [-0.006, +0.003] (5) | -0.004 [-0.010, +0.000] (5) | -0.004 [-0.018, +0.000] (5) |
| mm_w0.00_c6_f0.10 | FastCAR recommended | -0.003 [-0.003, -0.003] (1) | +0.003 [+0.003, +0.003] (1) | -0.006 [-0.006, -0.006] (1) |
| mm_w0.25_c6_f0.10 | *None (absolute)* | 0.068 [0.037, 0.110] (4) | 0.083 [0.037, 0.139] (5) | 0.147 [0.072, 0.214] (5) |
| mm_w0.25_c6_f0.10 | OSCA 10% filter | +0.426 [+0.327, +0.474] (4) | +0.489 [+0.386, +0.565] (5) | +0.451 [+0.340, +0.516] (5) |
| mm_w0.25_c6_f0.10 | OSCA control genes | +0.366 [+0.209, +0.449] (4) | +0.431 [+0.265, +0.529] (5) | +0.394 [+0.212, +0.511] (5) |
| mm_w0.25_c6_f0.10 | OSCA subtraction | +0.404 [+0.314, +0.457] (4) | +0.535 [+0.448, +0.696] (5) | +0.567 [+0.503, +0.652] (5) |
| mm_w0.25_c6_f0.10 | SoupX automatic | +0.453 [+0.337, +0.579] (4) | +0.658 [+0.568, +0.755] (5) | +0.699 [+0.646, +0.754] (5) |
| mm_w0.25_c6_f0.10 | SoupX marker-guided | +0.413 [+0.265, +0.543] (4) | +0.577 [+0.465, +0.716] (5) | +0.610 [+0.549, +0.698] (5) |
| mm_w0.25_c6_f0.10 | DecontX | +0.285 [+0.052, +0.435] (4) | +0.592 [+0.232, +0.791] (4) | +0.687 [+0.630, +0.730] (4) |
| mm_w0.25_c6_f0.10 | FastCAR primary | +0.054 [+0.028, +0.079] (2) | +0.090 [+0.011, +0.172] (4) | +0.101 [+0.033, +0.142] (5) |
| mm_w0.25_c6_f0.10 | FastCAR secondary | -0.000 [-0.003, +0.003] (4) | -0.000 [-0.008, +0.008] (5) | +0.010 [-0.005, +0.038] (5) |
| mm_w0.25_c6_f0.10 | FastCAR recommended | +0.100 [+0.100, +0.100] (1) | +0.156 [+0.156, +0.156] (1) | +0.075 [+0.075, +0.075] (1) |
| mm_w0.75_c6_f0.10 | *None (absolute)* | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA 10% filter | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA control genes | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA subtraction | – | – | – |
| mm_w0.75_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w0.75_c6_f0.10 | SoupX marker-guided | – | – | – |
| mm_w0.75_c6_f0.10 | DecontX | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR primary | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR secondary | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR recommended | – | – | – |
| mm_w1.00_c6_f0.10 | *None (absolute)* | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA 10% filter | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA control genes | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA subtraction | – | – | – |
| mm_w1.00_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w1.00_c6_f0.10 | SoupX marker-guided | – | – | – |
| mm_w1.00_c6_f0.10 | DecontX | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR primary | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR secondary | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR recommended | – | – | – |
| mm_w0.25_c6_f0.05 | *None (absolute)* | 0.218 [0.171, 0.290] (4) | 0.317 [0.214, 0.382] (5) | 0.438 [0.337, 0.504] (5) |
| mm_w0.25_c6_f0.05 | OSCA 10% filter | +0.395 [+0.214, +0.487] (4) | +0.370 [+0.287, +0.479] (5) | +0.279 [+0.169, +0.380] (5) |
| mm_w0.25_c6_f0.05 | OSCA control genes | +0.335 [+0.131, +0.468] (4) | +0.318 [+0.204, +0.460] (5) | +0.228 [+0.078, +0.364] (5) |
| mm_w0.25_c6_f0.05 | OSCA subtraction | +0.486 [+0.391, +0.599] (4) | +0.511 [+0.469, +0.596] (5) | +0.427 [+0.357, +0.503] (5) |
| mm_w0.25_c6_f0.05 | SoupX automatic | +0.469 [+0.340, +0.549] (4) | +0.508 [+0.453, +0.588] (5) | +0.424 [+0.357, +0.492] (5) |
| mm_w0.25_c6_f0.05 | SoupX marker-guided | +0.493 [+0.367, +0.618] (4) | +0.506 [+0.462, +0.588] (5) | +0.425 [+0.373, +0.503] (5) |
| mm_w0.25_c6_f0.05 | DecontX | +0.466 [+0.390, +0.613] (4) | +0.509 [+0.438, +0.596] (5) | +0.425 [+0.359, +0.492] (5) |
| mm_w0.25_c6_f0.05 | FastCAR primary | +0.086 [+0.040, +0.139] (4) | +0.115 [+0.086, +0.137] (5) | +0.076 [+0.036, +0.103] (5) |
| mm_w0.25_c6_f0.05 | FastCAR secondary | -0.004 [-0.014, +0.000] (4) | +0.010 [-0.003, +0.046] (5) | +0.003 [-0.003, +0.014] (5) |
| mm_w0.25_c6_f0.05 | FastCAR recommended | +0.200 [+0.168, +0.231] (2) | +0.207 [+0.134, +0.281] (2) | +0.177 [+0.109, +0.246] (2) |
| mm_w0.75_c6_f0.05 | *None (absolute)* | 0.054 [0.023, 0.079] (4) | 0.075 [0.023, 0.153] (4) | 0.135 [0.083, 0.189] (5) |
| mm_w0.75_c6_f0.05 | OSCA 10% filter | +0.493 [+0.425, +0.538] (4) | +0.550 [+0.460, +0.631] (4) | +0.539 [+0.476, +0.590] (5) |
| mm_w0.75_c6_f0.05 | OSCA control genes | +0.146 [+0.003, +0.199] (4) | +0.141 [-0.072, +0.217] (4) | +0.075 [-0.097, +0.189] (5) |
| mm_w0.75_c6_f0.05 | OSCA subtraction | +0.519 [+0.384, +0.714] (4) | +0.661 [+0.563, +0.808] (4) | +0.666 [+0.617, +0.790] (5) |
| mm_w0.75_c6_f0.05 | SoupX automatic | +0.270 [+0.153, +0.374] (4) | +0.514 [+0.437, +0.639] (4) | +0.654 [+0.624, +0.714] (5) |
| mm_w0.75_c6_f0.05 | SoupX marker-guided | +0.496 [+0.370, +0.678] (4) | +0.654 [+0.563, +0.777] (4) | +0.647 [+0.598, +0.771] (5) |
| mm_w0.75_c6_f0.05 | DecontX | +0.694 [+0.653, +0.735] (4) | +0.762 [+0.693, +0.852] (4) | +0.733 [+0.681, +0.813] (5) |
| mm_w0.75_c6_f0.05 | FastCAR primary | +0.036 [+0.036, +0.036] (1) | +0.036 [+0.036, +0.036] (1) | +0.092 [+0.015, +0.138] (4) |
| mm_w0.75_c6_f0.05 | FastCAR secondary | -0.001 [-0.003, +0.000] (4) | -0.000 [-0.003, +0.003] (4) | +0.000 [+0.000, +0.000] (5) |
| mm_w0.75_c6_f0.05 | FastCAR recommended | +0.072 [+0.072, +0.072] (1) | +0.138 [+0.138, +0.138] (1) | +0.191 [+0.169, +0.212] (2) |

**mm — class C — truth classes — primary** (method − None, pooled recovery; mean [min, max] (n))

| Scenario | Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|---|
| mm_w0.00_c6_f0.10 | *None (absolute)* | 0.131 [0.045, 0.172] (5) | 0.191 [0.075, 0.259] (5) | 0.216 [0.149, 0.283] (5) |
| mm_w0.00_c6_f0.10 | OSCA 10% filter | -0.108 [-0.155, -0.015] (5) | -0.151 [-0.207, -0.045] (5) | -0.171 [-0.233, -0.090] (5) |
| mm_w0.00_c6_f0.10 | OSCA control genes | -0.124 [-0.172, -0.045] (5) | -0.185 [-0.259, -0.075] (5) | -0.210 [-0.283, -0.149] (5) |
| mm_w0.00_c6_f0.10 | OSCA subtraction | -0.081 [-0.155, -0.030] (5) | -0.118 [-0.207, -0.050] (5) | -0.117 [-0.224, -0.050] (5) |
| mm_w0.00_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w0.00_c6_f0.10 | SoupX marker-guided | -0.068 [-0.121, -0.015] (5) | -0.111 [-0.207, -0.030] (5) | -0.100 [-0.172, -0.017] (5) |
| mm_w0.00_c6_f0.10 | DecontX | – | – | – |
| mm_w0.00_c6_f0.10 | FastCAR primary | -0.073 [-0.138, +0.000] (4) | -0.106 [-0.172, -0.030] (4) | -0.094 [-0.155, -0.050] (5) |
| mm_w0.00_c6_f0.10 | FastCAR secondary | -0.006 [-0.030, +0.017] (5) | -0.023 [-0.034, -0.015] (5) | -0.003 [-0.017, +0.000] (5) |
| mm_w0.00_c6_f0.10 | FastCAR recommended | -0.050 [-0.050, -0.050] (1) | -0.100 [-0.100, -0.100] (1) | -0.133 [-0.133, -0.133] (1) |
| mm_w0.25_c6_f0.10 | *None (absolute)* | 0.060 [0.030, 0.078] (4) | 0.075 [0.030, 0.105] (5) | 0.141 [0.087, 0.235] (5) |
| mm_w0.25_c6_f0.10 | OSCA 10% filter | -0.060 [-0.078, -0.030] (4) | -0.075 [-0.105, -0.030] (5) | -0.141 [-0.235, -0.087] (5) |
| mm_w0.25_c6_f0.10 | OSCA control genes | -0.060 [-0.078, -0.030] (4) | -0.075 [-0.105, -0.030] (5) | -0.141 [-0.235, -0.087] (5) |
| mm_w0.25_c6_f0.10 | OSCA subtraction | +0.211 [+0.110, +0.284] (4) | +0.344 [+0.250, +0.471] (5) | +0.365 [+0.271, +0.534] (5) |
| mm_w0.25_c6_f0.10 | SoupX automatic | +0.191 [+0.125, +0.284] (4) | +0.339 [+0.232, +0.480] (5) | +0.387 [+0.323, +0.534] (5) |
| mm_w0.25_c6_f0.10 | SoupX marker-guided | +0.245 [+0.130, +0.353] (4) | +0.389 [+0.270, +0.495] (5) | +0.422 [+0.337, +0.553] (5) |
| mm_w0.25_c6_f0.10 | DecontX | +0.097 [+0.020, +0.155] (4) | +0.293 [+0.080, +0.412] (4) | +0.346 [+0.294, +0.427] (4) |
| mm_w0.25_c6_f0.10 | FastCAR primary | +0.035 [+0.030, +0.039] (2) | +0.014 [-0.084, +0.118] (4) | -0.028 [-0.105, +0.058] (5) |
| mm_w0.25_c6_f0.10 | FastCAR secondary | +0.000 [+0.000, +0.000] (4) | +0.004 [+0.000, +0.021] (5) | +0.004 [+0.000, +0.021] (5) |
| mm_w0.25_c6_f0.10 | FastCAR recommended | +0.029 [+0.029, +0.029] (1) | +0.069 [+0.069, +0.069] (1) | -0.069 [-0.069, -0.069] (1) |
| mm_w0.75_c6_f0.10 | *None (absolute)* | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA 10% filter | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA control genes | – | – | – |
| mm_w0.75_c6_f0.10 | OSCA subtraction | – | – | – |
| mm_w0.75_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w0.75_c6_f0.10 | SoupX marker-guided | – | – | – |
| mm_w0.75_c6_f0.10 | DecontX | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR primary | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR secondary | – | – | – |
| mm_w0.75_c6_f0.10 | FastCAR recommended | – | – | – |
| mm_w1.00_c6_f0.10 | *None (absolute)* | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA 10% filter | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA control genes | – | – | – |
| mm_w1.00_c6_f0.10 | OSCA subtraction | – | – | – |
| mm_w1.00_c6_f0.10 | SoupX automatic | – | – | – |
| mm_w1.00_c6_f0.10 | SoupX marker-guided | – | – | – |
| mm_w1.00_c6_f0.10 | DecontX | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR primary | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR secondary | – | – | – |
| mm_w1.00_c6_f0.10 | FastCAR recommended | – | – | – |
| mm_w0.25_c6_f0.05 | *None (absolute)* | 0.140 [0.097, 0.188] (4) | 0.222 [0.136, 0.294] (5) | 0.338 [0.274, 0.412] (5) |
| mm_w0.25_c6_f0.05 | OSCA 10% filter | -0.140 [-0.188, -0.097] (4) | -0.222 [-0.294, -0.136] (5) | -0.338 [-0.412, -0.274] (5) |
| mm_w0.25_c6_f0.05 | OSCA control genes | -0.140 [-0.188, -0.097] (4) | -0.222 [-0.294, -0.136] (5) | -0.338 [-0.412, -0.274] (5) |
| mm_w0.25_c6_f0.05 | OSCA subtraction | +0.341 [+0.177, +0.427] (4) | +0.403 [+0.292, +0.534] (5) | +0.332 [+0.219, +0.400] (5) |
| mm_w0.25_c6_f0.05 | SoupX automatic | +0.393 [+0.323, +0.470] (4) | +0.468 [+0.379, +0.563] (5) | +0.393 [+0.343, +0.440] (5) |
| mm_w0.25_c6_f0.05 | SoupX marker-guided | +0.399 [+0.250, +0.480] (4) | +0.430 [+0.337, +0.544] (5) | +0.366 [+0.314, +0.437] (5) |
| mm_w0.25_c6_f0.05 | DecontX | +0.205 [+0.135, +0.275] (4) | +0.253 [+0.167, +0.417] (5) | +0.179 [+0.083, +0.282] (5) |
| mm_w0.25_c6_f0.05 | FastCAR primary | +0.011 [-0.083, +0.118] (4) | -0.008 [-0.116, +0.078] (5) | -0.069 [-0.104, -0.020] (5) |
| mm_w0.25_c6_f0.05 | FastCAR secondary | +0.000 [+0.000, +0.000] (4) | +0.008 [-0.010, +0.021] (5) | +0.006 [-0.010, +0.042] (5) |
| mm_w0.25_c6_f0.05 | FastCAR recommended | +0.127 [+0.117, +0.137] (2) | +0.097 [+0.049, +0.146] (2) | +0.010 [-0.020, +0.039] (2) |
| mm_w0.75_c6_f0.05 | *None (absolute)* | 0.050 [0.034, 0.071] (4) | 0.065 [0.034, 0.107] (4) | 0.094 [0.034, 0.129] (5) |
| mm_w0.75_c6_f0.05 | OSCA 10% filter | -0.048 [-0.071, -0.023] (4) | -0.062 [-0.107, -0.023] (4) | -0.087 [-0.129, -0.023] (5) |
| mm_w0.75_c6_f0.05 | OSCA control genes | -0.050 [-0.071, -0.034] (4) | -0.065 [-0.107, -0.034] (4) | -0.094 [-0.129, -0.034] (5) |
| mm_w0.75_c6_f0.05 | OSCA subtraction | +0.367 [+0.226, +0.448] (4) | +0.509 [+0.452, +0.537] (4) | +0.499 [+0.402, +0.575] (5) |
| mm_w0.75_c6_f0.05 | SoupX automatic | +0.184 [+0.080, +0.247] (4) | +0.418 [+0.287, +0.506] (4) | +0.614 [+0.529, +0.644] (5) |
| mm_w0.75_c6_f0.05 | SoupX marker-guided | +0.358 [+0.214, +0.427] (4) | +0.515 [+0.500, +0.524] (4) | +0.497 [+0.322, +0.575] (5) |
| mm_w0.75_c6_f0.05 | DecontX | +0.484 [+0.415, +0.529] (4) | +0.583 [+0.529, +0.621] (4) | +0.611 [+0.553, +0.655] (5) |
| mm_w0.75_c6_f0.05 | FastCAR primary | -0.023 [-0.023, -0.023] (1) | -0.023 [-0.023, -0.023] (1) | +0.024 [-0.023, +0.060] (4) |
| mm_w0.75_c6_f0.05 | FastCAR secondary | -0.006 [-0.012, +0.000] (4) | -0.003 [-0.012, +0.000] (4) | +0.000 [+0.000, +0.000] (5) |
| mm_w0.75_c6_f0.05 | FastCAR recommended | +0.000 [+0.000, +0.000] (1) | +0.023 [+0.023, +0.023] (1) | +0.092 [+0.080, +0.103] (2) |

### Robust version (without seed 4 x mm_w0.25_c6_f0.10)

Rows differing from primary: 54 (all in [('mm', 'mm_w0.25_c6_f0.10')]); every other row identical.


**mm — mm_w0.25_c6_f0.10 — class A — plan classes — robust**

| Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|
| *None (absolute)* | 0.067 [0.040, 0.110] (3) | 0.088 [0.040, 0.152] (4) | 0.133 [0.075, 0.228] (4) |
| OSCA 10% filter | +0.393 [+0.315, +0.438] (3) | +0.448 [+0.362, +0.520] (4) | +0.429 [+0.320, +0.502] (4) |
| OSCA control genes | +0.345 [+0.188, +0.432] (3) | +0.414 [+0.233, +0.515] (4) | +0.395 [+0.182, +0.497] (4) |
| OSCA subtraction | +0.388 [+0.318, +0.432] (3) | +0.491 [+0.455, +0.588] (4) | +0.551 [+0.500, +0.642] (4) |
| SoupX automatic | +0.436 [+0.330, +0.585] (3) | +0.626 [+0.560, +0.745] (4) | +0.698 [+0.632, +0.760] (4) |
| SoupX marker-guided | +0.371 [+0.280, +0.495] (3) | +0.536 [+0.463, +0.640] (4) | +0.597 [+0.545, +0.688] (4) |
| DecontX | +0.233 [+0.052, +0.338] (3) | +0.518 [+0.237, +0.675] (3) | +0.677 [+0.618, +0.723] (3) |
| FastCAR primary | +0.090 [+0.090, +0.090] (1) | +0.081 [+0.013, +0.182] (3) | +0.119 [+0.095, +0.155] (4) |
| FastCAR secondary | +0.001 [-0.003, +0.003] (3) | +0.002 [-0.003, +0.007] (4) | +0.013 [-0.003, +0.035] (4) |
| FastCAR recommended | – | – | – |

**mm — mm_w0.25_c6_f0.10 — class C — plan classes — robust**

| Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|
| *None (absolute)* | 0.067 [0.043, 0.093] (3) | 0.086 [0.043, 0.121] (4) | 0.120 [0.071, 0.164] (4) |
| OSCA 10% filter | -0.064 [-0.093, -0.043] (3) | -0.084 [-0.121, -0.043] (4) | -0.118 [-0.164, -0.064] (4) |
| OSCA control genes | -0.067 [-0.093, -0.043] (3) | -0.086 [-0.121, -0.043] (4) | -0.120 [-0.164, -0.071] (4) |
| OSCA subtraction | +0.221 [+0.150, +0.286] (3) | +0.338 [+0.271, +0.436] (4) | +0.386 [+0.329, +0.529] (4) |
| SoupX automatic | +0.155 [+0.129, +0.207] (3) | +0.316 [+0.293, +0.350] (4) | +0.412 [+0.329, +0.550] (4) |
| SoupX marker-guided | +0.233 [+0.157, +0.357] (3) | +0.386 [+0.307, +0.493] (4) | +0.445 [+0.357, +0.550] (4) |
| DecontX | +0.090 [+0.007, +0.171] (3) | +0.281 [+0.093, +0.393] (3) | +0.412 [+0.379, +0.464] (3) |
| FastCAR primary | +0.014 [+0.014, +0.014] (1) | -0.024 [-0.079, +0.021] (3) | -0.027 [-0.071, +0.064] (4) |
| FastCAR secondary | +0.000 [+0.000, +0.000] (3) | +0.004 [+0.000, +0.014] (4) | +0.009 [+0.000, +0.014] (4) |
| FastCAR recommended | – | – | – |

**mm — mm_w0.25_c6_f0.10 — class A — truth classes — robust**

| Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|
| *None (absolute)* | 0.067 [0.037, 0.110] (3) | 0.085 [0.037, 0.139] (4) | 0.130 [0.072, 0.214] (4) |
| OSCA 10% filter | +0.410 [+0.327, +0.455] (3) | +0.469 [+0.386, +0.535] (4) | +0.448 [+0.340, +0.516] (4) |
| OSCA control genes | +0.364 [+0.209, +0.449] (3) | +0.438 [+0.265, +0.529] (4) | +0.415 [+0.212, +0.511] (4) |
| OSCA subtraction | +0.387 [+0.314, +0.432] (3) | +0.495 [+0.448, +0.599] (4) | +0.552 [+0.503, +0.652] (4) |
| SoupX automatic | +0.433 [+0.337, +0.579] (3) | +0.634 [+0.568, +0.743] (4) | +0.703 [+0.646, +0.754] (4) |
| SoupX marker-guided | +0.369 [+0.265, +0.500] (3) | +0.542 [+0.465, +0.652] (4) | +0.599 [+0.549, +0.698] (4) |
| DecontX | +0.235 [+0.052, +0.337] (3) | +0.525 [+0.232, +0.687] (3) | +0.682 [+0.630, +0.730] (3) |
| FastCAR primary | +0.079 [+0.079, +0.079] (1) | +0.078 [+0.011, +0.172] (3) | +0.118 [+0.101, +0.142] (4) |
| FastCAR secondary | +0.001 [-0.003, +0.003] (3) | +0.002 [-0.003, +0.008] (4) | +0.013 [-0.005, +0.038] (4) |
| FastCAR recommended | – | – | – |

**mm — mm_w0.25_c6_f0.10 — class C — truth classes — robust**

| Method | FDP 0.01 | FDP 0.05 | FDP 0.10 |
|---|---|---|---|
| *None (absolute)* | 0.060 [0.030, 0.078] (3) | 0.079 [0.030, 0.105] (4) | 0.118 [0.087, 0.156] (4) |
| OSCA 10% filter | -0.060 [-0.078, -0.030] (3) | -0.079 [-0.105, -0.030] (4) | -0.118 [-0.156, -0.087] (4) |
| OSCA control genes | -0.060 [-0.078, -0.030] (3) | -0.079 [-0.105, -0.030] (4) | -0.118 [-0.156, -0.087] (4) |
| OSCA subtraction | +0.186 [+0.110, +0.282] (3) | +0.313 [+0.250, +0.447] (4) | +0.368 [+0.271, +0.534] (4) |
| SoupX automatic | +0.160 [+0.125, +0.220] (3) | +0.303 [+0.232, +0.370] (4) | +0.393 [+0.323, +0.534] (4) |
| SoupX marker-guided | +0.208 [+0.130, +0.350] (3) | +0.364 [+0.270, +0.495] (4) | +0.430 [+0.337, +0.553] (4) |
| DecontX | +0.086 [+0.020, +0.155] (3) | +0.254 [+0.080, +0.379] (3) | +0.364 [+0.320, +0.427] (3) |
| FastCAR primary | +0.030 [+0.030, +0.030] (1) | -0.021 [-0.084, +0.040] (3) | -0.035 [-0.105, +0.058] (4) |
| FastCAR secondary | +0.000 [+0.000, +0.000] (3) | +0.005 [+0.000, +0.021] (4) | +0.005 [+0.000, +0.021] (4) |
| FastCAR recommended | – | – | – |

### Absolute pooled recovery where None has no pooled value (from pooled.csv; not paired)

**phase4 — c6_f0.20 — plan classes** (absolute pooled recovery over the seeds that attain, mean [min, max] (n); last column: seeds attaining of seeds with a result)

| Method | A 0.01 | A 0.05 | A 0.10 | C 0.01 | C 0.05 | C 0.10 | seeds attaining (0.01 / 0.05 / 0.10) |
|---|---|---|---|---|---|---|---|
| DecontX | 0.677 [0.537, 0.800] (5) | 0.827 [0.770, 0.858] (5) | 0.853 [0.820, 0.892] (5) | 0.374 [0.250, 0.457] (5) | 0.509 [0.471, 0.536] (5) | 0.540 [0.514, 0.579] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| None | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| OSCA control genes | 0.056 [0.050, 0.068] (4) | 0.056 [0.050, 0.068] (4) | 0.057 [0.050, 0.072] (4) | 0.000 [0.000, 0.000] (4) | 0.000 [0.000, 0.000] (4) | 0.000 [0.000, 0.000] (4) | 1345 of 5 / 1345 of 5 / 1345 of 5 |
| OSCA 10% filter | 0.089 [0.068, 0.105] (4) | 0.089 [0.068, 0.105] (4) | 0.094 [0.070, 0.115] (4) | 0.000 [0.000, 0.000] (4) | 0.000 [0.000, 0.000] (4) | 0.000 [0.000, 0.000] (4) | 1345 of 5 / 1345 of 5 / 1345 of 5 |
| OSCA subtraction | 0.718 [0.625, 0.800] (5) | 0.818 [0.782, 0.858] (5) | 0.844 [0.807, 0.870] (5) | 0.437 [0.314, 0.529] (5) | 0.520 [0.421, 0.564] (5) | 0.554 [0.486, 0.593] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| SoupX automatic | 0.688 [0.588, 0.775] (5) | 0.809 [0.777, 0.833] (5) | 0.843 [0.805, 0.865] (5) | 0.491 [0.379, 0.571] (5) | 0.631 [0.607, 0.664] (5) | 0.693 [0.636, 0.729] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| SoupX marker-guided | 0.617 [0.480, 0.720] (5) | 0.782 [0.745, 0.812] (5) | 0.820 [0.767, 0.853] (5) | 0.344 [0.229, 0.407] (5) | 0.467 [0.414, 0.543] (5) | 0.523 [0.486, 0.571] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |

**fastcar — c6_f0.20 — plan classes** (absolute pooled recovery over the seeds that attain, mean [min, max] (n); last column: seeds attaining of seeds with a result)

| Method | A 0.01 | A 0.05 | A 0.10 | C 0.01 | C 0.05 | C 0.10 | seeds attaining (0.01 / 0.05 / 0.10) |
|---|---|---|---|---|---|---|---|
| FastCAR primary | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| FastCAR secondary | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| None | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |

**datacl — c6_f0.20 — plan classes** (absolute pooled recovery over the seeds that attain, mean [min, max] (n); last column: seeds attaining of seeds with a result)

| Method | A 0.01 | A 0.05 | A 0.10 | C 0.01 | C 0.05 | C 0.10 | seeds attaining (0.01 / 0.05 / 0.10) |
|---|---|---|---|---|---|---|---|
| DecontX | 0.636 [0.565, 0.675] (5) | 0.795 [0.750, 0.833] (5) | 0.837 [0.800, 0.875] (5) | 0.360 [0.343, 0.386] (5) | 0.484 [0.464, 0.507] (5) | 0.521 [0.479, 0.550] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| None | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| SoupX automatic | 0.684 [0.575, 0.752] (5) | 0.803 [0.782, 0.840] (5) | 0.837 [0.815, 0.863] (5) | 0.537 [0.450, 0.621] (5) | 0.671 [0.621, 0.729] (5) | 0.706 [0.657, 0.757] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| SoupX marker-guided | 0.647 [0.570, 0.720] (5) | 0.794 [0.762, 0.833] (5) | 0.828 [0.800, 0.860] (5) | 0.361 [0.314, 0.429] (5) | 0.489 [0.393, 0.557] (5) | 0.521 [0.443, 0.564] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |

**fastcar — c6_f0.10 — plan classes** (absolute pooled recovery over the seeds that attain, mean [min, max] (n); last column: seeds attaining of seeds with a result)

| Method | A 0.01 | A 0.05 | A 0.10 | C 0.01 | C 0.05 | C 0.10 | seeds attaining (0.01 / 0.05 / 0.10) |
|---|---|---|---|---|---|---|---|
| FastCAR primary | 0.028 [0.028, 0.028] (1) | 0.028 [0.028, 0.028] (1) | 0.110 [0.100, 0.120] (2) | 0.014 [0.014, 0.014] (1) | 0.014 [0.014, 0.014] (1) | 0.039 [0.036, 0.043] (2) | 2 of 5 / 2 of 5 / 25 of 5 |
| FastCAR recommended | 0.098 [0.098, 0.098] (1) | 0.128 [0.128, 0.128] (1) | 0.168 [0.168, 0.168] (1) | 0.043 [0.043, 0.043] (1) | 0.086 [0.086, 0.086] (1) | 0.129 [0.129, 0.129] (1) | 4 of 1 / 4 of 1 / 4 of 1 |
| FastCAR secondary | 0.015 [0.013, 0.018] (2) | 0.015 [0.013, 0.018] (2) | 0.026 [0.018, 0.035] (2) | 0.036 [0.021, 0.050] (2) | 0.036 [0.021, 0.050] (2) | 0.043 [0.036, 0.050] (2) | 13 of 5 / 13 of 5 / 13 of 5 |
| None | 0.015 [0.013, 0.018] (2) | 0.015 [0.013, 0.018] (2) | 0.025 [0.018, 0.033] (2) | 0.036 [0.021, 0.050] (2) | 0.036 [0.021, 0.050] (2) | 0.043 [0.036, 0.050] (2) | 13 of 5 / 13 of 5 / 13 of 5 |

**mm — mm_w0.00_c6_f0.10 — plan classes** (absolute pooled recovery over the seeds that attain, mean [min, max] (n); last column: seeds attaining of seeds with a result)

| Method | A 0.01 | A 0.05 | A 0.10 | C 0.01 | C 0.05 | C 0.10 | seeds attaining (0.01 / 0.05 / 0.10) |
|---|---|---|---|---|---|---|---|
| DecontX | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| FastCAR primary | 0.139 [0.113, 0.175] (4) | 0.188 [0.155, 0.223] (4) | 0.248 [0.180, 0.310] (5) | 0.054 [0.036, 0.086] (4) | 0.073 [0.043, 0.121] (4) | 0.097 [0.079, 0.150] (5) | 1245 of 5 / 1245 of 5 / 12345 of 5 |
| FastCAR recommended | 0.130 [0.130, 0.130] (1) | 0.172 [0.172, 0.172] (1) | 0.185 [0.185, 0.185] (1) | 0.050 [0.050, 0.050] (1) | 0.093 [0.093, 0.093] (1) | 0.100 [0.100, 0.100] (1) | 4 of 1 / 4 of 1 / 4 of 1 |
| FastCAR secondary | 0.125 [0.060, 0.175] (5) | 0.156 [0.105, 0.205] (5) | 0.190 [0.120, 0.242] (5) | 0.111 [0.043, 0.164] (5) | 0.144 [0.086, 0.200] (5) | 0.173 [0.121, 0.214] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| None | 0.126 [0.060, 0.170] (5) | 0.158 [0.107, 0.200] (5) | 0.194 [0.122, 0.242] (5) | 0.116 [0.057, 0.171] (5) | 0.156 [0.093, 0.207] (5) | 0.179 [0.136, 0.221] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| OSCA control genes | 0.615 [0.580, 0.637] (5) | 0.702 [0.675, 0.720] (5) | 0.762 [0.740, 0.795] (5) | 0.057 [0.043, 0.079] (5) | 0.076 [0.050, 0.107] (5) | 0.084 [0.050, 0.121] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| OSCA 10% filter | 0.612 [0.562, 0.635] (5) | 0.695 [0.660, 0.748] (5) | 0.763 [0.720, 0.823] (5) | 0.124 [0.100, 0.164] (5) | 0.166 [0.121, 0.229] (5) | 0.190 [0.136, 0.264] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| OSCA subtraction | 0.111 [0.090, 0.135] (5) | 0.133 [0.098, 0.177] (5) | 0.157 [0.122, 0.190] (5) | 0.059 [0.021, 0.086] (5) | 0.084 [0.050, 0.129] (5) | 0.103 [0.057, 0.129] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| SoupX automatic | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| SoupX marker-guided | 0.120 [0.090, 0.138] (5) | 0.140 [0.115, 0.163] (5) | 0.190 [0.175, 0.203] (5) | 0.073 [0.050, 0.100] (5) | 0.091 [0.050, 0.114] (5) | 0.139 [0.093, 0.171] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |

**mm — mm_w0.75_c6_f0.10 — plan classes** (absolute pooled recovery over the seeds that attain, mean [min, max] (n); last column: seeds attaining of seeds with a result)

| Method | A 0.01 | A 0.05 | A 0.10 | C 0.01 | C 0.05 | C 0.10 | seeds attaining (0.01 / 0.05 / 0.10) |
|---|---|---|---|---|---|---|---|
| DecontX | 0.660 [0.613, 0.708] (5) | 0.809 [0.770, 0.843] (5) | 0.856 [0.812, 0.890] (5) | 0.337 [0.293, 0.386] (5) | 0.447 [0.386, 0.493] (5) | 0.494 [0.407, 0.557] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| FastCAR primary | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| FastCAR recommended | – | – | – | – | – | – | none of 1 / none of 1 / none of 1 |
| FastCAR secondary | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| None | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| OSCA control genes | 0.081 [0.062, 0.110] (5) | 0.081 [0.062, 0.110] (5) | 0.086 [0.062, 0.120] (5) | 0.000 [0.000, 0.000] (5) | 0.000 [0.000, 0.000] (5) | 0.000 [0.000, 0.000] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| OSCA 10% filter | 0.463 [0.432, 0.532] (5) | 0.536 [0.490, 0.598] (5) | 0.566 [0.515, 0.630] (5) | 0.001 [0.000, 0.007] (5) | 0.001 [0.000, 0.007] (5) | 0.001 [0.000, 0.007] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| OSCA subtraction | 0.470 [0.287, 0.573] (5) | 0.664 [0.540, 0.762] (5) | 0.747 [0.675, 0.833] (5) | 0.281 [0.207, 0.321] (5) | 0.409 [0.350, 0.450] (5) | 0.474 [0.436, 0.521] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| SoupX automatic | – | – | 0.102 [0.102, 0.102] (1) | – | – | 0.036 [0.036, 0.036] (1) | none of 5 / none of 5 / 1 of 5 |
| SoupX marker-guided | 0.392 [0.302, 0.522] (5) | 0.645 [0.535, 0.718] (5) | 0.720 [0.655, 0.805] (5) | 0.240 [0.186, 0.329] (5) | 0.413 [0.379, 0.443] (5) | 0.474 [0.450, 0.500] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |

**mm — mm_w1.00_c6_f0.10 — plan classes** (absolute pooled recovery over the seeds that attain, mean [min, max] (n); last column: seeds attaining of seeds with a result)

| Method | A 0.01 | A 0.05 | A 0.10 | C 0.01 | C 0.05 | C 0.10 | seeds attaining (0.01 / 0.05 / 0.10) |
|---|---|---|---|---|---|---|---|
| DecontX | 0.334 [0.295, 0.372] (2) | 0.590 [0.580, 0.600] (2) | 0.730 [0.725, 0.735] (2) | 0.150 [0.114, 0.186] (2) | 0.268 [0.250, 0.286] (2) | 0.343 [0.321, 0.364] (2) | 35 of 5 / 35 of 5 / 35 of 5 |
| FastCAR primary | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| FastCAR recommended | – | – | – | – | – | – | none of 1 / none of 1 / none of 1 |
| FastCAR secondary | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| None | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| OSCA control genes | 0.035 [0.028, 0.048] (5) | 0.035 [0.028, 0.048] (5) | 0.036 [0.028, 0.048] (5) | 0.000 [0.000, 0.000] (5) | 0.000 [0.000, 0.000] (5) | 0.000 [0.000, 0.000] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| OSCA 10% filter | 0.306 [0.233, 0.370] (5) | 0.422 [0.292, 0.475] (5) | 0.579 [0.542, 0.627] (5) | 0.060 [0.043, 0.079] (5) | 0.079 [0.057, 0.107] (5) | 0.094 [0.064, 0.136] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| OSCA subtraction | 0.293 [0.193, 0.450] (4) | 0.381 [0.250, 0.522] (5) | 0.524 [0.453, 0.620] (5) | 0.171 [0.157, 0.186] (4) | 0.246 [0.179, 0.300] (5) | 0.344 [0.307, 0.371] (5) | 1345 of 5 / 12345 of 5 / 12345 of 5 |
| SoupX automatic | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |

**mm — mm_w0.75_c6_f0.10 — truth classes** (absolute pooled recovery over the seeds that attain, mean [min, max] (n); last column: seeds attaining of seeds with a result)

| Method | A 0.01 | A 0.05 | A 0.10 | C 0.01 | C 0.05 | C 0.10 | seeds attaining (0.01 / 0.05 / 0.10) |
|---|---|---|---|---|---|---|---|
| DecontX | 0.661 [0.610, 0.712] (5) | 0.812 [0.770, 0.849] (5) | 0.858 [0.814, 0.887] (5) | 0.405 [0.353, 0.464] (5) | 0.555 [0.518, 0.575] (5) | 0.613 [0.573, 0.667] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| FastCAR primary | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| FastCAR recommended | – | – | – | – | – | – | none of 1 / none of 1 / none of 1 |
| FastCAR secondary | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| None | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| OSCA control genes | 0.083 [0.064, 0.113] (5) | 0.083 [0.064, 0.113] (5) | 0.089 [0.064, 0.123] (5) | 0.000 [0.000, 0.000] (5) | 0.000 [0.000, 0.000] (5) | 0.000 [0.000, 0.000] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| OSCA 10% filter | 0.466 [0.434, 0.536] (5) | 0.540 [0.492, 0.600] (5) | 0.570 [0.518, 0.633] (5) | 0.002 [0.000, 0.011] (5) | 0.002 [0.000, 0.011] (5) | 0.002 [0.000, 0.011] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| OSCA subtraction | 0.471 [0.286, 0.577] (5) | 0.667 [0.545, 0.766] (5) | 0.749 [0.680, 0.836] (5) | 0.308 [0.235, 0.341] (5) | 0.464 [0.391, 0.529] (5) | 0.537 [0.471, 0.598] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| SoupX automatic | – | – | 0.102 [0.102, 0.102] (1) | – | – | 0.060 [0.060, 0.060] (1) | none of 5 / none of 5 / 1 of 5 |
| SoupX marker-guided | 0.393 [0.304, 0.521] (5) | 0.649 [0.542, 0.719] (5) | 0.722 [0.662, 0.810] (5) | 0.261 [0.212, 0.310] (5) | 0.459 [0.414, 0.529] (5) | 0.540 [0.460, 0.598] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |

**mm — mm_w1.00_c6_f0.10 — truth classes** (absolute pooled recovery over the seeds that attain, mean [min, max] (n); last column: seeds attaining of seeds with a result)

| Method | A 0.01 | A 0.05 | A 0.10 | C 0.01 | C 0.05 | C 0.10 | seeds attaining (0.01 / 0.05 / 0.10) |
|---|---|---|---|---|---|---|---|
| DecontX | 0.306 [0.266, 0.346] (2) | 0.542 [0.532, 0.552] (2) | 0.676 [0.671, 0.682] (2) | 0.186 [0.100, 0.273] (2) | 0.354 [0.314, 0.394] (2) | 0.470 [0.455, 0.486] (2) | 35 of 5 / 35 of 5 / 35 of 5 |
| FastCAR primary | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| FastCAR recommended | – | – | – | – | – | – | none of 1 / none of 1 / none of 1 |
| FastCAR secondary | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| None | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |
| OSCA control genes | 0.034 [0.026, 0.045] (5) | 0.034 [0.026, 0.045] (5) | 0.034 [0.026, 0.045] (5) | 0.000 [0.000, 0.000] (5) | 0.000 [0.000, 0.000] (5) | 0.000 [0.000, 0.000] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| OSCA 10% filter | 0.273 [0.202, 0.334] (5) | 0.379 [0.259, 0.436] (5) | 0.521 [0.489, 0.565] (5) | 0.113 [0.092, 0.145] (5) | 0.153 [0.123, 0.188] (5) | 0.186 [0.138, 0.250] (5) | 12345 of 5 / 12345 of 5 / 12345 of 5 |
| OSCA subtraction | 0.289 [0.204, 0.424] (4) | 0.374 [0.244, 0.492] (5) | 0.508 [0.466, 0.578] (5) | 0.164 [0.086, 0.261] (4) | 0.247 [0.197, 0.333] (5) | 0.371 [0.297, 0.462] (5) | 1345 of 5 / 12345 of 5 / 12345 of 5 |
| SoupX automatic | – | – | – | – | – | – | none of 5 / none of 5 / none of 5 |

## 8. Tool-failure counts

*Sources: results/04_methods/seed<k>/failures.csv; results/04b_de/<set>/seed<k>/failures.csv (mm_truth = mm_anchor, same fits); results/04b_null/<scenario>/failures.csv; results/04b_de/completeness.txt (8.2, failures = expected); decision log step 3 / 4 / 6 / 7 summaries.* A failed method x scenario x seed has no score; "failed samples" counts the sample units that failed inside those cells.

| Set | Method | Failed scenario x seed cells | Scenarios (seeds) | Failed samples (unit count) | Reason(s) |
|---|---|---|---|---|---|
| phase4 (Phase 4 grid, 7 methods) | osca_filter | 3 | c1_f0.10 (1,2,5) | 3 | undefined OSCA profile (no UMIs in <= 100) |
| phase4 (Phase 4 grid, 7 methods) | osca_control | 3 | c1_f0.10 (1,2,5) | 3 | undefined OSCA profile (no UMIs in <= 100) |
| phase4 (Phase 4 grid, 7 methods) | osca_subtract | 3 | c1_f0.10 (1,2,5) | 3 | undefined OSCA profile (no UMIs in <= 100) |
| phase4 (Phase 4 grid, 7 methods) | soupx_auto | 3 | c1_f0.10 (1,2,5) | 3 | undefined soup profile (no UMIs in 0 < UMIs < 100) |
| phase4 (Phase 4 grid, 7 methods) | soupx_hb | 3 | c1_f0.10 (1,2,5) | 3 | undefined soup profile (no UMIs in 0 < UMIs < 100) |
| fastcar (grid) | fastcar_recommended | 27 | c1_f0.02 (1,2,3,4,5); c1_f0.05 (1,2,3,4,5); c1_f0.10 (1,2,3,4,5); c6_f0.05 (1,2,5); c6_f0.10 (1,2,3,5); c6_f0.20 (1,2,3,4,5) | 76 | range too small |
| fastcar (grid) | fastcar_secondary | 3 | c1_f0.10 (1,2,5) | 3 | range too small |
| datacl (grid) | soupx_auto | 3 | c1_f0.10 (1,2,5) | 3 | undefined soup profile (no UMIs in 0 < UMIs < 100) |
| datacl (grid) | soupx_hb | 3 | c1_f0.10 (1,2,5) | 3 | undefined soup profile (no UMIs in 0 < UMIs < 100) |
| eq (planted) | fastcar_recommended | 5 | eq_c6_f0.05 (1,2,3,4,5) | 5 | range too small |
| mm (anchor = truth fits) | fastcar_recommended | 29 | c6_f0.05 (1,2,5); c6_f0.10 (1,2,3,5); mm_w0.00_c6_f0.10 (1,2,3,5); mm_w0.25_c6_f0.10 (1,2,3,5); mm_w0.75_c6_f0.10 (1,2,3,5); mm_w1.00_c6_f0.10 (1,2,3,5); mm_w0.25_c6_f0.05 (1,2,5); mm_w0.75_c6_f0.05 (1,2,5) | 39 | range too small |
| mm (anchor = truth fits) | soupx_hb | 5 | mm_w1.00_c6_f0.10 (1,2,3,4,5) | 7 | Extremely high contamination estimated (0.54-0.63); forceAccept not set |
| null_f0 | – | 0 | – | – | – |
| eq_null | fastcar_recommended | 1 | eq_null_c6_f0.05 (–) | 1 | range too small |
| eqcp_null (control) | fastcar_recommended | 1 | eqcp_null_c6_f0.05 (–) | 1 | range too small |

Unit-level context (decision log, steps 3-7): FastCAR primary completed all 251 grid units (0 failures); secondary failed 3 units (sample 28, c1_f0.10, seeds 1, 2, 5) and corrected 0 genes in 46; recommended failed 76 units (all group B at f > 0; fallback cutoff 10) and where it ran its cutoff was often the grid maximum 500. Data clusters: failures identical to Phase 4 unit by unit. Equal contamination: no failure in the 7 methods; FastCAR recommended fails on sample 28 in every eq unit. Composition mismatch: SoupX marker-guided fails on every pool 24 unit at w_cell = 1 ("Extremely high contamination estimated (0.54-0.63)"), so no mm_w1.00_c6_f0.10 result in any seed. No memory-cap failure anywhere.

## 9. Phase 4 design-text clarification: base vs planted libraries

*Sources: decision log, 2026-10-14 "Phase 4b step 5: three points settled before R1" (item 2); docs/phase4_design.md section 6 (dated note); docs/phase4b_design.md section B (implementation note).*

**Phase 4 design clarification** (docs/phase4_design.md section 6, dated
note, no rule change): the design text says contamination "is sized to the
library after planting", but the implementation sizes k_j from the base
(unplanted) median library (sh$med_L), in the plans and in the realised-f
checks. The measured effect of planting on the realised median f is at
most +0.00013 (Phase 4 Poisson spread at c6_f0.05 +/- 0.00023). No Phase 4
result changes; the report notes it in section 9.9.

Supporting measurement (same entry, item 2):

**2. Equal contamination k_j from base libraries:** confirmed.
`eq_added` uses shared.rds med_L (median library of the sample's clean
base cells) and t_j, because the draw is one per sample and independent of
seed. Planting effect measured read-only (planted vs
base clean libraries, 5 seeds x 11 samples, mu = 0.05 / 0.95 x med_L): the
realised median f in the planted versions is at most +0.00013 above 0.05
(range +0.000004 to +0.00013; groups A and B alike). Phase 4's own
realised-minus-target at c6_f0.05 (28 group B rows, base L) is -0.00023 to
+0.00018. Step 6 checks: realised median added fraction of clean cells per
sample and seed (groups A and B) and in the null version against 0.05 +/-
0.002; outside it stops. The generator records it in each eq scenario file
(`f_median_clean_realised_own_L`, on that version's own libraries). Design
note added to docs/phase4b_design.md section B (dated, rules unchanged).
