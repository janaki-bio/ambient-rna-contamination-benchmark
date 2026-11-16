# Phase 4b design: stress tests of the Phase 4 benchmark

**AGREED 2026-10-11 (frozen).** *Written 2026-10-11 to the author's final
specification (it supersedes earlier Phase 4b / Phase 5 instructions where
they conflict; Phase 5 and Phase 6 are deferred); freeze-review edits
applied the same day (F1 with OR; M1 split into M1a / M1b; holds / fails /
inconclusive verdicts; judged vs descriptive statements; matched-error
refit estimate; `save_atomic()`). Replaces `docs/phase4b5_design.md`
(renamed). Changes after the freeze only by a dated `docs/decision_log.md` entry
with the reason. Evidence: checks 04s-04v (`analysis/checks/`, outputs in
`results/checks/`) and `docs/decision_log.md` (2026-10-10 to 2026-10-11).*

## 0. Scope and shared rules

- **What 4b is.** Internal stress tests of the Phase 4 benchmark, on the
  same simulator and base data (EmbryoAtlasData E8.0-E8.5, 11 samples);
  not external validation. It adds one tool (A, FastCAR), two
  contamination designs (B, equal contamination; C, composition
  mismatch), one change to the tools' inputs (D, data-derived clusters)
  and one exploratory analysis (E, matched-error recovery).
- **Unchanged from Phase 4** (`docs/phase4_design.md`): the DE test
  (`de_pseudobulk()`, `~ stage + batch + group`, edgeR `legacy = FALSE`,
  FDR 0.05), the seed plans (seeds 1-5), the planted genes and classes,
  gene filtering and denominators, the scoring (`04_methods_de.R`), the
  failure rule, and the Phase 4 results, verdicts and report (not
  re-opened; 4b adds a report addendum).
- **Primary grid** = the Phase 4 grid: 8 scenarios (f0, c1_f0.02 /
  0.05 / 0.10, c6_f0.02 / 0.05 / 0.10 / 0.20) x 5 seeds; 251 sample x
  scenario method units (group A at f > 0 reuses its f0 result).
- **RNG layers** (`rng_seed(seed, layer, sample)`): existing 0
  (planting), 1-8 (Phase 4 scenarios), 60-62 (method seeds), 70
  (one-per-pool pick), 99 (plan). New: 63 (data-derived clustering, D);
  9 (equal-contamination draw, B; seed slot 0, i.e. one draw per sample
  independent of seed, split and group); 10-15 (mismatch cell
  composition, C, one per mismatch scenario). FastCAR draws no random
  numbers.
- **Image:** `ambient-r:0.4` (0.3 + qlcMatrix 0.9.9 + FastCAR; Phase 4
  method outputs identical to 0.3, `docs/decision_log.md`, 2026-10-10).

## A. FastCAR

**Pin.**

| Item | Value |
|---|---|
| Repository | `https://git.web.rug.nl/P278949/FastCAR` (the author's; its README installs from it) |
| Commit | `42b2d340c53e5bf9fb1a4e1a9a4c4905199ad432` (2021-11-01) |
| Version | 0.1.0 (DESCRIPTION; unchanged since 2020-03-26) |
| Image | `ambient-r:0.4`; the build checks the SHA, FastCAR 0.1.0 and qlcMatrix 0.9.9 |
| GitHub copy (not used) | `LungCellAtlas/FastCAR` @ `37444a2` (2020-06-08), also 0.1.0: R code identical to RUG `f4b6748`; lacks `a620b4e` (fix of the Biobase `rowMax` clash, `qlcMatrix::rowMax`) |
| Version discrepancy | The README changelog lists "v0.2" (corrected-matrix writer, per-cell readout, input checks; written 2020-04-27) but the package reports 0.1.0. At `42b2d34` the writer is still commented out (lines 175-189), the per-cell readout `describe.correction.effect()` errors (it calls `determine.background.to.remove()` with four arguments; the function takes three), and the only input check is `remove.background()`'s dgCMatrix check (lines 29-33). |

**How FastCAR is applied.** Per sample, the README procedure; no clusters
(so no atlas-label best case). Full matrix = all colData cells + all
non-cell barcodes with > 0 UMIs (the raw-matrix equivalent).
`determine.background.to.remove(full, cutoff, cc)` returns, per gene, the
maximum count in any droplet with total < cutoff, set to 0 where the gene
occurs in a share < cc of the empty droplets;
`remove.background(cells, profile)` subtracts that maximum from every
cell's non-zero count, clipped at 0. DE and scoring as every other method;
FastCAR has no rho, so it is not in the rho-gap table.

- **FastCAR's inputs are never modified.** A memory-saving attempt that
  passed only the barcodes below the cutoff changed the output (1 -> 14,637
  genes corrected on one sample): FastCAR counts empty droplets as
  `table((colSums < cutoff) & (colSums > 0))[2]` (line 59), which is the
  TRUE count only if a FALSE level exists; without one it is NA and the
  contamination-chance filter (line 67) never applies (`docs/decision_log.md`,
  2026-10-10/11). Only the wrapper's own copies are freed.
- **Each variant runs in its own R process** per sample x scenario.

**Grid variants** (full primary grid + every 4b scenario):

| # | Variant | Empty-droplet cutoff | contaminationChanceCutoff |
|---|---|---|---|
| 1 | **PRIMARY** | fixed 150 | 0.005 |
| 2 | SECONDARY | fixed 100 | 0.05 |
| 3 | RECOMMENDED (experimental) | `recommend.empty.cutoff()` on `describe.ambient.RNA.sequence(full, 10, 500, 10, 0.005)` | 0.005 |

Quoted verbatim from `README.md` at `42b2d34`:

> 80: `100 works fine but we tested this method in only one tissue. For other tissues these settings may need to be changed.`
>
> 89: `There is an experimental function that gives a recommendation based on the ambient profiling results.`
> 90: `This selects the first instance of the maximum number of genes being corrected for.`
> 91: `I have no idea yet if this is actually a good idea.`
>
> 98-101:
> ```
> emptyDropletCutoff        = 150
> contaminationChanceCutoff = 0.005
> ```

- **Primary 150 / 0.005:** the README code block at `42b2d34`, the
  author's last explicit settings (changed from 100 / 0.05 in that same
  commit). It is consistent with the README's rationale for the
  contamination-chance cutoff (lines 84-87, "In a cluster of a thousand
  cells divided into two groups there would be 2-3 cells per group with
  ambient RNA contamination of any given gene"): 0.005 x 1,000 cells = 5
  cells = 2-3 per group.
- **Secondary 100 / 0.05:** the README prose (line 80, "100 works fine")
  with the earlier 0.05.
- **Recommended:** the README's experimental function (lines 89-91), as
  Nie et al. use it. The describe grid stops at 500 UMIs, so the
  recommendation cannot exceed 500 (pool 24's native empty peak starts at
  256-293 UMIs); how often it equals 500 is reported. README line 105
  calls `determine` with four arguments, which errors at `42b2d34`; the
  three-argument form (line 52) is used.

**Oracle-informed (peak-window) cutoff: NOT in the grid.** FastCAR
subtracts each gene's maximum among the empty droplets below the cutoff,
and the README warns that a higher cutoff raises that maximum and risks
over-correction (lines 81-82: "Increasing this number also increases the
highest possible value of expression of a given gene. As the correction
will remove this value from every cell it is adviced not to set this too
high and thereby overcorrect the expression in lowly expressing cells").
The peak window (cutoffs 1,702-4,040 UMIs in the 0.005 re-timing runs)
corrected 7,522-9,419 genes at 0.005 against 187-491 for the other
variants on the same units (check 04u), so it is not a
best case. It is kept only as a **cutoff sensitivity demonstration (not a
best case)**: seed 1, f0 + c6_f0.02 / 0.05 / 0.10 / 0.20, at 0.005
(window as in the SoupX peak-window set: f0 / group A native [lo, hi];
group B at f > 0 [lo + round(k lo), hi + round(k hi)]; FastCAR gets
`full[, total >= lo]` and cutoff hi + 1), plus the existing 04u 0.05
oracle results. Excluded from every statement and summary table.

**Outcome labels** (follow FastCAR's code):
- Any value returned by `recommend.empty.cutoff()` is the
  recommendation, including the fallback 10 (lines 248-250: if the
  profile's gene column is all 0, `match()` returns the first row; if it
  contains NA, the first NA row); recorded, fallbacks flagged.
- **Completed.**
- **Completed, 0 genes corrected**: `determine` returns no gene; the
  sample passes uncorrected, flagged. Not a failure. (04v: f0 samples 28
  and 35 give 0 genes at every cutoff 10-500 at 0.05.)
- **Range too small** (tool failure, same rule as SoupX): < 10,000
  barcodes or < 100,000 UMIs with 0 < total < cutoff.
- **Recommendation unavailable** (tool failure) only if describe /
  recommend errors or returns NA.
- **Tool failure (memory cap 10 GiB)** if a run exceeds the cap (the cap is
  never raised).
- Called cells with total < cutoff are counted and reported (not a
  failure).

**Recorded per run:** repo URL, SHA, version, variant, cutoff, cc,
fallback flag, describe profile (recommended), barcodes / UMIs / called
cells below the cutoff, genes corrected, counts removed, time per part,
peak memory.

**Statements** (on PRIMARY, judged at c = 6; rule in section F):
- **F1:** FastCAR's class B excess (without Hb) is <= 10% of None's OR
  <= 5 genes, at every f > 0 (the S2 analogue, as in Phase 4).
- **F2:** class C recovery vs SoupX automatic and vs None at f 0.10 and
  0.20 (ordering reported, descriptive).
- **F3:** sign of the class C fold-change bias at each f (descriptive).

Secondary and recommended are reported alongside, labelled, not judged.

## B. Equal contamination (c = 6, f = 0.05)

**Purpose.** Does a correction create calls when both groups carry the
same kind and amount of extra ambient RNA (no dirtier group)?

**Rule.** Every sample j gets extra soup by the existing rule: q_j = 0.5
s_j + 0.5 e (own peak-window soup + pooled erythroid), k_j =
k_for(0.05, 6, median L_j, t_j). Empty droplets gain round(k_j n); cells
gain Poisson(k_j c t_j) counts from q_j. **One contamination draw per
sample** (RNG `rng_seed(0, 9, sample)`: seeded by sample only,
independent of split and group), stored once as an added layer
(non-cell additions + per-cell additions) and reused across all null
splits and the planted version (the added counts do not depend on the
cells' own counts, so the same layer adds to base or planted cells).

**Versions.**
- **Null:** base data + the added layer; the 10 Phase 4 null splits x 4
  tested types; no planted DE.
- **Planted:** each seed's planted cells + the same added layer (both
  groups contaminated); seeds 1-5, their plans and classes.
- **f = 0 null for every method** (Phase 4's null ran "none" only): the
  same 10 splits x 4 types on the base data, for every method including
  the three FastCAR variants.
- **Common-profile control** (specified now; run only if E1 fails for any
  correction): every sample gets the same q = 0.5 s-bar + 0.5 e (s-bar =
  mean peak-window soup over the 11 samples), same k_j, its own draw
  (RNG layer 16).
- *Implementation note (2026-10-14):* k_j is computed from the **base
  (unplanted)** libraries, k_j = k_for(0.05, 6, median L_j of the sample's
  clean base cells, t_j) (shared.rds med_L, the same input the Phase 4 plans
  use), because the draw is one per sample and independent of seed; the
  planted versions therefore reach a realised median added fraction
  slightly different from 0.05 (planting thins libraries a little; 2026-10-14
  estimate: at most +0.00013 over 5 seeds x 11 samples). Step 6 checks report
  the realised median added fraction of clean cells in each planted version
  (groups A and B, per sample and seed) and in the null version, against
  0.05 +/- 0.002; outside it stops. The uncontaminated "f = 0 null for every
  method" uses scenario `null_f0` (base data, no file); methods on null
  versions run with SEED=0. Rules unchanged.

**Outcomes.**
- Null, per method: share of split x type runs with any call; number of
  false calls per run (every call is false); direction (up / down in
  group B) and ambient enrichment r (q over all 11 samples / p_T) of the
  calls; tool failures. Each against the method's own f = 0 null.
- Planted: the usual recovery (class A, C), FDP, fold-change bias by
  class; class B calls as counts (no class B excess: there is no dirtier
  group).
- Both: shift in the group-contrast logFC (after correction - before,
  i.e. method - None on the same data) per gene, by class (A, C, B,
  C-pool unplanted, other null by r band).

**Loader and generator refactor** (group A now has scenario files):
1. `SIM$scenarios` gains `groups` ("B" for the 8 existing scenarios,
   "both" for B) and `source` ("planted"; "base" for the null version);
   new rows get new indices so existing RNG seeds do not move.
2. A per-sample added layer (`data/intermediate/04_sim/eq_c6_f0.05/
   added_sample<N>.rds`) and per-seed / null scenario files built from it.
3. `load_sim_sample()`: for `groups == "both"` both groups must have a
   scenario file (stop if missing); for `groups == "B"` the existing
   guard (a group A file stops) stays.
4. `method_file()` (`04_method_helpers.R`): group A may reuse its f0
   result only when `groups == "B"`; otherwise a missing group A result
   stops.
5. `04_methods_de.R` / a null scorer: null outcomes, class B counts
   without excess, logFC-shift table.

**Guard tests** (before any method run): both groups reach the target
median f (expected and realised); totals and composition follow the plan
(as 04k); no silent f0 reuse (a deliberately missing group A file must
stop `load_sim_sample()` and `method_file()`); cells and empty droplets of
a sample carry matching layers (same added-layer RNG seed and meta);
regeneration identical (OUT_FILE, as 04k); **all existing scenario files
and `load_sim_sample()` outputs bit-identical after the refactor**
(regression list over 5 seeds x 8 scenarios x 11 samples; any difference
stops the work).

## C. Composition mismatch

**Purpose.** A stress test motivated by the Phase 3 knockout pattern: the
soup that reaches cells differs in composition from the soup the tools see
in empty droplets.

**Rule.** Group B empty droplets keep q_j (w = 0.5); cells get
q_cell,j = (1 - w_cell) s_j + w_cell e. **k_j and the added totals are
identical to the anchor; only composition changes:** each mismatch file
takes the anchor scenario's non-cell matrix and its stored per-cell added
totals A_c unchanged, and draws only the cells' added composition,
Multinomial(A_c, q_cell,j), on the planted cells (RNG layers 10-15).
Group A is uncontaminated (f0 reuse allowed, `groups == "B"`).

| Scenario | w_cell | c, f | Anchor (w = 0.5) |
|---|---|---|---|
| mm_w0.00_c6_f0.10, mm_w0.25_c6_f0.10, mm_w0.75_c6_f0.10, mm_w1.00_c6_f0.10 | 0, 0.25, 0.75, 1 | 6, 0.10 | primary c6_f0.10 |
| mm_w0.25_c6_f0.05, mm_w0.75_c6_f0.05 | 0.25, 0.75 | 6, 0.05 | primary c6_f0.05 |

**The w = 0.5 anchor is the existing primary c6_f0.10 and c6_f0.05
(reused, not regenerated).**

**Composition-only check** (per mismatch file, before any method run):
non-cell matrix bit-identical to the anchor's; per-cell added totals
identical to the anchor's A_c; hence k_j and all totals identical; the
cells' added counts follow q_cell,j (04k-style composition test); empties
follow q_j.

**Scoring sets.**
1. *Scenario truth:* the plan's class rule with q_B replaced by the group
   B mean of q_cell,j (classes from the soup entering cells).
2. *Anchor:* the plan's classes (w = 0.5), for comparison across w_cell.

Planted status never changes: a planted gene is a real change in both
sets, even where scenario-truth r moves it out of its band (04s, seed 1:
at w_cell = 0 only 58 of 140 planted C genes stay in the C band).
Recovery is reported on both sets.

**Exposure** per scenario (per group B sample and the group B mean):
delta w = w_cell - 0.5, cosine similarity and Jensen-Shannon divergence
(bits) between q_cell,j and q_j, overlap of the top 100 genes.
Feasibility (04s, seed 1, group B mean): cosine 0.822 / 0.965 / 0.983 /
0.951 and JSD 0.027 / 0.005 / 0.005 / 0.024 at w_cell 0 / 0.25 / 0.75 / 1;
class B in both sets 229 / 309 / 269 / 217 of 391 (anchor).

## D. Data-derived clusters

SoupX automatic, SoupX marker-guided (Hb markers `^Hb[ab]-` as a
user-supplied input, default soup range) and DecontX are given clusters
computed from the data instead of the atlas cell types, on the **primary
grid only** (251 units). Other methods unchanged.

- **Settings (fixed):** Seurat 5.5.1; all colData cells; NormalizeData
  (LogNormalize, 1e4); FindVariableFeatures (vst, 2,000); ScaleData;
  RunPCA (30 PCs, `seed.use` = rng); FindNeighbors (dims 1:30, k 20);
  FindClusters (Louvain, algorithm 1, resolution 0.8, `random.seed` =
  rng); rng = `rng_seed(seed, 63, sample)`.
- Clusters are recomputed per scenario on each sample's own data; group A
  reuses its f0 clusters (and its f0 result, as in Phase 4).
- Feasibility (04t, seed 1 f0): sample 29 (7,569 cells) 27 clusters, ARI
  0.54 (all) / 0.73 (clean), 14 s, 2.44 GiB; sample 37 (4,011 cells) 19
  clusters, ARI 0.42 / 0.60, 8 s, 1.67 GiB.
- *Erratum (2026-10-13):* sample 37 has 26 clusters in 04t (19 was the
  smallest cluster's size); the rules are unchanged.
- Scored as a sensitivity set (`datacl`) with the Phase 4 tables.

## E. Matched-error recovery (exploratory, post hoc)

**"Truth-calibrated recovery at matched realized FDP."** A dated
`docs/decision_log.md` note fixing this section precedes any run.
- Per method x tested type x scenario x seed: rank tested genes by
  p-value; filtered genes are uncallable (never ranked); tied p-values
  enter as one block.
- For each target realized FDP in {0.01, 0.05, 0.10}: the largest prefix
  (at block boundaries) whose realized FDP (non-planted + wrong-sign
  planted, over the prefix) is <= the target; recovery of class A and C
  (correct sign, over the full class size; filtered = not found) in that
  prefix.
- A target no prefix reaches is reported as **unattainable**, never
  interpolated.
- Paired within-seed method differences, mean [min, max] over seeds;
  descriptive only.
- Inputs: per-gene DE detail. Existing: f0 + c = 6, five methods + filter
  masks (`04_report_de_detail.R`, 405-425 s per seed for 5 scenarios x 5
  fitted methods, ~17 s per scenario x method x seed). Needed (same refit,
  verified against the grid scores before use; nulls excluded, they have
  no planted genes): c = 1 (3 scenarios x 5 fitted methods x 5 seeds = 75
  fits, ~0.4 h); FastCAR, 3 variants x 8 scenarios x 5 seeds (120, ~0.6
  h); data clusters, 3 tools x 8 x 5 (120, ~0.6 h); 4b planted scenarios
  (equal-contamination planted 5 seeds + mismatch 6 x 5 = 35 scenario x
  seed cells x 8 fitted methods = 280, ~1.3 h). Total ~2.9 h of refits +
  ~0.5 h analysis.

## F. Statements and rules

**Pre-specified statements.** Only F1, E1, E2, M1a, M1b, M2 and D1 are
judged; F2, F3 and D2 (and everything else) are descriptive.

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

S2 is the Phase 4 statement (`docs/phase4_design.md` section 11): a
correction's class B excess (without Hb) is <= 10% of None's at the same f
and seed, or <= 5 genes.

**Verdicts** (decided 2026-10-11): **holds** = the seed mean AND >= 3 of
the n contributing seeds support the statement; **fails** = the seed mean
AND >= 3 of n seeds are against it; otherwise **inconclusive**; < 3
contributing seeds = **not assessable**. Per-seed counts are always
reported.
- E1 keeps its 40-run definition (the null has no seeds): per correction,
  d = (equal-contamination runs with any call) - (own f = 0 null runs with
  any call); d < 3 holds, d >= 3 fails.
- M1a / M1b: each of the two steps is checked separately (0.5 -> 0.25 and
  0.25 -> 0; 0.5 -> 0.75 and 0.75 -> 1); the statement holds if both steps
  hold, fails if either step fails, else inconclusive. Rationale: when
  cells receive less Hb than the soup (w_cell < 0.5), the Hb-guided rho is
  underestimated, so SoupX marker-guided under-corrects (class B excess
  rises); when cells receive more Hb (w_cell > 0.5), rho is overestimated,
  so it over-corrects (class C fold-change bias more negative).

**Tool failures** as in Phase 4: a failed method x scenario x seed (any
sample) gets one row in failures and no scores; counted and shown with
every average, excluded from averages; nothing substituted.

**Known exceptions** (4b simulation checks): Phase 4's allowance rules
(reproduces identically on rerun, isolated, plausible as chance); cap 2
across all of 4b (Phase 4's two listed exceptions do not count); any
further failure or recurrence stops the work.

**Robust version** of every main table, as in Phase 4 (without the
scenario x seed cells of known exceptions).

## G. Order of work, compute and disk

**Order.**
1. Freeze this design.
2. Safeguards: one shared helper, `save_atomic()` (write to a temp file
   in the target folder, then rename), used for every output on the run
   path; identity-checked on one rerun unit per script type (generator,
   04k, methods, FastCAR, DE, summary); one DE step rerun in 0.4 (seed 1,
   c6_f0.10 with its f0, all methods; written to a separate set)
   identical to the stored 0.3 DE results.
3. FastCAR on the primary grid (3 variants) + the oracle demonstration.
4. Data clusters on the primary grid.
5. Loader / generator refactor + regression.
6. Equal contamination: generate, 04k-style checks, methods.
7. Mismatch: generate, checks including the composition-only check,
   methods.
8. DE, scoring, statements, matched-error analysis.
9. Phase 4 report addendum.

**Compute and disk** (units = sample x scenario method runs; Phase 4 grid
logs: generation ~65 s, 04k ~48 s, Phase 4 methods ~175 s per unit, DE ~9
min per seed for 8 scenarios; FastCAR from 04u at 0.005, ranges =
conservative / scaled to typical units).

| Part | Units | Generation | Checks | Method runs | DE / analysis | Disk |
|---|---|---|---|---|---|---|
| A FastCAR, 3 variants (grid 251 + 4b 245) | 496 x 3 | - | - | 22-23 h (primary 6.7-7.1, recommended 11.4-12.2, secondary 4.0) | ~2.5 h | <1 GB |
| A oracle demonstration (seed 1) | 35 | - | - | ~5 h | (descriptive) | <1 GB |
| D data clusters, 3 tools (grid) | 251 | - | - | ~12 h | ~0.8 h | <1 GB |
| B equal contamination (11 added layers; 55 planted + 11 null files; f = 0 null on base) | 77 | ~0.8 h | ~0.9 h | ~3.7 h | ~1 h | ~13 GB |
| C mismatch (168 files) | 168 | ~3.0 h | ~2.5 h | ~8.2 h | ~0.7 h | ~29 GB |
| E matched-error (refits + analysis) | - | - | - | - | ~3.4 h | <1 GB |
| Safeguards | - | - | ~0.5 h | - | - | - |
| **Total** | | **~3.8 h** | **~3.9 h** | **~51-52 h** | **~8.4 h** | **~43 GB** (898 GB free) |

4b units: B planted 55, B null 11, f = 0 null 11, C 168 (= 245). FastCAR
per unit at 0.005 (heaviest measured): primary 46-79 s, recommended
81-129 s; secondary 18-42 s; all <= 6.2 GiB. The oracle demonstration
peaks at 9.76-9.91 GiB on c1_f0.10, but its scope is c = 6 only (5.0-5.8
GiB).

**Operations.** Long step lists run
detached with `scripts/run_steps.sh`.

## Deferred: Phase 5

Phase 5 (diagnostic) is deferred. It will use freshly generated held-out
data - new seeds from splits never used, plus at least one scenario family
not seen in 4b - because 4b results will have been read. No Phase 5
constraint shapes 4b.
