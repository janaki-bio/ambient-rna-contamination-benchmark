# Phase 4 design: simulation benchmark

*v4, agreed 2026-10-03 (v1: 29 September; v2, v3: 3 October); sensitivity-set
additions 2026-10-06 (sections 4 and 11). Step 4.1
of the project plan. Evidence is in `docs/decision_log.md` (2026-09-28 to
2026-10-03) and in checks 04a-04i (`analysis/checks/`, outputs in
`results/checks/`). No open question remains; two items are deferred to
Step 4.3 (section 12).*

## 1. Purpose

The benchmark measures how often each ambient-RNA method produces false
positives (FPs), or loses real changes, when one group of samples carries
more ambient RNA than the other. The known answer comes from planting DE and
contamination into real counts that have no condition difference.

## 2. Base dataset

**EmbryoAtlasData (MouseGastrulationData 1.26.0), stages E8.0 + E8.25 +
E8.5, 11 samples.** All come from wild-type embryos with no condition, so
any group difference is planted.

| Sample | Stage | Pool | Seq. batch | Clean cells | Raw droplets | Erythroid cells |
|---|---|---|---|---|---|---|
| 16 | E8.0 | 13 | 2 | 4,479 | 518,228 | 957 |
| 33 | E8.0 | 24 | 3 | 4,193 | 560,959 | 282 |
| 34 | E8.0 | 24 | 3 | 4,098 | 577,491 | 246 |
| 35 | E8.0 | 24 | 3 | 3,911 | 575,712 | 234 |
| 24 | E8.25 | 19 | 2 | 5,717 | 535,775 | 586 |
| 25 | E8.25 | 19 | 2 | 6,244 | 537,212 | 615 |
| 28 | E8.25 | 21 | 2 | 3,974 | 528,519 | 304 |
| 17 | E8.5 | 14 | 2 | 3,611 | 497,571 | 513 |
| 29 | E8.5 | 22 | 3 | 6,460 | 596,416 | 644 |
| 36 | E8.5 | 25 | 3 | 3,652 | 508,329 | 953 |
| 37 | E8.5 | 26 | 3 | 3,186 | 535,595 | 787 |

- **Why this set.** No single stage in the atlas or the WT chimera data
  has 8 comparable samples (04a). Of the pooled sets, this is the only one
  with more than one well-populated cell type in every sample (04b): 4 types
  have >= 100 cells in every sample, compared with 0 in WT chimera
  E7.5 + E8.5.
- **Known confounding.** All three E8.25 samples are in sequencing batch
  2. E8.0 and E8.5 each split 1 : 3 between batches 2 and 3. Pool 24 (33,
  34, 35) and pool 19 (24, 25) are multi-sample pools. The design handles
  these through the split rules and the model (sections 3 and 4).
- **Cell calls.** Clean cells are the atlas cells not flagged as doublet or
  stripped and with a cell type assigned. Cell barcodes are **fixed** across
  all scenarios: cells are never re-called after contamination is added.
  Everything else in the raw matrix is treated as an empty droplet.
- The raw cell columns equal the processed counts: checked for samples 16
  and 33 (04d), the only samples with processed counts cached.
  - Step 4.2 repeats this check for **all 11 samples** before simulating.
    It downloads the 9 missing processed-count files, about 0.4 GB.
  - Any mismatch stops the work.
- **Pool 24 has far more ambient RNA per droplet (04e).** In every sample,
  about 40-50k non-cell droplets form a distinct empty-droplet peak, but
  the peak sits at a median of 516-588 UMIs in samples 33-35. In the other
  8 samples it sits at 20-120 UMIs. The implied native contamination is
  about 0.04 in pool 24 and 0.001-0.007 elsewhere (section 7). The pool 24
  peak lies entirely above the SoupX (< 100) and OSCA (<= 100) soup ranges.

## 3. Fake-group splits

- **Sizes:** 5 vs 6.
- **Stage balance:** within each stage, the two groups differ by at most
  one sample.
- **Pools 19 and 24 are split across groups**, not blocked: within each
  pool, the groups differ by at most one sample. No stage-balanced split can
  keep pools together (04b).
  - **The three pool 24 samples (33, 34, 35) look like technical
    replicates of one cell suspension** loaded into three channels: their
    empty-droplet peaks correlate 0.998-0.999 with each other, vs 0.952
    with other samples' peaks (04h).
  - That is why they are split across groups rather than kept together.
    Keeping replicates of one suspension in one group would make a
    suspension effect look like a group effect.
- **Batch balance:** within each sequencing batch, the groups differ by at
  most one sample.
- **Count (04c).** 72 unordered splits meet the stage and pool rules, and
  36 of them also meet batch balance. The benchmark uses the **36
  batch-balanced splits**.
- **Each seed draws a different split,** without replacement from the 36.
- **Group B side is balanced across seeds** (changed 2026-10-03, Step 4.2,
  before any method was run; replaces an independent random draw per
  seed). Group B is the side that receives extra contamination and defines
  the "up in B" direction.
  - **Rule:** group B is on the 6-sample side in 3 seeds and on the
    5-sample side in 2. Seed 1 is a 6-sample seed. The other two (seeds 2
    and 5) were drawn at random from seeds 2-5 with a recorded RNG seed
    (20261010). Seeds 3 and 4 have group B on the 5-sample side.
  - **Why:** with only 5 seeds, independent draws can tie group size to
    the direction of contamination. That happened in the first plan: all
    5 draws put group B on the 6-sample side, a chance of about 1 in 32.
  - **Sample 28 is always on the 6-sample side.** E8.25 has 3 samples,
    split 2 : 1 with pool 19 (24, 25) split, so 28 always sits with one of
    24/25 on the larger side. It is therefore in group B in exactly the 3
    six-sample seeds. That includes the empty-soup-range failure at
    c = 1, f = 0.10 (section 7), which affects 3 of 5 seeds.
  - The assignment and RNG seeds are recorded in each seed's plan.
- **Pool 24's allocation is recorded per seed** (decided 2026-10-03).
  Pool 24 (33, 34, 35) carries about 10-40× more ambient RNA per droplet
  than the other samples (04e), and the pool rule always splits it 2 : 1.
  Each seed records which group gets two pool 24 samples, and whether that
  is group B. The null scenario (section 9) tests whether this imbalance
  alone causes false positives.

## 4. DE model

- **Primary: `~ stage + batch + group`.** 04c checked the rank and residual
  df on the 11 pseudo-bulk samples. The model is full rank in all 72
  stage-balanced splits (5 columns) and leaves **6 residual df**, which is
  at least the 4 required. `~ stage + group` leaves 7 df. The primary model
  qualified, so it is used.
- **Test.** Pseudo-bulk per sample and cell type, then `pseudoBulkDGE()`
  with edgeR `glmQLFit(legacy = FALSE)` (Phase 2 decision). Coefficient
  `groupB`, FDR <= 0.05, same for every method.
- **Rank and df are per cell type.** Every tested type has >= 119 cells in
  every sample (section 5), so no sample should drop out. If one does, the
  df fall. Step 4.2 records the actual df for each cell type and scenario.

### Sensitivity sets

1. **One sample per pool (8 samples, 4 vs 4).** Pool 24 contributes one of
   33/34/35 and pool 19 one of 24/25, giving 6 possible subsets. Each subset
   has 12 stage-balanced 4-vs-4 splits, 6 of them batch-balanced (36 in
   total, 04c). `~ stage + batch + group` leaves only **3 residual df**
   here, below 4, so this set uses **`~ stage + group` (4 df)**. Each seed
   draws a subset and a batch-balanced split.
2. **edgeR `legacy = TRUE`** (Phase 2 decision), on the primary set.
3. **Alternative soup ranges for SoupX** (Step 4.6):
   - **Primary variant: the empty-droplet peak window as SoupX's soup
     range.** The window is recomputed per sample on the simulated data
     with the 04e rule ([mode / 2, 2 · mode]), because added soup moves the
     peak by a factor of 1 + k_j in group B. This gives SoupX the true
     empty droplets in every scenario, including pool 24 (peak above 100
     natively) and the combinations where the default range empties (04i,
     section 7).
   - **Second variant: 0-10 UMIs** (Phase 3 check 03c).
4. **Without pool 24 (8 samples: 16, 24, 25, 28, 17, 29, 36, 37; 4 vs 4)**
   (decided 2026-10-03). Pool 24 carries 10-40× more ambient RNA per droplet than the
   others, and 0.23 native ρ at c = 6.
   - 04c: 12 stage-balanced splits with pool 19 split, all 12 also
     batch-balanced.
   - E8.0 has only sample 16, so stage balance there is 1 : 0. With
     `~ stage + group`, sample 16 only informs its own stage effect.
     **The group effect in this set rests on E8.25 and E8.5 only** (7
     samples, 2 : 1 and 2 : 2 within stage), and results should be read
     that way.
   - `~ stage + group` leaves 4 residual df. `~ stage + batch + group` is
     full rank but leaves 3, so this set uses `~ stage + group`.

**Deviations in the implementation (decided 2026-10-06, before any
sensitivity run; docs/decision_log.md, 2026-10-06).** Sets 1 and 4 (and 2, edgeR legacy) are built from the primary
seeds, so plans, planted genes, contamination draws and per-sample method
results are those of the primary grid and only the samples, the model and
the sample count change (DE only):

- **Without pool 24:** each primary seed's split with 33, 34 and 35
  dropped, not a new draw from the 12 splits. Seeds 1 and 3 are 4 vs 4
  (two of the 12); seeds 2 and 5 are 5 vs 3 and seed 4 is 3 vs 5 (group B
  first). All are stage- and batch-balanced, `~ stage + group`, 4 residual
  df. Seeds 1 and 3 are shown separately.
- **One sample per pool:** each primary seed's split, not a new draw. The
  rule fixes the side each kept pool sample comes from: the pool 24
  sample from the side opposite sample 16 (E8.0 must be 1 : 1), the pool
  19 sample from the side opposite sample 28 (E8.25 1 : 1). That side
  always holds two pool 24 samples and one pool 19 sample; a recorded RNG
  seed picks which of the two eligible pool 24 samples is kept. The result
  is always 4 vs 4, stage- and batch-balanced (one of the 36).
- **Gene classes:** both subset sets keep each seed's classes; a side
  check recomputes class B from the subset's group B samples and reports
  how many genes would change class.
- **Set 3, peak window:** if check 04r shows that the 04e rule
  misidentifies the peak on contaminated data, the window for group B is
  the native window x (1 + k_j). This uses the true k_j and is labelled a
  best case. The 0-10 UMI variant runs only on f0 and the c = 6
  scenarios where 04r shows it stays defined; elsewhere 04r's counts are
  the result.

**Addendum: model-change check (decided 2026-10-10, before the run;
docs/decision_log.md, 2026-10-10).** Sets 1 and 4 use `~ stage + group`, the primary
`~ stage + batch + group`, so their S4 / S5 changes mix a sample-set change
with a model change. Set **stage_group** rescores the primary 11-sample grid
with `~ stage + group` (7 residual df), DE only on the saved results, as for
set 2. Comparisons with the section 11 rules: (a) stage_group vs primary;
(b) sets 1 and 4 vs stage_group (same formula). Interpretation, fixed in
advance: if (a) changes nothing and (b) still shows the S4 / S5 changes,
they are associated with the sample-set change rather than explained solely
by dropping the batch term (not attributed to pool 24's ambient burden
specifically, since removing samples also changes power and stage balance).
If (a) changes nothing but (b) no longer shows some S4 / S5 changes, each
statement is reported separately with seeds reversed in all three
comparisons; a change that misses the CHANGED rule against stage_group
"cannot be attributed to the sample set alone; the model change and the
sample-set change may each contribute effects below the threshold" (not
called explained or resolved). If (a) changes any statement (S1-S5), it is
reported as is, and for each such statement the 8-sample verdicts in (b)
are qualified as unable to separate model from sample set; statements
unchanged in (a) follow the rules above. No_pool24 seeds 1 and 3 stay
descriptive.

## 5. Cell types

**Tested types**, where DE is planted and scored. These are the 4 types
with >= 100 cells in every sample (04b):

| Cell type | Min cells per sample | Sample with the fewest |
|---|---|---|
| Paraxial mesoderm | 176 | 16 |
| Surface ectoderm | 152 | 16 |
| Mesenchyme | 144 | 37 |
| Pharyngeal mesoderm | 119 | 37 |

**Lysed type: erythroid** (Erythroid1 + 2 + 3 pooled). It is not a tested
type, and must not become one. Evidence from 04d:

- **Present in every sample:** 234-957 cells per sample (6-26% of clean
  cells).
- **Distinct marker set.** Hb genes (`^Hb[ab]-`, as in Phase 3; the
  simulation's Hb flag for scoring also includes Hbq1a and Hbq1b,
  2026-10-04, neither of which is class B in any type or seed) make up
  0.02-0.13% of non-erythroid cell UMIs but 2.4-24% of erythroid UMIs. In
  the tested types, Hb therefore comes almost only from ambient RNA, which
  makes Hb clean class B genes and a valid marker set for SoupX's
  marker-guided estimate.
- **Native soup already carries erythroid RNA,** and more of it at later
  stages. Soup Hb share is 0.15-0.51% at E8.0, 0.41-0.66% at E8.25 and
  1.8-4.5% at E8.5 (1.59% pooled). This is consistent with native erythroid
  lysis, so the choice is realistic.
- **The erythroid profile changes with stage.** Its Hb share is 2.4-3.9%
  at E8.0, 4.8-7.2% at E8.25 and 18-24% at E8.5 (12.7% pooled by UMIs).
  Apart from Hb, the top genes are ribosomal and housekeeping genes (Rplp0,
  Ptma, Rps2, Npm1, Fth1/Ftl1), which the tested types also express.
- **Lysed profile: one erythroid profile pooled over all 11 samples**
  (decided 2026-10-03). It is fixed across splits and seeds; pooled by
  UMIs, its Hb share is 12.7%.
- **Class B is large enough** (04f, section 8): a median of 76-101 genes
  per tested type, and at least 70 in every split, at the drafted
  settings. Besides Hb, it includes other erythroid genes (Gypa, Klf1,
  Alas2, Gata1) and yolk-sac or visceral-endoderm genes from the base soup
  (Ttr, Apoa1, Rbp4, Afp).

## 6. Planting DE (cells only)

- **Binomial thinning** of the native counts in a tested type:
  - **Up in B:** thin the group A cells, each count ~ Binomial(count,
    2^-|log2FC|).
  - **Down in B:** thin the group B cells in the same way.
  - Other genes, other cell types and all empty droplets are untouched.
  - Thinning keeps the real count structure (Squair-style planting).
- **Order:** plant first, then add contamination. Contamination is sized
  to the library after planting.
  - *Clarification (2026-10-14; no rule change):* as implemented, k_j is
    sized from the **base (unplanted)** median clean-cell library
    (`shared.rds` med_L), in the plans (k table) and in the realised-f
    checks (04k, generator meta); only the order (plant, then add) holds
    as written. Measured effect of planting on the realised median f: at
    most +0.00013 (5 seeds x 11 samples, c = 6, f = 0.05; Phase 4 Poisson
    spread at c6_f0.05 +/- 0.00023). No Phase 4 result changes; the Phase
    4b report addendum notes it in one line (docs/decision_log.md, 2026-10-14).
- **Simplification (stated in the report).** Planted changes are made in
  cells only and do not enter the ambient RNA. In a real experiment, a gene
  that goes up in a cell type would also rise slightly in the soup; here it
  does not.
- **Planted genes per tested type:** 100 class A and up to 35 class C
  (class C from 3 <= r < 10; section 8). |log2FC| is drawn equally from
  {0.5, 1, 2}, and direction is crossed with it: within each |log2FC|
  level half up and half down, the extra gene of an odd-sized level
  alternating up, down, ... across levels (2026-10-04, before any method
  was run; the first plans drew direction and |log2FC| independently,
  with up / down differing by up to 17 within a level).
- **Thinning and native ambient.** Thinning also applies to the native
  ambient share of each cell's counts. That share is up to about 0.04 at
  c = 1, and about 0.24 in pool 24 at c = 6 (section 7). It is ignored, and
  this is stated as a simplification.

## 7. Adding contamination

### Extra soup profile

q = (1 − w) · s + w · e, where:

- s_j is the base soup: **each group B sample's own native soup**
  (decided 2026-10-03), so the extra soup for sample j is
  q_j = (1 − w) · s_j + w · e.
- **s_j comes from the empty-droplet peak window** (04e), i.e. the true
  empty droplets (decided 2026-10-03, confirmed by 04h).
  - The SoupX range (0 < UMIs < 100) misses the peak in pool 24 and relies
    on the 1-10 UMI tail, which is only about half soup-like (04g).
  - 04h shows the peak is soup at the droplet level in every sample,
    including pool 24 (section 7, "Pool 24's empty-droplet peak").
  - Class sizes barely change between the two definitions (04f: class B
    medians 85-114 vs 76-101). The table in section 8 still uses the
    0-100 range and will be regenerated with the peak window in Step 4.2.
  - The tools still use their own default soup ranges.
- e is the pooled erythroid profile from section 5.
- **Lysed weight w = 0.5, fixed** (decided 2026-10-03). It is not a design
  factor; the class-size table uses it.

### One model: absolute per-droplet extra soup with native ρ = c × implied ρ

(Decided 2026-10-03. This replaces the earlier "Model 1 / Model 2" choice.)

**Native ambient per droplet.** For sample j:

- t_j = the typical empty-droplet count (04e, below).
- Each cell's native ambient RNA is assumed to be c · t_j UMIs, so its
  native contamination is ρ_c = c · t_j / L_c.
- c is a **design factor**: c = 1 means equal capture (implied ρ, a lower
  bound); c = 6 matches the Phase 3 SoupX level (justified below).
- The native counts are the same for every c. c only changes how the added
  soup is split between cells and empty droplets, and the true ρ used in
  scoring.

**Extra soup for group B sample j.** Ambient RNA is raised by a factor k_j:

- Each non-cell barcode with n > 0 UMIs gets Multinomial(round(k_j · n),
  q_j). This includes the 1-10 UMI tail (see 04g below).
- Each cell (all cell types, not only the tested types) gets an added
  total A_c ~ **Poisson(k_j · c · t_j)**, then Multinomial(A_c, q_j). This
  is added after planting.
  - That is equivalent to independent Poisson counts per gene with means
    k_j c t_j q_j,g. It gives cell-to-cell variation in ambient load rather
    than a fixed round() total.
  - f_c and the planted rho gap are defined on the expected total,
    k_j c t_j.
  - Clustering-based estimates (SoupX `autoEstCont`) see contamination in
    every cell type.
  - Empty droplets keep the deterministic total round(k_j · n), so the
    soup-range counts below are exact.
- **k_j is set per sample so that the median cell reaches the target f:**
  k_j = f / (1 − f) · median(L_j) / (c · t_j).
  - A cell's extra fraction is f_c = k_j c t_j / (L_c + k_j c t_j). Large
    cells get a smaller fraction, as absolute contamination would give.
  - A per-sample k_j keeps f comparable across samples. One k for all
    samples would give a 40-fold range of f, because t_j varies 30-fold.
- **Composition matches by construction for any c.** Native ambient is
  s_j in both cells and empty droplets, and both get extra soup in the same
  ratio (native : extra = 1 : k_j). The assumption is that a cell's native
  ambient RNA has the composition s_j.
- Group A is unchanged.
- The typical empty droplet grows from t_j to t_j (1 + k_j). Cell calls are
  fixed, so empty droplets are never re-called as cells. Combinations where
  empty droplets reach the smallest cell's library are excluded (table
  below).

#### Typical empty count and implied native ρ (check 04e)

- **Empty droplets.** Non-cell barcodes form a large low-count tail of 1-10
  UMIs (400-550k barcodes per sample, far more than the droplet
  partitions) and a distinct peak of 40-56k empty droplets.
- **Counting range used.** For each sample: the kernel-density mode of
  log10 UMIs among non-cell barcodes with 10-999 UMIs; the window
  [mode / 2, 2 · mode]; t_j = median UMIs inside the window. For
  comparison, the median over a fixed 10-99 UMI range is also shown.
- **Implied ρ** = t_j / library size of each clean cell (c = 1).

| Sample | Stage | Window (UMIs) | Empties in window | t_j | t (10-99) | Median cell library | Smallest cell library | Implied ρ, median (IQR) | 5-95% |
|---|---|---|---|---|---|---|---|---|---|
| 16 | E8.0 | 12-47 | 46,744 | 23 | 24 | 12,543 | 5,012 | 0.0018 (0.0014-0.0023) | 0.0010-0.0034 |
| 33 | E8.0 | 256-1022 | 50,172 | 516 | 14 | 13,711 | 5,009 | 0.0376 (0.0312-0.0461) | 0.0230-0.0708 |
| 34 | E8.0 | 287-1145 | 46,551 | 575 | 14 | 15,066 | 5,012 | 0.0382 (0.0313-0.0466) | 0.0229-0.0711 |
| 35 | E8.0 | 293-1169 | 44,405 | 588 | 14 | 14,793 | 5,023 | 0.0397 (0.0322-0.0489) | 0.0233-0.0735 |
| 24 | E8.25 | 15-56 | 41,859 | 29 | 28 | 13,132 | 5,015 | 0.0022 (0.0018-0.0027) | 0.0013-0.0039 |
| 25 | E8.25 | 18-71 | 45,153 | 36 | 34 | 13,436 | 5,001 | 0.0027 (0.0022-0.0033) | 0.0016-0.0053 |
| 28 | E8.25 | 11-42 | 44,690 | 20 | 21 | 21,250 | 5,086 | 0.0009 (0.0008-0.0012) | 0.0006-0.0023 |
| 17 | E8.5 | 22-86 | 48,408 | 43 | 41 | 14,924 | 5,026 | 0.0029 (0.0023-0.0037) | 0.0016-0.0056 |
| 29 | E8.5 | 59-232 | 45,415 | 120 | 18 | 17,443 | 5,018 | 0.0069 (0.0056-0.0085) | 0.0039-0.0135 |
| 36 | E8.5 | 40-156 | 45,768 | 79 | 63 | 15,756 | 5,029 | 0.0050 (0.0040-0.0065) | 0.0028-0.0105 |
| 37 | E8.5 | 23-90 | 39,756 | 45 | 36 | 16,261 | 5,025 | 0.0028 (0.0022-0.0036) | 0.0016-0.0058 |

**Comparison with the Phase 3 SoupX estimates** (Tal1, same check):

| Tal1 sample | Group | t_j | Implied ρ, median (IQR) | SoupX auto (ratio to implied) | SoupX Hb-guided (ratio) |
|---|---|---|---|---|---|
| 1 | KO | 85 | 0.0076 (0.0059-0.0094) | 0.049 (6.5) | 0.0050 (0.7) |
| 2 | KO | 86 | 0.0072 (0.0056-0.0089) | 0.047 (6.5) | 0.0050 (0.7) |
| 3 | WT | 99 | 0.0076 (0.0060-0.0093) | 0.036 (4.8) | 0.0461 (6.1) |
| 4 | WT | 81 | 0.0069 (0.0055-0.0086) | 0.037 (5.3) | 0.0476 (6.9) |

- **Tal1.** The implied ρ is 0.007-0.008 in all four samples, with no KO vs
  WT gap. Either cells carry more ambient RNA than empty droplets do, or
  the SoupX estimates are too high. This check cannot tell which. That is
  why c is a design factor rather than a fixed value.
- **The fixed 10-99 range is not a substitute.** It misses the peak in
  pool 24 (14 vs 516-588 UMIs), and partly in 29 and in Tal1.
- **Pool 24** carries 10-40× more ambient RNA per droplet than the other
  samples (section 2), so it dominates any native ρ difference between
  groups. Its allocation is recorded per seed (section 3), and the null
  scenario tests whether that imbalance alone causes false positives
  (section 9).

#### The design factor c

(c = 1 and c = 6 agreed 2026-10-03.)

- **c = 1 (equal capture, lower bound).** Run only at f ∈ {0.02, 0.05,
  0.10}.
  - At f = 0.20, sample 28's typical empty droplet reaches 5,332 UMIs,
    above its smallest cell (5,086).
  - At f = 0.20, the top of the empty-droplet window
    (2 × mode × (1 + k_j)) exceeds the smallest cell in all 11 samples
    (6,396-11,198 UMIs).
  - At f = 0.10, the window top is at most 5,000 (sample 28, smallest cell
    5,086): below, but borderline.
- **c = 6 (Phase 3 SoupX level).**
  - The six Tal1 ratios of a SoupX estimate to implied ρ are 6.5, 6.5, 4.8
    and 5.3 (auto) and 6.1 and 6.9 (WT Hb-guided). Their median is 6.3,
    rounded to 6.
  - The KO Hb-guided ratios (0.7) match c ≈ 1, so c = 1 and c = 6 bracket
    every Phase 3 estimate.
  - **c = 6 comes from the Phase 3 SoupX estimates on Tal1, a different
    dataset**, so the simulation is not built from the output of any
    method being scored on the base samples (no circularity). c is not
    calibrated by running SoupX on the base samples, which would favour
    SoupX. Agreed 2026-10-03.
  - Run at all f levels; no combination reaches the smallest cell (window
    top at most 2,395 UMIs at f = 0.20).
- **Pool 24 at c = 6** (decided 2026-10-03). The native ρ becomes
  0.23-0.24 (median; 5-95% about 0.14-0.44) in samples 33-35, against
  0.006-0.04 elsewhere. That is high but possible (SoupX warns above 0.3
  and rejects above 0.5, for its own estimates).
  - c is applied uniformly, so pool 24 gets c = 6 like every other sample.
  - Pool 24 is reported separately where it matters: per-sample rho
    estimates, and results by pool 24 allocation.
  - "Without pool 24" (8 samples, `~ stage + group`) is kept as a
    sensitivity set (section 4).
  - 04h found pool 24's peak is soup, so there is no case for a pool-24
    c or for dropping it from the primary set.

**k_j and the resulting typical empty count (UMIs) per sample, f and c**
(04e; "!" = reaches the sample's smallest cell library):

| Sample | t_j | c = 1: f 0.02 | 0.05 | 0.10 | 0.20 | c = 6: f 0.02 | 0.05 | 0.10 | 0.20 |
|---|---|---|---|---|---|---|---|---|---|
| 16 | 23 | 11.1 / 279 | 28.7 / 683 | 60.6 / 1,417 | 136.3 / 3,159 | 1.9 / 66 | 4.8 / 133 | 10.1 / 255 | 22.7 / 546 |
| 33 | 516 | 0.5 / 796 | 1.4 / 1,238 | 3.0 / 2,039 | 6.6 / 3,944 | 0.1 / 563 | 0.2 / 636 | 0.5 / 770 | 1.1 / 1,087 |
| 34 | 575 | 0.5 / 882 | 1.4 / 1,368 | 2.9 / 2,249 | 6.6 / 4,341 | 0.1 / 626 | 0.2 / 707 | 0.5 / 854 | 1.1 / 1,203 |
| 35 | 588 | 0.5 / 890 | 1.3 / 1,367 | 2.8 / 2,232 | 6.3 / 4,286 | 0.1 / 638 | 0.2 / 718 | 0.5 / 862 | 1.0 / 1,204 |
| 24 | 29 | 9.2 / 297 | 23.8 / 720 | 50.3 / 1,488 | 113.2 / 3,312 | 1.5 / 74 | 4.0 / 144 | 8.4 / 272 | 18.9 / 576 |
| 25 | 36 | 7.6 / 310 | 19.6 / 743 | 41.5 / 1,529 | 93.3 / 3,395 | 1.3 / 82 | 3.3 / 154 | 6.9 / 285 | 15.6 / 596 |
| 28 | 20 | 21.7 / 454 | 55.9 / 1,138 | 118.1 / 2,381 | 265.6 / 5,332 ! | 3.6 / 92 | 9.3 / 206 | 19.7 / 414 | 44.3 / 905 |
| 17 | 43 | 7.1 / 348 | 18.3 / 828 | 38.6 / 1,701 | 86.8 / 3,774 | 1.2 / 94 | 3.0 / 174 | 6.4 / 319 | 14.5 / 665 |
| 29 | 120 | 3.0 / 476 | 7.7 / 1,038 | 16.2 / 2,058 | 36.3 / 4,481 | 0.5 / 179 | 1.3 / 273 | 2.7 / 443 | 6.1 / 847 |
| 36 | 79 | 4.1 / 401 | 10.5 / 908 | 22.2 / 1,830 | 49.9 / 4,018 | 0.7 / 133 | 1.7 / 217 | 3.7 / 371 | 8.3 / 735 |
| 37 | 45 | 7.4 / 377 | 19.0 / 901 | 40.1 / 1,852 | 90.3 / 4,110 | 1.2 / 100 | 3.2 / 188 | 6.7 / 346 | 15.1 / 723 |

Each entry is k_j / typical empty count. c = 1 at f = 0.20 is excluded
(sample 28 typical, and every sample's window top). Native ρ (median cell)
is 0.0009-0.040 at c = 1 and 0.0056-0.24 at c = 6.

#### The tools' soup range and the 1-10 UMI tail (check 04g)

- **Why it matters.** At most f levels the empty-droplet peak moves above
  100 UMIs, and in pool 24 it is already there natively. The SoupX
  (0 < UMIs < 100) and OSCA (<= 100) soup profiles then come mainly from
  the 1-10 UMI tail.
- **What 04g compared.** The tail (non-cell, 1-10 UMIs) against the
  empty-droplet peak and the pooled clean cells, per sample. The mixing
  weight a fits tail ≈ a · peak + (1 − a) · cells: a = 1 is soup-like,
  a = 0 is cell-like.

| Sample | Tail barcodes | Tail UMIs | r(tail, peak) | r(tail, cells) | r(peak, cells) | a (tail) | a (SoupX range) | mt%: tail / peak / cells |
|---|---|---|---|---|---|---|---|---|
| 16 | 443,220 | 1.08M | 0.975 | 0.990 | 0.971 | 0.54 | 0.87 | 2.9 / 3.9 / 1.1 |
| 33 | 472,520 | 1.40M | 0.974 | 0.980 | 0.956 | 0.52 | 0.45 | 3.2 / 1.3 / 1.1 |
| 34 | 492,945 | 1.51M | 0.977 | 0.980 | 0.955 | 0.57 | 0.49 | 3.6 / 1.4 / 1.1 |
| 35 | 494,739 | 1.49M | 0.976 | 0.976 | 0.950 | 0.67 | 0.58 | 4.0 / 1.5 / 1.2 |
| 24 | 463,248 | 1.12M | 0.974 | 0.981 | 0.944 | 0.52 | 0.83 | 4.4 / 7.0 / 1.2 |
| 25 | 461,145 | 1.12M | 0.973 | 0.986 | 0.953 | 0.49 | 0.83 | 3.6 / 5.7 / 1.2 |
| 28 | 464,353 | 1.21M | 0.972 | 0.991 | 0.964 | 0.40 | 0.83 | 2.2 / 4.1 / 0.6 |
| 17 | 423,874 | 0.99M | 0.968 | 0.984 | 0.959 | 0.77 | 0.92 | 5.2 / 3.1 / 1.3 |
| 29 | 505,549 | 1.54M | 0.978 | 0.988 | 0.973 | 0.68 | 0.62 | 3.3 / 3.5 / 0.8 |
| 36 | 426,264 | 1.11M | 0.963 | 0.982 | 0.942 | 0.58 | 0.78 | 2.7 / 3.4 / 1.0 |
| 37 | 458,933 | 1.25M | 0.977 | 0.985 | 0.970 | 0.64 | 0.83 | 3.0 / 4.0 / 0.8 |

(r = Pearson correlation of log10(CPM + 1) over 2,528-3,545 genes with
>= 50 UMIs in both tail and peak.)

- **Verdict: the tail is intermediate, neither clean soup nor cells.**
  - It correlates slightly more with the cells than with the peak in every
    sample (0.976-0.991 vs 0.963-0.978).
  - Its mixing weight is a = 0.40-0.77 (median 0.57), i.e. roughly half
    soup-like.
  - Its mitochondrial share (2.2-5.2%) is 2-5× the cells' (0.6-1.3%),
    which is soup-like, not what barcode errors from cell droplets would
    show.
  - Its Hb share lies between peak and cells.
  - So the tail is not just barcode errors from cell droplets, and not just
    small empty droplets.
- **Consequence for the native data.** The tools' default soup profile is
  already part cell-like. The SoupX-range profile has a = 0.78-0.92 where
  the peak lies inside the range, but only 0.45-0.58 in pool 24, where it
  does not. This is a property of the real data that the tools face anyway.
- **Consequence for the simulation.** The tail gets k_j × its own count of
  extra soup, like every non-cell barcode. The extra part of the tools'
  soup profile then has the right composition (q_j), and only the native
  part is off, as in the real data.
- **Simplification (stated).** If part of the tail is cell-derived,
  physically it would gain less extra soup than k_j × n. Recorded, not
  modelled.
- **Limitation (not done, decided 2026-10-03):** there is no direct test
  of whether tail barcodes are one-mismatch neighbours of cell barcodes.
  - With 14-bp barcodes and about 5k cells per sample, that test needs
    care with the whitelist.
  - The share of the tail that is cell-derived barcode error therefore
    stays unknown. 04g's profile comparison (about half soup-like) is the
    only evidence.

#### Pool 24's empty-droplet peak: soup, not cell debris (check 04h)

**Why the check was needed.** Pool 24's peak droplets carry 516-588 UMIs
and an mt share close to its cells (1.3-1.5% vs 1.1-1.2%), unlike every
other sample (peak 3-7% vs cells 0.6-1.3%). They could have been cell
fragments or debris rather than soup.

**Decisive test: droplet-level structure.** Soup droplets are random draws
from one shared profile; a fragment carries one cell's content.

- For 5,000 peak droplets per sample, compute LLR = best cell-type profile
  vs pooled peak profile (multinomial).
- Null: droplets drawn from the pooled peak (soup) with the same UMIs.
- Positive control: clean cells downsampled to the same UMIs.
- The table reports the share above the null's 99th percentile, where soup
  gives about 1%.

| Sample | Peak median UMIs | Peak droplets above null 99% | Cells (control) above null 99% | mt%: peak / cells | Malat1%: peak / cells | r(peak, cells) |
|---|---|---|---|---|---|---|
| 16 | 23 | 4.0% | 28.7% | 3.87 / 1.05 | 0.09 / 0.09 | 0.970 |
| **33** | **516** | **14.0%** | **99.9%** | 1.33 / 1.11 | 0.03 / 0.09 | 0.971 |
| **34** | **575** | **17.3%** | **100%** | 1.38 / 1.12 | 0.03 / 0.09 | 0.970 |
| **35** | **588** | **19.6%** | **100%** | 1.51 / 1.19 | 0.04 / 0.09 | 0.967 |
| 24 | 29 | 5.0% | 35.0% | 7.03 / 1.24 | 0.16 / 0.14 | 0.930 |
| 25 | 36 | 5.3% | 43.7% | 5.71 / 1.17 | 0.15 / 0.14 | 0.945 |
| 28 | 20 | 4.0% | 20.9% | 4.07 / 0.61 | 0.21 / 0.10 | 0.958 |
| 17 | 43 | 4.1% | 52.7% | 3.08 / 1.32 | 0.34 / 0.16 | 0.954 |
| 29 | 120 | 9.9% | 95.9% | 3.48 / 0.81 | 0.25 / 0.14 | 0.975 |
| 36 | 79 | 9.9% | 96.7% | 3.43 / 0.96 | 0.04 / 0.08 | 0.940 |
| 37 | 45 | 13.2% | 81.5% | 3.99 / 0.79 | 0.05 / 0.07 | 0.967 |

**Verdict: pool 24's peak is soup.**

- **Droplet structure.** At ~550 UMIs, real cells are identifiable almost
  every time (99.9-100%), but only 14-20% of pool 24's peak droplets
  exceed the soup null, and the median peak LLR sits close to the null's.
  The excess over 1% is similar to the other high-depth peaks (29, 36,
  37: 10-13%), so a small heterogeneous minority exists in every sample.
  It is not specific to pool 24.
- **Not nuclear fragments.** Malat1 (nuclear) is depleted in pool 24's
  peak (0.03-0.04% vs 0.09% in cells).
- **Same composition pattern as every other peak.** ExE endoderm markers
  are enriched (3.3-5.3×; 1.8-8.5× in 7 of the other 8 samples), erythroid and blood
  progenitor markers are depleted, and the closest single profile is the
  atlas "stripped nuclei" cells, as in most samples.
- **Correlation.** Peak vs cells is 0.967-0.971, within the others'
  0.930-0.975.
- **A pool-level soup.** The three pool 24 peaks correlate 0.998-0.999
  with each other, vs 0.952 with other samples' peaks. This fits one cell
  suspension loaded into three channels.
- **Still unexplained:** the low mt share. Pool 24's suspension may have
  released ambient RNA differently (e.g. less mitochondrial leakage); this
  data cannot say.

**Handling:**

- Keep pool 24 in the primary set with the same c.
- Take the base soup from the peak (decided above).
- Add "without pool 24" as a sensitivity set (section 4).

#### The tools' default soup ranges at high k (check 04i)

**Problem.** Every non-cell barcode with n UMIs becomes n + round(k_j n).
At high k even n = 1 leaves the ranges: SoupX uses 0 < UMIs < 100, OSCA
`ambientProfileEmpty` uses <= 100. For example, sample 28 at c = 1,
f = 0.10 has k = 118, so n = 1 becomes 119. 04i counted, per group B
sample and scenario, the barcodes and UMIs left in each range (cached
counts, exact for the deterministic empty-droplet totals).

| Scenario | Range empty | Only native n = 1 left | Native n left in range (max over samples) | Barcodes left, min across samples |
|---|---|---|---|---|
| c = 1, f = 0.02 | none | none | 4-65 | 400,158 (sample 28) |
| c = 1, f = 0.05 | none | **28** | 1-42 | 158,322 (sample 28) |
| **c = 1, f = 0.10** | **sample 28** | **16, 24** | 0-26 | 0 (28); 162,627 (16) |
| c = 6, f = 0.02 | none | none | 21-91 | 450,479 (36) |
| c = 6, f = 0.05 | none | none | 9-81 | 433,667 (17) |
| c = 6, f = 0.10 | none | none | 4-67 | 400,158 (28) |
| c = 6, f = 0.20 | none | none | 2-48 | 281,085 (28) |

(Native ranges hold 481-540k barcodes and 1.9-4.2M UMIs per sample. SoupX
and OSCA counts usually differ by less than 1%, at most 7% of barcodes
(sample 37, c = 1, f = 0.05). Full table:
`results/checks/04i_soup_range/summary.txt`.)

- **Only one combination is empty:** sample 28 at c = 1, f = 0.10. Three
  more are degenerate, with only native n = 1 barcodes left: sample 28 at
  c = 1, f = 0.05, and samples 16 and 24 at c = 1, f = 0.10. Nothing at
  c = 6 is empty or degenerate.
- **Elsewhere the range stays large but changes membership.** At high k it
  holds only the low-count tail (native n up to 1-10), and the added soup
  makes up most of its UMIs. The tools' soup profile is then mostly q_j,
  the correct extra soup, plus the tail's native profile, which is about
  half soup-like (04g).
- **Rule (agreed 2026-10-03):**
  - **Empty:** the range in a group B sample has fewer than 10,000
    barcodes or fewer than 100,000 UMIs; native ranges hold about 500k and
    2-4M. Only sample 28 at c = 1, f = 0.10 meets this.
  - **Treatment:** run each default-range method as is. If the tool errors
    or returns an undefined profile on any sample, record **"tool failure
    (empty default soup range)"** as the result.
    - DE needs every sample, so a failure on **any** group B sample fails
      the whole method × scenario × seed.
    - Do not substitute another range, and do not drop the scenario.
    - Failures are counted in their own row and excluded from the FP,
      power and calibration averages.
    - **Every average shows the number of failed seeds** for that method
      and scenario next to it (e.g. "n = 3 of 5 seeds, 2 failed"). Methods
      are then never compared on different subsets of seeds without that
      being visible.
  - **Degenerate** (only native n = 1 left: 28 at c = 1, f = 0.05; 16 and
    24 at c = 1, f = 0.10): run and score normally, but flag the runs.
  - **Why record, not exclude:** a real sample with this much ambient RNA
    would break the default range the same way. That is a finding about
    the defaults, and the peak-window SoupX variant (section 4,
    sensitivity set 3) shows what a correct range gives.
  - c = 1, f = 0.10 hits this only when sample 28 is in group B. Sample 28
    is always on the 6-sample side, so that is 3 of 5 seeds (1, 2, 5;
    section 3).
  - **Consequence (noted 2026-10-04, first pass):** at c = 1, f = 0.10
    the default-range tools (SoupX automatic and marker-guided, OSCA
    filters and subtraction, which all use the default ranges) fail in
    seeds 1, 2 and 5, so their results for that scenario come from
    **seeds 3 and 4 only** (n = 2 of 5 seeds, 3 failed). "None" and
    methods that do not use a default range are scored on all 5.
- **Simulation check** (section 9): Step 4.2 recomputes these counts on
  the simulated data for every scenario-seed and records them with the
  seed.

### Expected rho gap

- Under the scenario's c, a group B cell's contamination rises from ρ_c to
  ρ'_c = (c t_j + k_j c t_j) / (L_c + k_j c t_j). The gain is
  f_c (1 − ρ_c), not f.
- The planted gap for sample j is the mean of f_c (1 − ρ_c) over its cells.
  It depends on c, because ρ_c does.
- Native ρ differs between the groups' samples, especially through pool
  24. Scoring removes that native difference (section 11).

## 8. Gene classes

All definitions use the **native, unmodified data**. They are fixed before
any method is run and are the same for all methods and scenarios.

For tested type T:

- p_T = the pooled pseudo-bulk profile of T over all 11 samples.
- q_B = the mean of q_j over the seed's group B samples. The base soup is
  per sample, so classes are fixed per seed, before any method runs.
- r_g = q_B,g / p_T,g is the gene's ambient-enrichment ratio.
- **Expected effect of contamination alone.** Gene g's normalised ratio
  in group B vs group A is (1 − f) + f · r_g. So r_g = 10 gives about 1.9×
  at f = 0.10, 1.45× at f = 0.05 and 1.18× at f = 0.02.

| Class | Planted? | Rule (thresholds fixed in advance) | Correct outcome |
|---|---|---|---|
| A | yes | r_g <= 1; expressed (see below) | found |
| C | yes | 3 <= r_g < 10; expressed | found |
| B | no | r_g >= 10 (including p_T,g = 0), and q_g large enough that at f = 0.10 the expected added pseudo-bulk count per group B sample is >= 10 | not called |
| C-pool, not planted | no | 3 <= r_g < 10, expressed, not drawn for planting (own null subgroup, decided 2026-10-03) | not called |
| Other null | no | all remaining genes | not called |

- **Expressed** (planting pool): mean CPM >= 10 in T's pseudo-bulk
  samples, and passes `filterByExpr` on the native data. Genes with
  1 < r_g < 3 are never planted, which leaves a buffer between classes A
  and C.
- **Planted genes** are drawn per seed from the A and C pools.
- **Class B added-count rule is approximate (kept, 2026-10-04).** It uses
  the mean type-T pseudo-bulk library over group B (mean of lib_T x
  0.1 / 0.9 x q_B,g), as an approximation. The simulation adds
  f / (1 - f) x the sample's median clean-cell library per cell, so per
  sample pseudo-bulk n_T x f / (1 - f) x med_L x q_j,g. Planned added
  counts are 0.88-1.06x what the simulation adds (seed 1), so borderline
  class B genes get about 9-11 added counts per sample pseudo-bulk.

### Class sizes (check 04f)

Settings: w = 0.5, per-sample base soup (0 < UMIs < 100), pooled erythroid
profile, thresholds as above. Each cell shows the median (min-max) over
all 72 group B choices (36 batch-balanced splits × 2 sides).

| Tested type | A pool | C pool | of which 3 <= r < 10 | B | B, not expressed | Hb in B |
|---|---|---|---|---|---|---|
| Paraxial mesoderm | 4,535 (4,482-4,600) | 58 (54-64) | 44.5 (41-49) | 101 (93-109) | 87 (80-94) | 7 |
| Surface ectoderm | 4,792 (4,753-4,858) | 58 (51-63) | 46.5 (39-52) | 76 (71-81) | 64.5 (60-70) | 7 |
| Mesenchyme | 4,603 (4,555-4,651) | 53 (49-59) | 40 (36-45) | 90 (82-95) | 76 (69-81) | 7 |
| Pharyngeal mesoderm | 4,681 (4,639-4,729) | 53 (50-56) | 39 (37-42) | 82 (70-90) | 68.5 (56-76) | 6 |

- **Class B is well above the ~30 floor** in every split, so w and the
  lysed type stay as drafted. 04f also ran w = 0.75 and w = 1, and the base
  soup taken from the empty-droplet window. Class B stays at 73-114
  (median) in every case.
- **Class C is drawn only from 3 <= r < 10** (decided 2026-10-03). That
  gives 36-52 genes per type across splits; up to 35 per type are planted.
  Genes with r >= 10 are excluded even when they pass the expression
  filter: about 11-14 per type (median), e.g. Hbb-bh1, Hba-x, Ttr, Apoa1
  and Rbp4. Their measured expression in the tested type is partly native
  ambient RNA.
- **Limitation (stated in the report).** Strongly ambient genes (r >= 10)
  with real changes in the tested type are not tested. The benchmark does
  not show whether methods keep or discard real changes in the genes most
  dominated by ambient RNA. Those are exactly the genes that filters such
  as the OSCA 10% filter are most likely to remove. Class C covers only
  moderately ambient-enriched genes.
- **Direction matters for class C.** Ambient RNA inflates "up in B" genes
  and masks "down in B" genes, so class C results are reported by direction.

## 9. Scenarios

- **Contamination level f** (median group B cell's extra fraction) in
  {0, 0.02, 0.05, 0.10, 0.20}. f = 0.20 is in the full grid only, not the
  first pass (decided 2026-10-03).
- **Native-ambient factor c** in {1, 6} (section 7). c = 1 runs only at
  f <= 0.10. f = 0 has no added soup and is shared by both c.
  - Grid: f = 0 (1) + c = 1 × {0.02, 0.05, 0.10} (3) + c = 6 × {0.02,
    0.05, 0.10, 0.20} (4) = **8 scenarios**.
- **Seeds:** 5 (each seed = its own split, group B side, planted genes,
  fold changes, thinning and multinomial draws).
- **Paired within a seed:** all scenarios share the split, group B side,
  planted genes and thinning draws. Only the added contamination changes,
  with independent draws seeded by (seed, c, f). Differences between
  scenarios are then not split noise.
  - **Seeding (Step 4.2):** the planted layer is generated once per seed
    and seeded by (seed, sample) only. Each scenario's added soup is
    seeded by (seed, c, f, sample), never by run order, so re-running one
    sample reproduces its file exactly (checked in 04k).
  - **Nesting contamination across f** (thinning the highest-f draw for
    lower f) was considered and not adopted. Added-count noise is
    negligible at pseudo-bulk level next to sample and split differences.
    Nesting would make empty-droplet totals random instead of exactly
    round(k_j n), and it only works within one c.
- **Per seed, record** the split, the group B side, pool 24's allocation
  (which group has two of its samples), and each group B sample's k_j.
- **Methods (Step 4.4):**
  - None
  - OSCA 10% filter (`ambientContribMaximum`). The filter is applied
    after DE (as in the OSCA book and Phase 2), so it can only remove
    genes from the "none" results, never add calls.
  - OSCA control-gene estimate (`ambientContribNegative`, Hb controls)
    (marker advantage: section 11)
  - OSCA subtraction
  - SoupX automatic
  - SoupX marker-guided (Hb)
  - DecontX (celda 1.28.0, image ambient-r:0.3, Step 4.3): z = atlas cell
    types, background = all non-cell droplets (no UMI range), seeded,
    other arguments default; rho = mean contamination over cells
  - CellBender: **left out of the grid** (decided 2026-10-04; it needs a
    GPU at this data size). An optional one-off Colab run is decided after
    the grid. Stated as a limitation (section 12).
  - **Clusters (2026-10-04):** all three correction tools (SoupX
    automatic, SoupX marker-guided, DecontX) receive the atlas cell types
    as clusters, i.e. the true cell identities, so their results are best
    cases (section 12).

### Order of work

1. **Simulation checks** (`analysis/checks/`):
   - Added contamination matches the plan. Median group B cell extra
     fraction = f; empty droplets gain k_j × their count; added counts
     follow q_j.
   - Cells and empty droplets have the same native : extra ratio
     (1 : k_j). This is a check of the simulation, not of the tools.
   - **Soup ranges:** barcodes and UMIs left in the SoupX (0 < UMIs < 100)
     and OSCA (<= 100) ranges, per group B sample and scenario-seed. Apply
     the empty / degenerate rule (section 7) and record the flags with the
     seed.
   - **Raw vs processed:** raw cell columns equal the processed counts in
     all 11 samples (section 2).
   - Done already: class sizes (04f), the tail vs peak profile (04g),
     k_j and empty-droplet sizes per c (04e), and soup-range counts at the
     planned k (04i).
2. **Null:** f = 0, no planted DE, 10 of the 36 splits, method "none" only.
   - **Pass rule.** Under the global null, BH at 0.05 controls the
     family-wise chance of any call at about 5%. Over 10 splits × 4 tested
     types = 40 runs, expect about 2 runs with any call at FDR <= 0.05.
     - Pass if at most about 5% of runs have any call: at most 2, and 3-4
       is reviewed rather than failed outright.
     - Also show the p-value histogram per cell type (pooled over splits),
       which should be close to uniform, with no spike near 0.
   - **Pool 24 imbalance.** Pool 24 always splits 2 : 1. In the null the
     B label only flips the sign of logFC (p-values and calls do not depend
     on which side is B), so the check (revised 2026-10-04) records, for
     every call: its direction relative to the group holding two pool 24
     samples, its ambient enrichment (r_native = pooled native soup / p_T,
     flagged at >= 10) and whether it is an Hb gene. This tests whether
     that imbalance in native ambient RNA (about 0.04 vs 0.001-0.007
     implied ρ) alone produces false positives in ambient genes, with no
     added contamination.
   - **Splits and sides (2026-10-04):** the first 10 of the seeded
     permutation of the 36 splits (splits 1-5 = seeds 1-5's), group B as
     in the seed plans for 1-5 and on the 6-sample side in 2 of splits
     6-10 (RNG seed 20261014), 5 of 10 overall.
   - **Runs are not independent** (they share samples): the null also
     reports how often each called gene recurs across runs and, for
     recurring genes, whether its calls line up with one sample being in
     one group. Descriptive; the pass rule is unchanged.
   - If the null fails, stop and investigate (stage, batch or pool effects)
     before anything else.
3. **Uncontaminated recovery:** f = 0 with planted DE, method "none".
   - Planted genes should be recovered with power rising with |log2FC|,
     and logFC close to planted.
   - **Criteria (agreed 2026-10-04),** over 5 seeds x 4 tested types = 20
     runs, FDR <= 0.05. Recovered = called with the planted sign;
     filtered planted genes count as not found; false discoveries = calls
     among non-planted genes + wrong-sign planted calls. 1, 2, 4 and 5
     check correctness; 3 checks power.
     1. Mean observed FDP over the 20 runs: <= 0.05 pass, 0.05-0.08
        review, > 0.08 fail. Pooled FDP (total false / total calls) is
        reported alongside; the mean is the criterion.
     2. Recovery strictly increasing over |log2FC| 0.5 < 1 < 2 in every
        type (pooled over seeds, classes, directions); otherwise fail.
     3. Recovery at |log2FC| = 2 per type: >= 0.80 pass, otherwise review
        ("power, not correctness: the benchmark may be underpowered;
        revisit the fold-change levels"); never fail.
     4. Directional bias, sign(planted) x (measured - planted) over all
        tested planted genes, so shrinkage toward 0 is negative in both
        directions: |median| per type x |log2FC| <= 0.10 log2 pass,
        0.10-0.20 review, > 0.20 fail. Also reported per direction and
        with spread; bias over recovered genes only is reported but is
        inflated by selection.
     5. Planted genes called with the wrong sign: 0 pass, any review.
   - Calls among non-planted genes are reported by class (B, C-pool not
     planted, other null) and Hb.
4. **Small first pass:** 1 seed; f = 0, plus f = 0.10 at c = 1 and at c = 6
   (3 scenarios, no f = 0.20); w = 0.5; all 4 tested types; methods none,
   OSCA 10% filter and SoupX automatic.
   - Checks memory, runtime and the scoring code end to end.
5. **Full grid:** 8 scenarios × 5 seeds = 40 scenario-seeds on the primary
   set, then the sensitivity sets (section 4).
   - **Group A at f > 0 reuses f0 (planned 2026-10-04).** Group A samples
     carry no added soup, so their data at every f > 0 are the f0 data
     (loader, checked in 04k), and every method is seeded per sample,
     independent of the scenario. The seed 1 first pass confirmed this
     for all seven methods: group A pseudo-bulks, OSCA profiles and
     SoupX / DecontX rho identical in f0, c1_f0.10 and c6_f0.10. So in
     the full grid each method runs on group A once per seed (f0) and the
     f > 0 scenarios reuse those results; only group B samples are run
     per scenario.

## 10. Disk, memory and runtime

### Disk

About 100 GB of disk for the full benchmark. The 11 raw files are 0.88 GB (cached).

**Decided 2026-10-03: store scenarios, about 40 GB, with seeds recorded.**

- **What is stored.** Cells plus all non-zero non-cell droplets per sample
  and scenario-seed, in `data/intermediate/04_sim/<scenario>/`
  (git-ignored).
  - This covers the SoupX (< 100) and OSCA (<= 100) ranges, the
    empty-droplet peak, including where it sits above 100 UMIs natively
    (pool 24, part of 29), and any tool that needs every empty droplet
    (e.g. DecontX with a background matrix).
  - It is nearly all of each raw file's non-zeros, about 0.9-1.0 GB per
    scenario-seed for 11 samples (compressed .rds). Group B grows slightly
    from new non-zeros.
  - Full primary grid (40 scenario-seeds): about 40 GB; the sensitivity
    sets add less than that (934 GB free).
- **Seeds recorded so scenarios can be regenerated.** Per scenario-seed,
  record:
  - the seed and the derived draw seeds (seed, c, f);
  - the split, the group B side and pool 24's allocation;
  - each group B sample's k_j;
  - the planted genes with direction and log2FC.
  The simulation is deterministic given these, so stored files can be
  deleted (with approval) and rebuilt.
- **What methods write.** Only pseudo-bulk counts, rho estimates and DE
  tables. Corrected per-cell matrices are aggregated and discarded in the
  same process.

### Memory

Candidates are smaller than Tal1: 498-596k droplets (Tal1 674-688k),
20.6-47.1M raw non-zeros (Tal1 54-60M), and 3.2-6.5k clean cells (Tal1
13.5-14.8k).

- Loading a raw matrix plus the one-pass soup profile peaked at 1.4-3.4
  GiB per sample (04d).
- SoupX `adjustCounts()` scaled with cell non-zeros in Phase 3 (about 5
  GiB transient for 14.7k cells). About 2-3× fewer cells here, so SoupX
  should peak around 4-6 GiB per sample. This is an estimate, measured in
  the first pass.
- One sample per R process for simulation and for SoupX and DecontX, under
  the 10 GiB cap, with the memory poller.

### Runtime

- Raw load plus soup profile: 7-18 s per sample (04d).
- **Measured (seed 1, 2026-10-04):** all per-sample methods together
  (pseudo-bulk, OSCA profile, DecontX, SoupX marker-guided, SoupX
  automatic) take 99-227 s per sample, mean 177 s, peak 6.3 GiB; DecontX
  alone 60-90 s (04n). Scenario generation 20 s-3 min per group B sample
  (c = 1 slowest); 04k about 15-60 s per sample; DE for all methods and
  three scenarios about 3 min per seed.
- **Updated estimate for the remaining primary grid** (group A at f > 0
  reusing f0; seed 1 has f0, c1_f0.10 and c6_f0.10 done):
  - methods: seed 1, 5 more scenarios x 6 group B samples = 30 runs;
    seeds 2-5, f0 x 11 + 7 scenarios x group B (6, 5, 5, 6) = 44 + 154
    runs; 228 runs x ~3 min ≈ 11.5 h;
  - generation of seeds 2-5 (154 group B scenario files) ≈ 3 h, and 04k
    on them ≈ 3 h;
  - DE ≈ 0.5-1 h;
  - total ≈ 18-19 h of sequential runs, plus the sensitivity sets.

## 11. Scoring (per method, cell type, scenario, seed)

| Measure | Definition |
|---|---|
| False positives, class B | Class B genes called at FDR <= 0.05 (count and fraction of all class B genes), reported **with and without Hb genes** |
| False positives, all nulls | All non-planted genes called; observed FDP. Reported separately for class B, "C-pool, not planted" (moderately ambient-enriched nulls) and other nulls |
| Filtered genes | Per method: class B, null and planted genes removed by `filterByExpr` (or the method's own filter) |
| Real changes kept | Share of class A and class C genes called, by direction and |log2FC| |
| Calibration | Nominal FDR (0.01, 0.05, 0.10) vs observed FDP |
| Fold-change accuracy | Estimated vs planted log2FC for A and C; estimated log2FC for class B (truth 0) |
| Filter losses | Planted genes removed by a filter before testing (counted as not found) |
| Tool failures | Method × scenario × seed runs that failed (e.g. empty default soup range on any group B sample, section 7); the whole run fails, it is excluded from the averages above, and every average shows its number of failed seeds |
| Contamination estimate | Between-group difference only (below) |
| Count check | Corrected counts above original (explanatory, not pass/fail) |

### Primary results and how methods are compared (decided 2026-10-05, before any grid scoring)

- **Primary results:** (T1) class B false-positive **excess over the
  method's own f = 0 run, without Hb genes**, and (T2) **class C
  recovery**, each across f at **c = 6**. Everything else (c = 1, totals,
  with Hb, class A, FDP and calibration, fold-change accuracy, rho gap,
  filter losses, count check) is secondary.
- **Comparisons between methods are descriptive:** size, direction and
  consistency across seeds. No hypothesis tests between methods.
- **Seed summaries:** mean with [min-max] and n (seeds contributing);
  with n <= 2 the per-seed values are shown. SE is kept in the CSVs only:
  the 5 seeds share the same 11 samples (different splits), so an SE
  across seeds overstates precision.
- T1 also shows C-pool-unplanted and other-null FPs, to show the expected
  gradient (class B > C-pool unplanted > other nulls).
- Every main table is also given without the two known-exception
  scenario x seed cells (below).

### Sensitivity sets: headline statements and when they change (written 2026-10-06, before any sensitivity run)

- **Scope.** Each sensitivity set (section 4) is scored with the same
  tables as the primary grid; each method's class B excess is over its own
  f0 run within the set. The five statements below are judged at c = 6,
  f in {0.02, 0.05, 0.10, 0.20}, on the set's per-seed values.
- **Changed** = the stated ordering or direction reverses **in the seed
  mean and in at least 3 of the n contributing seeds**. Magnitude shifts
  that keep the ordering or direction do not count. Ties count as
  reversals.
- **Not assessable** at an f level with fewer than 3 contributing seeds
  (method failures); per-seed values are shown instead.
- Each statement is reported with its per-seed reversal count, so near
  misses (e.g. 2 of 5) are visible.
- "Without pool 24": seeds 1 and 3 (4 vs 4) are also shown separately,
  descriptively, not judged.
- SoupX soup ranges (section 4, set 3): each SoupX variant replaces the default-range
  SoupX result; the other methods are the primary results. The 0-10 UMI
  variant is judged only where it was run.

| # | Statement | Changed if, at any c = 6 level f > 0 | Primary grid (5 seeds) |
|---|---|---|---|
| S1 | Uncorrected class B FP excess (without Hb) rises with f | "None"'s excess at the higher of two consecutive f levels is <= that at the lower | 43 -> 155 -> 315 -> 364; rises in 5/5 at every step |
| S2 | Every correction removes nearly all of the uncorrected class B excess | a correction's excess is > 10% of "None"'s excess at the same f and seed **and** > 5 genes | largest per-seed ratio 3.1% (SoupX auto, seed 3, f 0.20: 11 / 351) |
| S3 | Both OSCA filters lose class C | a filter's class C recovery is >= that of the lowest non-filter method (none, subtraction, SoupX auto, SoupX marker-guided, DecontX) | filters <= 0.079 vs lowest non-filter >= 0.364 |
| S4 | (a) SoupX automatic keeps the most class C among corrections; (b) it keeps more than uncorrected at f >= 0.10 | (a) another correction's class C recovery is >= SoupX auto's; (b) SoupX auto <= "None" at f 0.10 or 0.20 | (a) 5/5 at every f; (b) 5/5 at both |
| S5 | OSCA subtraction and SoupX marker-guided over-correct class C fold change | their class C bias (per seed: median estimated - planted log2FC over kept genes; averaged over seeds) is >= 0 | subtraction -0.15 to -0.09 (< 0 in 5/5, 4/5 at f 0.10); marker-guided -0.17 to -0.13 (< 0 in 5/5, 4/5 at f 0.10 and 0.20) |

### Gene filtering: same denominators for every method

- `filterByExpr` runs on each method's own corrected pseudo-bulk data, so
  different methods test different genes. Correction can remove a class B
  gene's ambient counts and drop it below the filter.
- To keep FP rates comparable, **every class B and null gene is in the
  denominator for every method**. A gene a method filters out counts as
  **"not called (filtered)"**, not as missing.
- FP rate = called / all genes in the class, not called / tested.
- Each method also reports how many class B, null and planted genes it
  filtered, so "fewer FPs" can be separated into "removed the ambient
  signal and tested the gene" and "filtered the gene out".
- Planted genes that are filtered count as not found (filter losses
  above).

### Class B false positives against each method's own f = 0 baseline (agreed 2026-10-04)

- **Why.** Class B genes can already differ between the groups at f = 0:
  native contamination differs between samples (e.g. Hbb-bh1 in seed 3,
  surface ectoderm, called at f = 0 with no added soup; uncontaminated
  recovery, docs/decision_log.md, 2026-10-04).
- **Report, per method, scenario and seed:** total class B FPs at each f,
  and the **excess over the same method's f = 0 run on the same seed**
  (with and without Hb genes). Each method is compared with its own f = 0
  run, not with the uncorrected one, so a method's handling of native
  contamination is not credited or charged to the added soup.
- **f = 0 results per method are informative in themselves:** they show
  how each method treats native contamination differences between the
  groups (e.g. whether a correction removes Hbb-bh1 at f = 0).

### Hb genes are both class B and the methods' markers

- SoupX marker-guided and `ambientContribNegative` are given the Hb genes
  as the genes not expressed in the tested types. **Two Hb sets (decided
  2026-10-04):** the methods get `^Hb[ab]-` (8 genes), as in Phase 3, for
  comparability and because Hbq1a / Hbq1b add negligible counts; the
  reporting flag for class B FPs "with / without Hb" is wider, `^Hb[ab]-`
  plus Hbq1a and Hbq1b (10 genes; neither is class B in any type or seed,
  so the class B "without Hb" sets are the same under both). Those same Hb genes are 6-7
  of the 76-114 class B genes per type.
- These methods are told which genes are pure ambient RNA, which the
  others are not. Their class B FPs on Hb genes therefore partly reflect
  that knowledge.
- **Class B FPs are reported with and without the Hb genes,** for every
  method. The comparison between methods uses the "without Hb" figure.
- **Limitation (stated):** the marker-guided methods have an advantage on
  class B, because the lysed type's marker set (Hb) is known and
  supplied. In real data the right markers may be unknown or impure. The
  benchmark measures these methods with correct markers, a best case.

### Rho is scored on the between-group difference only (agreed 2026-10-03)

- The native ρ is unknown, so absolute rho is never scored.
- For methods that report a per-sample rho (SoupX, DecontX averaged over
  cells):
  - Δ̂(f) = mean ρ̂ in group B − mean ρ̂ in group A.
  - Score Δ̂(c, f) − Δ̂(0), from the same seed and split, against the
    planted gap: the mean over group B samples of the per-sample mean of
    f_c (1 − ρ_c) under that scenario's c (section 7).
  - Subtracting Δ̂(0) removes any native difference between the two
    groups' samples, including pool 24's 2 : 1 allocation.
- The planted gap is known exactly within each c, because the simulation
  defines ρ_c = c t_j / L_c. Reporting both c values shows how much the
  score depends on the unobserved native capture.
- This tests whether each estimate gets the group difference right. It
  cannot say which Phase 3 Tal1 KO value was true.
- OSCA methods report no rho and are not scored on this measure.
- **Pool 24 shown separately for the marker-guided rho gap (decided
  2026-10-04).** Pool 24's native soup has almost no Hb (0.15-0.21%), so
  SoupX marker-guided sees its native ambient only at about the c = 1
  level at f = 0 (rho 1.0-1.4x the implied native rho), while at f > 0 its
  estimate follows the scenario's total ambient c t (1 + k) / L. At c = 1
  the change matches the planted gap; at c = 6 it is ~3.4x too large for
  pool 24 (seed 1: 0.27 vs 0.077). The headline marker-guided gap
  therefore excludes pool 24 (both groups), and pool 24's per-sample
  changes are shown separately with this explanation, not averaged in.
  Per-sample changes vs planted gaps are reported for every rho method
  (docs/decision_log.md, 2026-10-04, 04o).

### Known exceptions in the simulation checks (written 2026-10-05)

- **When written.** This policy was written on 2026-10-05, **after both
  exceptions below were known but before any scoring** of the full grid
  (no DE run on seeds 2-5; the only scoring so far is seed 1's first pass
  on f0, c1_f0.10 and c6_f0.10, 2026-10-04, which neither exception
  touches). It is stated here so the report can say so.
- **Mechanism.** analysis/checks/04k_known_exceptions.csv lists each
  exception (seed, layer, sample, check, value, limit, reason, date). The
  04k summary reports a listed row as "KNOWN EXCEPTION" (never as PASS),
  and only if the listed check is the row's only failing component and
  its value equals the listed value; any other failure exits 1.
- **(a) Allowance.** A failed 04k row may be listed only if all hold:
  - the reproduce check on that layer and sample gives an identical file;
  - the failure is isolated: no pattern across the sample's other layers
    or across seeds for the same check;
  - its rate is plausible as chance given the number of tests of that
    check.
- **(b) Cap.** The two exceptions below are the cap. Any further
  exception, or a recurring failure (e.g. from a rerun or a
  regeneration), stops the work for a full investigation; it is not
  listed.
- **(c) Robustness.** DE needs every sample, so the excluded unit is the
  scenario x seed: **seed 3 from c1_f0.02** and **seed 5 from c1_f0.10**.
  At c1_f0.10 this affects "none" and DecontX only (the five default-range
  methods already fail in seed 5 there, sample 28). Every main table is
  reported with and without these two scenario x seed cells.
- **(d) Reporting.** The Phase 4 report lists both exceptions with the
  number of tests per check.

| # | Seed | Scenario | Sample | Check | Value | Limit | Tests of this check, seeds 1-5 |
|---|---|---|---|---|---|---|---|
| 1 | 3 | c1_f0.02 | 36 | Variance / mean of cell added totals | 1.0863 (z 4.28) | 1 +- 0.0808 (4 SE) | 196 group B scenario rows, one two-sided 4 SE test each |
| 2 | 5 | c1_f0.10 | 37 | Cell composition, max abs z over genes | 5.28 | 5.26 (family-wise 0.001 over 6,787 genes) | 196 rows (cells), plus 196 for non-cell droplets; each family-wise 0.001 |

- **Known limitation of the composition check:** its z is a normal
  approximation; for genes with low expected counts the binomial upper
  tail is heavier (exception 2: exact P 4.2e-07 vs normal 6.5e-08), so its
  real family-wise rate is somewhat above 0.001. Not changed after the
  failure; any future change is applied to all five seeds and both
  versions reported (docs/decision_log.md, 2026-10-05).
- Pre-specified var_z rule (chi-square of sum(var_z^2) over all 196 rows):
  218.5 on 196 df, p = 0.13, pass (docs/decision_log.md, 2026-10-05).

## 12. Open questions (summary)

**No open question remains.** The two items deferred to Step 4.3 are
settled (2026-10-04):

- **CellBender:** left out of the grid (GPU); optional one-off Colab run
  decided after the grid; stated as a limitation.
- **DecontX:** installed (celda 1.28.0, ambient-r:0.3) and timed (60-90 s
  per sample, peak 5.4 GiB); runtime in section 10 updated.

Decided 2026-10-03:

- **Contamination model:** one model, absolute per-droplet extra soup with
  native ρ = c × implied ρ.
  - c ∈ {1, 6}, with c = 1 only at f <= 0.10.
  - c = 6 comes from the Phase 3 SoupX estimates on Tal1 (a different
    dataset, no circularity).
  - k_j is set per sample for the target median-cell f, and applied to all
    non-cell barcodes, including the 1-10 UMI tail.
  - Rho is scored as the change from f = 0.
- **Pool 24:** stays in the primary set with c = 6 like every other sample
  (its peak is soup, 04h). It is reported separately, and "without pool
  24" (8 samples, `~ stage + group`) is a sensitivity set. Its three
  samples look like technical replicates of one suspension, so they are
  split across groups. Its allocation is recorded per seed and tested in
  the null.
- **Extra soup:** base soup per sample, from the empty-droplet peak window;
  erythroid profile pooled over all samples; lysed weight w = 0.5 fixed
  (not a design factor).
- **Splits:** group B side balanced across seeds (6-sample side in seeds
  1, 2, 5; 5-sample side in seeds 3, 4), changed in Step 4.2 before any
  method was run.
- **Scenarios:** f = 0.20 in the full grid only.
- **Classes:** class B is large enough at w = 0.5. Class C is drawn from
  3 <= r < 10 (up to 35 per type), with the stated limitation.
- **Disk:** store scenarios (about 40 GB), with seeds and draws recorded
  so they can be regenerated.

Agreed after the v3 review (3 October 2026, v4):

- Each cell's added total is Poisson(k_j c t_j).
- Sensitivity set 3 gives SoupX the peak window (0-10 UMIs as a second
  variant).
- The null pass rule is "any calls" in at most about 5% of runs.
- Gene filtering uses the same denominators for every method.
- Class B FPs are reported with and without Hb.
- Raw vs processed counts are checked in all 11 samples.
- **Soup-range rule:** a group B default range with fewer than 10,000
  barcodes or 100,000 UMIs means tool failure. A failure on any group B
  sample fails the whole method × scenario × seed, and every average shows
  its failed seeds. Degenerate runs are scored and flagged; scenarios are
  kept.
- Method comparisons on class B use the "without Hb" figure.

Stated limitations (for the report):

- Planted changes do not enter the ambient RNA (section 6).
- Thinning ignores the native ambient share of cell counts (section 6).
- Strongly ambient genes (r >= 10) with real changes are not tested
  (section 8).
- Tail barcodes get k_j × n extra soup although part of the tail may be
  cell-derived (section 7).
- No barcode-neighbour test of the tail was done (section 7).
- c brackets but does not identify the true native capture (section 7).
- Marker-guided methods (SoupX marker-guided, `ambientContribNegative`)
  are given the true lysed-type markers (Hb), which are also class B
  genes, a best case for them. Class B FPs are also reported without Hb
  (section 11).
- At high k the default soup ranges hold only the low-count tail plus
  added soup, and they are empty in one combination (section 7).
- "Without pool 24": the group effect rests on E8.25 and E8.5 only
  (section 4).
- All three correction tools (SoupX automatic, SoupX marker-guided,
  DecontX) are given the atlas cell types as clusters, i.e. the true cell
  identities; with clusters from the data, as in practice, they may do
  worse. Their results are best cases (section 9).
- CellBender is not in the grid (it needs a GPU at this data size); an
  optional one-off run may be added later (section 9).
