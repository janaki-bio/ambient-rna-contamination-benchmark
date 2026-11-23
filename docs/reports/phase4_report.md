# Phase 4: A Ground-Truth Benchmark of Ambient RNA Handling for Group Comparisons

7 October 2026

*Commit identifiers refer to the development repository, which is archived privately and available on request.*

*Updated 2026-10-21: section 6.5 (model-change check, 10 Oct), section 9 (Phase 4b addendum), and corrections after an external review.*

> **Reading this report.** A plain-language summary of all findings, with figures, is in [Key findings in full](../FINDINGS.md); terms are defined in the [glossary](../GLOSSARY.md). Labels used here:
>
> | Label | Meaning |
> | --- | --- |
> | Class A / B / C | Genes with a real change, not ambient (A); no change, strongly ambient (B); a real change, moderately ambient (C) |
> | f, c | Extra ambient RNA added to group B, as a share of a typical group B cell's counts (f); how much ambient RNA a cell picks up compared with an empty droplet (c) |
> | c6_f0.10 | A scenario: c = 6, f = 0.10. f0 means no added ambient RNA |
> | Hb | Hemoglobin genes |
> | Excess | False calls with added ambient RNA minus the same method's false calls without it |
> | T1, T2 | The two primary results, at c = 6: excess class B false positives (T1) and class C recovery (T2) |
> | S1–S5 | Statements tested in the sensitivity sets (section 6, Table 12) |
> | F1, E1, E2, M1a, M1b, M2, D1 | Phase 4b statements (section 9.2, Table 18) |
> | w_cell | In the mismatch test, the share of red-blood-cell RNA in the ambient RNA reaching cells; in empty droplets it is always 0.5. `mm_w0.25_c6_f0.10` is the mismatch scenario with w_cell = 0.25, c = 6, f = 0.10 |
> | Anchor set, scenario-truth set | The two ways of scoring the mismatch test: gene classes as in the main benchmark (anchor), or recomputed from the ambient RNA that actually reached the cells (scenario truth) |
> | Robust version | Every result recomputed without the known-exception files (section 3.2) |

## Abstract

When one group of samples carries more ambient RNA than the other, uncorrected group comparisons report many false differences. When the ambient RNA in empty droplets has the same composition as the ambient RNA entering the cells, every correction method tested in Phase 4 prevents most of them (FastCAR, tested later, did not), and the methods differ mainly in which real changes they keep. When the composition differs strongly, most corrections fail (section 9).

We built test data with a known answer from 11 mouse embryo samples: two fake groups, planted changes, and extra ambient RNA added to one group at five levels. Seven approaches were scored on the same pseudobulk test, over 5 random splits.

Without correction, about 1 in 8 strongly ambient genes looked changed at the lowest contamination level, and nearly all at the highest. Uneven contamination also created false *decreases*, in genes the ambient RNA lacks, because the added RNA dilutes the cells' own. Every correction kept strongly ambient false positives at 5 or fewer genes out of about 364, on average over the splits. The OSCA filters removed them too, but also discarded almost every planted change in moderately ambient-enriched genes (strongly ambient genes were never planted). At the highest contamination level they also missed the dilution false positives, so up to 80% of their remaining calls were false; at levels closer to real between-group gaps (2-5%), their false discovery proportion stayed at 4-8%.

Among the corrections, SoupX automatic kept the most real changes in ambient-like genes, but this ranking, and the over-correction seen with OSCA subtraction and SoupX marker-guided, changed when the sample pool with the most ambient RNA was reduced or removed (the change goes with the smaller sample set and is not shown to be caused by that pool). SoupX marker-guided produced a few extreme hemoglobin differences, including reversed signs. It also overestimated the contamination change several-fold in the samples whose ambient RNA lacks hemoglobin, the same situation as the Phase 3 knockouts.

The tools were given true cell types, true markers and contamination that matches their model, so these are best cases. How much ambient RNA cells capture relative to empty droplets is unknown; we bracketed it, and the question Phase 3 left open, which SoupX estimate is right, reduces to it.

**Addendum (October 2026, section 9).** Stress tests run after this report show that the corrections' success depends on the ambient RNA in empty droplets matching what entered the cells: under composition mismatch, SoupX, DecontX and OSCA subtraction leave most false positives when the mismatch is strong. Equal contamination can still produce false calls when samples' soups differ; FastCAR under-corrects at its documented settings; data-derived clusters do not hurt.

## 1. Introduction

Phase 4 is the benchmark the earlier phases prepared for: data with a known answer, where one group of samples carries more ambient RNA than the other, and seven ways of handling it scored against that answer.

The Phase 0 review ([report](phase0_report.md)) found no study (in a targeted, not systematic, search) combining planted differences, sample-level (pseudobulk) comparisons, deliberately uneven contamination, a comparison of correction tools with OSCA filters, and measured error rates. Phases 2 and 3 ([report](phase2-3_report.md)) checked the pipeline on the Tal1 chimera data and left two questions open:

- SoupX's two contamination estimates disagreed about which group was more contaminated. Which was right?
- SoupX automatic made the hemoglobin false positive stronger. Is that a general property of the tool, or of that dataset?

The benchmark answers the four research questions set in Phase 0:

| # | Question | Phase 0 expectation |
| --- | --- | --- |
| Q1 | How much does uneven contamination distort group comparisons if nothing is corrected? | False positives rise with the contamination gap |
| Q2 | Do OSCA-style filters remove false positives without discarding real changes? | They remove false positives but may discard real changes in ambient-like genes |
| Q3 | Which correction tools keep real changes while removing false ones? | Under-correction leaves false positives; over-correction loses real changes |
| Q4 | Can correction itself create new false differences? | Possibly, as subtraction distorts the data |

**What Phase 4 can and cannot answer.** This is a real-data perturbation benchmark: the planted effects and the added contamination are known, while native differences between samples and native contamination are not. Error rates are measured against the planted truth. The price is that the data follow the simulation's assumptions: added ambient RNA in cells has the same composition as in empty droplets, and the tools are given the true cell types and, for two of them, the true marker genes. The results are therefore best cases for the tools. They show what each method does when its assumptions hold, which is a different question from what it does on real data where they may not. Section 7 returns to this, because it is the key to reading Phase 3 alongside Phase 4.

All method comparisons are descriptive. With 5 seeds sharing the same 11 samples, no statistical test between methods was planned or run.

## 2. Design

The benchmark takes 11 real samples with no condition difference, splits them into two fake groups, plants known changes, adds extra ambient RNA to one group, and scores seven methods on the same pseudobulk test. Full details are in `docs/phase4_design.md` (v4, agreed 3 October 2026).

### 2.1 Base data

The base is the mouse gastrulation atlas (MouseGastrulationData 1.26.0), stages E8.0, E8.25 and E8.5: 11 wild-type samples. The artificial group assignment defines no original treatment contrast: planted effects define the intended condition signal, while native sample variation remains. It was the only pooled set with several well-populated cell types in every sample.

**Table 1. Base samples.** t\_j is the typical empty-droplet count, taken as the median inside the sample's empty-droplet peak.

| Sample | Stage | Pool | Batch | Clean cells | t\_j (UMIs) | Median cell library |
| --- | --- | --- | --- | --- | --- | --- |
| 16 | E8.0 | 13 | 2 | 4,479 | 23 | 12,543 |
| 33 | E8.0 | **24** | 3 | 4,193 | **516** | 13,711 |
| 34 | E8.0 | **24** | 3 | 4,098 | **575** | 15,066 |
| 35 | E8.0 | **24** | 3 | 3,911 | **588** | 14,793 |
| 24 | E8.25 | 19 | 2 | 5,717 | 29 | 13,132 |
| 25 | E8.25 | 19 | 2 | 6,244 | 36 | 13,436 |
| 28 | E8.25 | 21 | 2 | 3,974 | 20 | 21,250 |
| 17 | E8.5 | 14 | 2 | 3,611 | 43 | 14,924 |
| 29 | E8.5 | 22 | 3 | 6,460 | 120 | 17,443 |
| 36 | E8.5 | 25 | 3 | 3,652 | 79 | 15,756 |
| 37 | E8.5 | 26 | 3 | 3,186 | 45 | 16,261 |

**Pool 24 stands out.** Samples 33-35 look like three channels of one cell suspension, and carry 10-40 times more ambient RNA per empty droplet than the others. Check 04h showed their empty-droplet peak is genuine ambient RNA, not cell debris, so pool 24 stays in the primary set and is reported separately where it matters.

### 2.2 Fake groups

Each of 5 seeds draws one of the 36 splits (5 vs 6 samples) that are balanced on stage and sequencing batch, with pools 19 and 24 split across groups. Group B, the side that receives extra contamination, is on the 6-sample side in seeds 1, 2 and 5 and the 5-sample side in seeds 3 and 4. Pool 24 always splits 2 : 1; group B holds two of its samples in seeds 1 and 4 and one in seeds 2, 3 and 5.

The DE model is `~ stage + batch + group` on pseudobulk counts per sample and cell type (6 residual df), tested with edgeR's quasi-likelihood test (`legacy = FALSE`) at FDR 0.05, identically for every method.

### 2.3 Planted changes and gene classes

Changes are planted by binomial thinning of real counts in four tested cell types (paraxial mesoderm, surface ectoderm, mesenchyme, pharyngeal mesoderm), at |log2FC| 0.5, 1 or 2, half up and half down. Erythroid cells are the lysed type: their RNA makes up half of the added soup, and they are never tested.

Genes are classed by r, the ratio of a gene's share in group B's extra soup to its share in the tested type.

**Table 2. Gene classes** (per seed, summed over the four tested types).

| Class | Rule | Planted? | Genes per seed | Correct outcome |
| --- | --- | --- | --- | --- |
| A | r <= 1, expressed | Yes | 400 planted | Found |
| C | 3 <= r < 10, expressed | Yes | 140 planted | Found |
| B | r >= 10, enough added soup to matter | No | 378-409 (351-382 without Hb) | Not called |
| C-pool, not planted | 3 <= r < 10, not drawn | No | 49-66 | Not called |
| Other null | Everything else | No | about 117,000 | Not called |

Class B is the classic false positive: a gene common in the extra soup that looks higher in group B. Class C is the hard case: a real change in a gene that also looks ambient. Strongly ambient genes (r >= 10) were never planted, so the benchmark does not test real changes in those.

### 2.4 Contamination model

Group B samples gain extra ambient RNA with profile q\_j = 0.5 × the sample's own soup + 0.5 × a pooled erythroid profile. Ambient RNA is raised by a factor k\_j per sample:

- each empty droplet with n UMIs gains k\_j × n UMIs;
- each cell gains Poisson(k\_j × c × t\_j) UMIs.

k\_j is set so the median group B cell's added fraction equals the target f. **c is how much ambient RNA a cell captures relative to an empty droplet**, which no one can measure in real data. Two values bracket the plausible range:

- **c = 1** (equal capture) is a lower bound. It matches SoupX's marker-guided estimate on the Tal1 knockouts.
- **c = 6** matches the median Phase 3 SoupX estimates on Tal1, a different dataset, so the simulation is not built from any tool's output on these samples.

The grid is f in {0, 0.02, 0.05, 0.10, 0.20}, with c = 1 only up to f = 0.10 (beyond that, empty droplets would reach the size of the smallest cells): 8 scenarios × 5 seeds = 40 scenario-seeds.

### 2.5 Methods

Every method feeds the same pseudobulk test. Table 3 shows what each method is given, because several inputs are best cases.

**Table 3. Methods.**

| Method | What it does | Given |
| --- | --- | --- |
| None | Baseline | – |
| OSCA 10% filter | Removes genes whose ambient share could exceed 10% (after DE) | Default soup range (<= 100 UMIs) |
| OSCA control genes | Ambient share estimated from known non-expressed genes, then filtered (after DE) | Default range; true Hb markers |
| OSCA subtraction | Subtracts the ambient profile (droplets ≤ 100 UMIs), scaled so that all Hb counts in the cell type's pseudobulk are treated as ambient | Default range |
| SoupX automatic | Corrects each cell with its own contamination estimate | Default range (< 100 UMIs); true cell types as clusters |
| SoupX marker-guided | As above, estimate from Hb genes | Default range; true cell types; true Hb markers |
| DecontX | Bayesian per-cell decontamination | All empty droplets; true cell types |

CellBender is not included: it needs a GPU at this data size. FastCAR, designed for condition-level DE, is not included either; it was tested later, in Phase 4b (section 9).

### 2.6 Scoring

Two results were named primary before any grid scoring (5 October), both at c = 6:

- **T1:** class B false positives, as the excess over the same method's own f = 0 run, without Hb genes.
- **T2:** class C recovery (planted genes called with the right sign).

Everything else is secondary. Seeds are summarised as mean \[min, max\]. A gene a method filters out counts as "not called", so every method has the same denominators. Contamination estimates (rho) are scored only as the change in the between-group difference from f = 0, since the native level is unknown. If a tool's default soup range empties in any group B sample, the whole method × scenario × seed is recorded as a failure and kept out of averages, with the count shown.

**The f = 0 reference.** Removing exactly the added counts returns the f = 0 data, so each seed's f = 0 run is an oracle for the added contamination. It is not an ambient-free dataset or a ceiling on power: native contamination remains, and a method could in principle recover more by also removing some of it. Two comparisons are kept apart: each method against its own f = 0 run (sensitivity to the added contamination), and each method against uncorrected DE at f = 0 (performance relative to the data without added contamination).

### 2.7 What was decided when

The design was fixed on 3 October; 39 later decisions are logged with what had been seen at the time. The ones that bear on how far the results can be trusted:

**Table 4. Key decisions relative to the data.**

| Date | Decision | Seen at that point |
| --- | --- | --- |
| 3 Oct | Group B side balanced across seeds | Seed plans only (all five had put B on the 6-sample side) |
| 4 Oct | Planting direction crossed with fold change | No method run |
| 4 Oct | Recovery pass criteria | Null result only |
| 4 Oct | Class B scored as excess over each method's own f = 0 | Recovery run (a native Hb call at f = 0) |
| 4 Oct | Tools given the true cell types; CellBender left out | Seed 1 first pass |
| 5 Oct | Two failed simulation checks kept as known exceptions, with a cap | Both failures; no grid scores |
| 5 Oct | Primary results T1 and T2 named | No grid scores beyond seed 1's first pass |
| 6 Oct | Sensitivity statements S1-S5 and the "changed" rule | Primary results; no sensitivity run |
| 6 Oct | S4b and S5 reported as pre-specified "changed" | Two sensitivity sets' verdicts |
| 7 Oct | Marker-guided under-correction at c = 1 reported, not used to change verdicts | All results |

The sensitivity statements were written after the primary results were known, so their thresholds refer to those results; they were written before any sensitivity set was run.

## 3. Validation

The simulation did what it was designed to do, and the pseudobulk test behaves correctly on clean data: the null scenario passed, recovery passed all five criteria, and 2 of 196 contaminated sample files failed one simulation check each, both kept as declared exceptions.

### 3.1 Raw data

In all 11 samples, the raw droplet counts for cells were identical to the processed counts (check 04j: largest difference 0).

### 3.2 Simulation checks and the two known exceptions

Check 04k tested every simulated file against the plan: 196 contaminated group B files, 189 uncontaminated group A files, the 55 planted layers, 12 regeneration tests and 10 loader tests. Every check passed in every file except two:

**Table 5. Known exceptions.**

| Seed | Scenario | Sample | Check | Value | Limit | Tests of this check |
| --- | --- | --- | --- | --- | --- | --- |
| 3 | c = 1, f = 0.02 | 36 | Variance / mean of cell added totals | 1.086 (z 4.28) | 1 ± 0.081 (4 SE) | 196 |
| 5 | c = 1, f = 0.10 | 37 | Cell composition, largest \|z\| over 6,787 genes | 5.28 | 5.26 (family-wise 0.001) | 196 on cells + 196 on empty droplets |

Both files regenerate identically, neither failure recurs in the sample's other scenarios or in other seeds, and the aggregate variance test passes (below). The composition failure is plausible as chance: at a family-wise rate of 0.001, one failure in about 392 composition tests has a probability of about 0.32. The variance failure is less so: simulating the actual statistic, the largest of 196 such values reaches z ≥ 4.28 with probability 0.004 (post hoc; 95% CI 0.003-0.005). It was kept because it regenerates identically, is isolated and affects only c = 1, where the robust version changes no conclusion. The composition failure also reflects a known weakness of its check: its normal approximation understates the tail for low-count genes, and under the exact binomial test this file would pass. The check was not changed after the failure.

The policy for these exceptions was written on 5 October, after both were seen but before any grid scoring. It caps the exceptions at these two and requires every main table to be reported without the two affected scenario-seeds. That robust version changes only c = 1 values, by at most one gene (for example, SoupX automatic class B excess at c = 1, f = 0.02 goes from 4.6 to 4.0), and changes no conclusion.

A rule set after the first exception tested the variance check across all files: the sum of squared z over 196 files was 218.5 on 196 df (p = 0.13), below the threshold for investigation (p < 0.01).

### 3.3 Null scenario

With no added contamination and no planted changes, 1 of 40 runs produced any call (10 of the 36 splits, including the 5 seeds' splits, × 4 cell types) at FDR 0.05 (pass rule: at most 2). The single call, Acta1 in surface ectoderm, was not ambient-enriched (r = 0.57). P-value histograms were close to uniform and slightly conservative (0.042-0.047 of p-values below 0.05 per cell type).

Pool 24's native ambient RNA, 10-40 times that of other samples per empty droplet, did not on its own create false positives: no call went up in the group holding two pool 24 samples.

### 3.4 Recovery without contamination

With planted changes and no added contamination, the uncorrected test met every criterion agreed before the run.

**Table 6. Recovery criteria** (5 seeds × 4 cell types).

| Criterion | Rule | Result | Verdict |
| --- | --- | --- | --- |
| Mean false discovery proportion | <= 0.05 | 0.033 | Pass |
| Recovery rises with fold change | 0.5 < 1 < 2 in every type | 0.38-0.50 < 0.94-0.96 < 0.995-1.00 | Pass |
| Recovery at \|log2FC\| 2 | >= 0.80 | 0.995-1.00 | Pass |
| Largest median fold-change bias | <= 0.10 log2 | 0.025 | Pass |
| Planted genes called with the wrong sign | 0 | 0 | Pass |

The 75 false calls among 2,224 are non-planted genes called with no contamination added: native differences between the split groups or ordinary chance discoveries, at a rate below nominal (0.033). Their origin was not investigated further. These form the f = 0 baseline that each method's class B excess is measured against.

## 4. Primary results (c = 6)

Uneven contamination makes uncorrected DE call nearly every class B gene, and every method that handles ambient RNA prevents this. The methods differ instead in how many real changes in ambient-enriched genes (class C) they keep.

### 4.1 T1: class B false positives

<p align="center"><img src="../figures/fig_false_positives.svg" alt="Excess class B false positives against f at c = 6: no correction rises to about 364, FastCAR to about 240, the four corrections stay at 5 or fewer, and the OSCA filters at 0." width="700"></p>

*Excess class B false positives (without Hb) against f at c = 6, mean over seeds 1-5. The four corrections are drawn as one band; FastCAR, tested later (section 9), is included for comparison. Section 8 lists the script behind the full chart (F1).*

Without correction, 43 of about 364 class B genes are called at f = 0.02, and essentially all of them at f = 0.20. Every correction stays at 5 or fewer at every level; the highest is SoupX automatic at f = 0.20 (4.6, one seed reaching 11). The OSCA filters score 0 by construction, because they remove these genes before they can be called.

The false positives follow ambient enrichment, as expected. At f = 0.10, uncorrected DE calls 87% of class B genes, 44% of moderately enriched unplanted genes (3 <= r < 10) and 0.07% of other nulls. The corrections stay at their f = 0 rates in all three groups. A zero in this figure does not mean a method makes no false positives: section 5.1 shows the OSCA filters do, among genes this figure does not count. Hb genes are also excluded from T1, as specified, which hides SoupX marker-guided's extreme Hb fold changes (section 5.6).

### 4.2 T2: class C recovery

<p align="center"><img src="../figures/report/phase4_F2_recovery.png" alt="F2: share of planted genes recovered against the extra ambient fraction f, at c = 1 and c = 6, for class A (top) and class C (bottom). Class A stays near 0.8 for every method except the two OSCA filters, which fall as f rises. In class C, SoupX automatic declines slowly, subtraction, marker-guided SoupX and DecontX sit near 0.43-0.52, and the filters keep almost nothing from f = 0.05." width="760"></p>

*F2. Recovery of planted changes against f: class A (top) and class C (bottom), at c = 1 and c = 6. Lines are seed means; small points are single seeds. Table 7 below gives class C by direction.*

Some methods lose class C before any contamination is added. At f = 0, DecontX keeps 0.52 against the uncorrected 0.77, OSCA subtraction keeps 0.64, and the OSCA 10% and control-gene filters keep 0.21 and 0.12. These genes look ambient in the native data, so the filters remove them.

As f rises, the methods split three ways:

- **SoupX automatic** declines slowly, from 0.73 at f = 0.02 to 0.58 at f = 0.20. It is level with uncorrected at f = 0.05 (0.72 vs 0.70) and clearly above it from f = 0.10.
- **OSCA subtraction, SoupX marker-guided and DecontX** sit at 0.43-0.52 throughout. Marker-guided drops to that level already at f = 0.02 (from 0.75 at f = 0), which section 5.3 links to over-correction; subtraction was already lower at f = 0 (0.64), so only part of its drop comes with contamination.
- **Both OSCA filters** keep almost nothing from f = 0.05 on.

**Direction matters.** Ambient RNA inflates changes that go up in group B and masks those that go down, and the overall recovery hides this.

**Table 7. Class C recovery by direction**, c = 6 (filters omitted: 0.00-0.08 throughout).

| Method | Up in B, f 0.02 | Up in B, f 0.20 | Down in B, f 0.02 | Down in B, f 0.20 |
| --- | --- | --- | --- | --- |
| None | 0.86 | 1.00 | 0.63 | 0.00 |
| SoupX automatic | 0.74 | 0.70 | 0.73 | 0.46 |
| OSCA subtraction | 0.47 | 0.49 | 0.47 | 0.43 |
| SoupX marker-guided | 0.47 | 0.48 | 0.48 | 0.39 |
| DecontX | 0.55 | 0.59 | 0.49 | 0.32 |

Uncorrected, every "up" change is found at f = 0.20 and every "down" change is lost; its 0.51 overall is two errors averaging out. DecontX shows the same pattern in milder form (up rising, down falling), the signature of under-correction. Even SoupX automatic loses half the "down" changes at f = 0.20.

The ranking in this figure is the least robust primary finding: section 6 shows SoupX automatic's lead over uncorrected DE at f = 0.20 disappears in both 8-sample sets, and its lead over the other corrections disappears without pool 24. Those changes go with the smaller sample sets and are not shown to be caused by pool 24 (section 6.5).

## 5. Secondary results

The secondary results show where the clean primary picture breaks: the OSCA filters fail to control false discoveries at high contamination, every correction biases fold changes in a consistent direction, and SoupX marker-guided misfires on its own marker genes. Values are at c = 6 unless stated. Results marked *post hoc* were computed for this report from saved outputs and are descriptive.

### 5.1 False discoveries beyond class B: dilution

Corrections keep the false discovery proportion (FDP) at nominal levels everywhere; the OSCA filters do not at f = 0.20.

**Table 8. Observed FDP at FDR 0.05** (seed mean; nominal 0.05).

| Method | f = 0 | 0.02 | 0.05 | 0.10 | 0.20 |
| --- | --- | --- | --- | --- | --- |
| None | 0.033 | 0.140 | 0.318 | 0.520 | 0.749 |
| OSCA 10% filter | 0.036 | 0.042 | 0.060 | 0.121 | 0.741 |
| OSCA control genes | 0.040 | 0.055 | 0.082 | 0.155 | 0.801 |
| OSCA subtraction | 0.032 | 0.026 | 0.028 | 0.024 | 0.023 |
| SoupX automatic | 0.032 | 0.027 | 0.030 | 0.030 | 0.038 |
| SoupX marker-guided | 0.031 | 0.022 | 0.023 | 0.030 | 0.035 |
| DecontX | 0.027 | 0.028 | 0.030 | 0.028 | 0.030 |

<p align="center"><img src="../figures/fig_fdp.svg" alt="Line chart: the share of reported genes that are false rises to 75% for no correction and to 74-80% for the OSCA filters at 20% extra soup, while four corrections stay at 2-4%." width="680"></p>

*Observed FDP at FDR 0.05 against f at c = 6 (the values in Table 8).*

The filters' false calls at f = 0.20 are ordinary genes that are *less* common in the soup than in the cells (r < 1), mostly called down in group B (*post hoc*). They come from dilution: the added soup takes up part of each group B cell's library, so genes the soup lacks make up a smaller share. The design's own formula predicts this, since a gene's expected group B / group A ratio is (1 − f) + f × r, about 0.8 (−0.32 log2) for r = 0 at f = 0.20 before normalisation. TMM normalisation moves this by only about 0.03 log2 here: observed shifts after TMM are −0.25 to −0.28 for genes nearly absent from the soup (r < 0.1) and about −0.06 averaged over all r < 1 genes, matching the TMM-adjusted expectation within 0.007 (post hoc, seed 1). A filter that removes ambient-like genes cannot remove these, because nothing about them looks ambient.

**Table 9. False calls by kind at f = 0.20** (*post hoc*; seed mean, four cell types).

| Kind of false call | None | OSCA 10% filter | OSCA control genes |
| --- | --- | --- | --- |
| Class B and Hb | 392 | 0 | 0 |
| Other ambient-enriched (r >= 1) | 624 | 0.2 | 0 |
| Not ambient-enriched (r < 1) | 190 | 165 | 150 |
| Planted, wrong sign | 24 | 0 | 0 |
| **All false calls / all calls** | **1,230 / 1,632** | **165 / 214** | **150 / 182** |

Uncorrected DE makes about 1,230 false calls at f = 0.20, only 364 of them class B. So T1 counts less than a third of the false positives that uneven contamination causes. The filters remove the ambient-enriched ones but also 470-492 of the 540 planted genes (section 5.2), so the 150-165 dilution calls that remain make up 77-82% of what is left (ratio of seed-mean totals; the seed-mean FDP in Table 8 is 0.74 and 0.80). At f = 0.10 the same pattern is smaller (19 and 16 dilution calls; FDP 0.12 and 0.16).

The corrections avoid this because they remove the added counts rather than the genes: their rate of false calls among other null genes stays at the f = 0 level (about 0.0001) at every f, against 0.0066 for uncorrected DE at f = 0.20.

### 5.2 Class A recovery and filter losses

Corrections keep 0.74-0.81 of class A at every f, close to uncorrected (0.80-0.83). The filters do not: the 10% filter keeps 0.43 at f = 0.10 and 0.12 at f = 0.20, and the control-gene filter 0.22 and 0.08. At f = 0.20 they remove 470 and 492 planted genes before testing, because once the soup is large enough, almost every gene's ambient share can exceed 10%.

Uncorrected class A recovery rises slightly with f (0.80 to 0.83), probably because dilution helps planted "down" changes. DecontX's expression filter removes 13-21 planted genes per seed even at f = 0, which accounts for part of its lower class C recovery.

### 5.3 Fold-change accuracy

Every correction biases class C fold changes, in a direction that depends on the method.

**Table 10. Class C fold-change bias** (median estimated − planted log2FC over kept genes; seed mean \[min, max\]).

| Method | f = 0.02 | f = 0.20 |
| --- | --- | --- |
| None | +0.16 \[+0.12, +0.19\] | +0.99 \[+0.95, +1.02\] |
| SoupX automatic | +0.02 \[−0.04, +0.06\] | +0.10 \[+0.02, +0.14\] |
| DecontX | +0.09 \[−0.07, +0.16\] | +0.26 \[+0.15, +0.34\] |
| OSCA subtraction | −0.15 \[−0.37, −0.07\] | −0.09 \[−0.28, 0.00\] |
| SoupX marker-guided | −0.17 \[−0.44, −0.07\] | −0.13 \[−0.39, +0.02\] |

Positive bias means ambient RNA still inflates the estimate (under-correction); negative means too much was removed (over-correction). SoupX automatic is closest to the truth. DecontX under-corrects increasingly with f, consistent with its direction pattern in Table 7. Subtraction and marker-guided over-correct, most strongly in seeds 1 and 4, the two where group B holds two pool 24 samples (seed 4: −0.37 and −0.44 at f = 0.02). Section 6 shows this over-correction follows pool 24.

<p align="center"><img src="../figures/report/phase4_F5_fold_change_bias.png" alt="F5: median class C fold-change bias against f at c = 1 and c = 6. No correction rises to about +1 log2 at f = 0.20; DecontX rises to about +0.26; SoupX automatic stays near 0; subtraction and marker-guided SoupX sit below 0 at c = 6. The lower panels repeat the corrections without None on their own scale." width="760"></p>

*F5. Class C fold-change bias (median estimated minus planted log2FC, kept genes) against f. Positive means under-correction, negative means over-correction. The lower panels show the corrections without None on their own scale (values in Table 10).*

### 5.4 Contamination estimates (rho)

SoupX automatic recovers the planted between-group gap at both c values; DecontX does so at c = 6 but underestimates it at c = 1; SoupX marker-guided underestimates it everywhere outside pool 24.

**Table 11. Error in the estimated rho gap** (estimated change in group difference from f = 0, minus planted; seed mean, with the error as a share of the planted gap).

| Method | c = 6, f 0.02 | c = 6, f 0.20 | c = 1, f 0.02 | c = 1, f 0.10 |
| --- | --- | --- | --- | --- |
| Planted gap (all samples) | 0.020 | 0.192 | 0.021 | 0.105 |
| SoupX automatic | +0.003 (+15%) | 0.000 (0%) | 0.000 (0%) | −0.006 (−6%; 2 seeds) |
| DecontX | +0.003 (+15%) | −0.007 (−4%) | −0.011 (−52%) | −0.018 (−17%) |
| SoupX marker-guided, without pool 24 | −0.010 (−48%) | −0.021 (−10%) | −0.019 (−86%) | −0.026 (−25%; 2 seeds) |

Marker-guided errors are against the planted gap without pool 24 (0.021-0.205 at c = 6; 0.022-0.106 at c = 1).

**Pool 24 is reported separately for the marker-guided estimate.** In pool 24 group B samples, its rho change overshoots the planted value by +0.17 to +0.22 at every c = 6 level, but is within ±0.016 at c = 1. The overshoot is about 5 times pool 24's implied native rho (0.038), the extra native ambient RNA that c = 6 assigns to cells. Pool 24's native soup has almost no Hb, so at f = 0 the marker-guided estimate sees only the c = 1 level of native ambient RNA (1.0-1.4 times the implied value). Once Hb-rich soup is added, it measures the whole c = 6 level, and the jump appears as part of the change (check 04o).

<p align="center"><img src="../figures/report/phase4_F6_contamination_estimates.png" alt="F6: estimated change in the between-group contamination gap against the planted gap, one point per seed and scenario, for SoupX automatic, SoupX marker-guided without pool 24, and DecontX; points lie close to the diagonal, marker-guided slightly below. Bottom: marker-guided SoupX in pool 24 group B samples overshoots the planted gap by about 0.2 at c = 6 and is close at c = 1." width="760"></p>

*F6. Estimated change in the between-group contamination gap against the planted gap (dashed line: estimate equals planted). Bottom: marker-guided SoupX in pool 24 group B samples, shown separately (values in Table 11 and the text above).*

**What the tools say about native contamination.** At f = 0, outside pool 24, the tools' rho is a median 7.2 (SoupX automatic), 10.9 (marker-guided) and 17.8 (DecontX) times the implied native rho, but only 1.1-3.6 times in pool 24. SoupX automatic returns 0.016-0.027 in every sample outside pool 24, although the implied native rho ranges sevenfold (0.0009-0.0069), so its native estimate barely follows the data at these low levels. Section 7.3 discusses what this means for c.

### 5.5 Results at c = 1 and tool failures

At c = 1 the uncorrected results are almost the same as at c = 6 (class B excess 43, 157, 312 at f = 0.02, 0.05, 0.10), because f fixes the median cell's added fraction. The corrections differ in two ways:

- **Slightly more class B false positives:** SoupX automatic 4.6-6.0, DecontX 2.2-5.0, subtraction 1.5-3.2, marker-guided 1.4-2.0 (all <= 1.6 at c = 6, f <= 0.10).
- **No over-correction:** subtraction and marker-guided keep 0.66-0.73 of class C (0.45-0.50 at c = 6), with small positive biases (+0.06 to +0.14); SoupX automatic is slightly negative (−0.04 to −0.09). DecontX's FDP reaches 0.060 at f = 0.10.

At c = 1, f = 0.10, sample 28's default soup range is completely empty when it is in group B (seeds 1, 2 and 5): every empty droplet gains about 118 times its own count (k = 118), so even a barcode with a single UMI ends above 100, and its typical empty droplet grows from 20 to about 2,400 UMIs. All five default-range methods (both OSCA filters, OSCA subtraction, both SoupX modes) fail there, 15 runs in total, and their results for that scenario rest on seeds 3 and 4. Compared on those two seeds only (post hoc), class C recovery is None 0.60, OSCA subtraction 0.66, SoupX automatic 0.69, marker-guided 0.69, DecontX 0.60, and FastCAR primary 0.31. None and DecontX run in all seeds. Section 6 shows SoupX succeeds there when given the true empty-droplet window.

### 5.6 Correction on marker genes

SoupX marker-guided produces the largest Hb fold changes of any method, in the genes it is told are pure ambient RNA (*post hoc*). Uncorrected DE calls Hb genes up in group B in 60-141 gene × type × seed rows. Most corrections remove that difference by pushing Hb below the expression filter: only 0-64 of 200 rows are still tested.

Among the few Hb genes still tested, SoupX marker-guided widened the uncorrected difference and still called it in 1-4 rows per contamination level, with sign flips in 1-2. Two genes drive this:

- **Hbb-bh1 in mesenchyme** flips from about +3 to +5 (up in group B) to about −10 (down), and is called in seeds 1 and 2 (for example seed 1, f = 0.05: +3.0 to −10.4, FDR 2 × 10⁻⁶).
- **Hba-a1 and Hba-a2 in paraxial mesoderm** widen from +6.5 to +21 and +19 in seed 2 at f = 0.20, called at FDR 0.03.

No other correction does this at c = 6: OSCA subtraction widens 0-1 rows, DecontX none, and SoupX automatic 5-11 rows without any call. At f = 0, however, SoupX automatic widened the small native Hb differences in 57 of 64 tested rows (median |log2FC| 0.33 to 0.78; one call), which is the direction Phase 3 saw on real data.

T1 excludes Hb genes, as specified before any run, so none of this shows in Section 4. The exclusion was meant to avoid crediting the marker-guided methods for knowing the markers; here it also hides a cost. The mechanism is not established. Extreme log fold changes of this size usually mean one group's counts were pushed to near zero, which fits a rho estimate that exceeds a sample's actual Hb content, but the affected seeds do not line up cleanly with pool 24's allocation.

### 5.7 Count check

SoupX automatic and DecontX never produced a corrected count above the input, in any of the 251 scored sample × scenario × seed units (SoupX automatic checked in 248, as it failed in 3). The other methods were not checked.

## 6. Sensitivity sets

Three of the five headline statements hold in every sensitivity set; the two about which correction keeps the most class C, and about over-correction, change when pool 24 is reduced or removed.

Each set changed one part of the analysis: the test (edgeR legacy), the soup range (the two SoupX variants), or the sample set, which also forced a simpler model (section 6.5). Five statements, written on 6 October before any set was run, were judged at c = 6 and f > 0. A statement counts as **changed** if its ordering or direction reverses in the seed mean *and* in at least 3 of the contributing seeds; with fewer than 3 seeds it is not assessable.

**Table 12. Sensitivity verdicts.** Brackets give the most seeds reversed in any check of that statement, so near misses are visible.

| Statement | edgeR legacy | One sample per pool | Without pool 24 | SoupX peak window | SoupX 0-10 UMIs |
| --- | --- | --- | --- | --- | --- |
| S1 Uncorrected class B excess rises with f | Holds (0) | Holds (0) | Holds (0) | Holds (0) | Holds (0) |
| S2 Every correction removes nearly all of it | Holds (0) | Holds (0) | Holds (1) | Holds (0) | Holds (0); 18 of 24 checks assessable |
| S3 Both OSCA filters lose class C | Holds (0) | Holds (0) | Holds (0) | Holds (0) | Holds (0) |
| S4a SoupX automatic keeps the most class C among corrections | Holds (0) | Holds (3) | **Changed** at f 0.20 (5) | Holds (0) | Holds (0); 5 of 20 assessable |
| S4b SoupX automatic keeps more class C than uncorrected at f >= 0.10 | Holds (3) | **Changed** at f 0.20 (3) | **Changed** at f 0.20 (4) | Holds (0) | Not assessable |
| S5 Subtraction and marker-guided over-correct class C | Holds (1) | **Changed** (4) | **Changed** (5) | Holds (3) | Holds (1); 5 of 8 assessable |

The robust version (without the two known-exception scenario-seeds) gives identical verdicts in every set.

### 6.1 The four sets

**edgeR legacy test.** Using edgeR's older quasi-likelihood method, which reproduced the OSCA book in Phase 2, changes no verdict.

**One sample per pool (8 samples, 4 vs 4).** Keeping one sample from each of pools 19 and 24 removes the replicate structure. SoupX automatic's class C advantage over uncorrected disappears at f = 0.20 (0.48 vs 0.50), and the over-correction by subtraction and marker-guided turns into a small under-correction in most seeds (seed-mean bias +0.01 to +0.07).

**Without pool 24 (8 samples).** Dropping samples 33-35 removes the sample with the most native ambient RNA. At f = 0.20, marker-guided (0.51) and subtraction (0.49) now keep more class C than SoupX automatic (0.48), which also falls below uncorrected (0.50). Subtraction and marker-guided under-correct at every f (bias +0.09 to +0.15). In this set the group effect rests on E8.25 and E8.5 only, and three of five seeds are unbalanced (5 vs 3).

**SoupX with the true empty-droplet window.** Check 04r found that the rule used to locate the empty-droplet peak misplaces it on contaminated data in 64 of 77 sample × scenario cases, so group B was given the true window (native window × (1 + k\_j)). No user could compute this; it is a best case. SoupX automatic barely changes. Marker-guided's over-correction largely goes (class C bias about −0.02, still negative in the two seeds with two pool 24 samples in group B), and its pool 24 overshoot shrinks but remains. The c = 1, f = 0.10 failures disappear. A second variant, 0-10 UMIs, is itself empty at f = 0.20 in every seed and in most seeds at f = 0.05 and 0.10.

### 6.2 What S5 tracks

The over-correction in S5 follows the number of pool 24 samples in group B (*post hoc* grouping).

**Table 13. Class C fold-change bias by pool 24 samples in group B** (c = 6, all f; mean over seed × f values).

| Pool 24 samples in group B | 2 (primary) | 1 (primary) | 1 (one per pool) | 0 (one per pool) | 0 (without pool 24) |
| --- | --- | --- | --- | --- | --- |
| OSCA subtraction | −0.20 | −0.05 | −0.03 | +0.09 | +0.11 |
| SoupX marker-guided | −0.30 | −0.04 | −0.17 | +0.14 | +0.12 |

At c = 1 both methods are about right or slightly under-correct (+0.06 to +0.14). Our interpretation, agreed on 6 October and not a change to the verdict: c = 6 probably overstates pool 24's native contamination. The simulation scales the soup added to pool 24 cells to a native rho of about 0.23, but their actual counts carry much less, judging by the tools' own f = 0 estimates there (1.1-3.6 times the c = 1 value, not 6). A method that infers rho from the mix of added and native soup then removes the assumed level. Applying one c to all samples is a limitation, and pool 24 is where it bites.

### 6.3 Power with 8 samples

With 8 samples instead of 11, uncorrected recovery of class A falls from 0.80 to 0.62 at f = 0, and class C from 0.77 to 0.56-0.58. The corrections' FDP at FDR 0.05 rises to 0.05-0.07 (one per pool) and up to 0.10 (marker-guided without pool 24, f = 0.20), with single seeds reaching 0.19. Part of the changes in S4 and S5 may therefore reflect noise as well as pool 24.

### 6.4 An unexpected result: marker-guided under-corrects at c = 1 with the true window

Given the true window, SoupX marker-guided leaves 12-20 class B genes at c = 1 (up to 36 in one seed), against 1.4-2.0 with the default range. Its FDP rises to 0.07-0.09, its class C bias to +0.17 to +0.22, and even its f = 0 class C recovery drops from 0.75 to 0.69. Applied at c = 1, the S2 rule would fail in 1-3 seeds per level, mainly seeds 2 and 5. S2 is defined at c = 6 only, so no verdict changes; we report it descriptively and have no full explanation. A better soup range is not automatically better for the marker-guided estimate.

### 6.5 Model or sample set?

Dropping the batch term does not by itself change any statement. Both 8-sample sets had to use `~ stage + group` instead of the primary `~ stage + batch + group`, so their changes mixed a smaller sample set with a simpler model. A check planned and committed on 10 October, before any run, refitted all 11 samples with `~ stage + group` (7 residual df), reusing the saved pseudobulks.

**Table 14. Sensitivity checks under a common model** (seeds reversed out of 5; CHANGED in bold).

| Check | Primary (11 samples) | 11 samples, \~ stage + group | One sample per pool | Without pool 24 |
| --- | --- | --- | --- | --- |
| S4a subtraction / marker-guided, f 0.20 | 0 / 0 | 0 / 0 | 3 / 3 | **4 / 5** |
| S4b, f 0.20 | 0 | 0 | **3** | **4** |
| S5 subtraction, f 0.02-0.20 | 0-1 | 0 | **3-4** | **4** |
| S5 marker-guided, f 0.02-0.20 | 0-1 | 0-1 | 3 (**changed** from f 0.05) | **4-5** |

With all 11 samples and the simpler model, every statement holds: SoupX automatic still keeps more class C than uncorrected at f = 0.10 and 0.20 (0.66 vs 0.58; 0.56 vs 0.51), and subtraction and marker-guided still over-correct (bias −0.16 to −0.10 and −0.18 to −0.12). The changes in Section 6.1 are therefore associated with the change of sample set rather than explained by dropping the batch term. This does not show they are caused by pool 24's ambient RNA specifically: removing samples also reduces power and changes the stage balance.

The 8-sample verdicts are the same whichever baseline they are compared against, because each statement is judged on the set's own values; the informative result is the 11-sample refit. The robust version is identical.

## 7. Discussion

Uneven contamination badly distorts uncorrected group comparisons, and when the tools' assumptions hold, correction fixes most of it. The real choice between methods is about which real changes they keep, and the clearest failures come from assumptions that break: a soup range that misses the empty droplets, or a marker gene absent from a sample's soup.

### 7.1 Answers to the research questions

**Table 15. Research questions and answers.**

| # | Answer | How robust |
| --- | --- | --- |
| Q1 Distortion without correction | Severe. About 1 in 8 class B genes is called at f = 0.02 and nearly all at 0.20, where class B is under a third of about 1,230 false calls. Changes up in the contaminated group are inflated (class C fold change +0.16 to +0.99) and changes down are lost (class C "down" recovery 0.63 to 0.00). | Robust (S1 holds in every set) |
| Q2 OSCA filters | They remove class B false positives but lose almost all class C from f = 0.05, and most class A at high f. They do not catch dilution false positives, so their FDP reaches 0.74-0.80 at f = 0.20. | Robust (S3 holds in every set) |
| Q3 Best correction tools | All corrections remove nearly all class B excess. They differ in class C: SoupX automatic keeps the most with all 11 samples; DecontX under-corrects; subtraction and marker-guided over-correct at c = 6. | Partly: S2 robust; S4 and S5 change without pool 24 |
| Q4 Can correction create false differences? | Yes, narrowly. SoupX marker-guided creates extreme Hb differences, including called sign flips; SoupX automatic widens small native Hb differences at f = 0. Overall FDP stays near nominal: 0.022-0.039 for every correction in the primary grid at c = 6, with small exceedances elsewhere (DecontX up to 0.060 at c = 1; up to 0.10 in the 8-sample and peak-window sets). | Descriptive (post hoc) |

Three of the four Phase 0 expectations were confirmed. The fourth, that correction can create false differences, was confirmed only in a narrow form: in marker genes, not across the transcriptome.

### 7.2 Phase 3 and Phase 4 together

Phase 3's striking result does not reproduce in the main grid: with planted contamination, SoupX automatic recovers the between-group rho gap to within 0.003 at c = 6 and never widens an Hb difference to a call at f > 0. Three features of the simulation explain the gentler result, and each is a way in which real data can differ:

1. **Composition matches by construction.** The added soup has the same profile in cells and empty droplets. In Phase 3, KO ambient Hb sat in a few droplets, so the soup profile did not describe what the cells carried.
2. **True clusters.** All three correction tools were given the atlas cell types.
3. **True markers.** The marker-guided methods were given the right genes.

The Phase 3 pattern does appear where the simulation resembles real data. At f = 0, where the only group differences are native, SoupX automatic widened small Hb differences in 57 of 64 tested rows. And pool 24 reproduces the Tal1 knockouts' key feature: a soup with almost no Hb (0.15-0.21% here, 0.21% in Tal1 KO). In both, the marker-guided estimate sees only the native ambient RNA it can trace through Hb, and in pool 24 that produces a rho change several times too large (section 5.4). Whether it also causes the extreme Hb fold changes in section 5.6 is not established.

Phase 3 asked which SoupX estimate was right for the knockouts. Phase 4 shows that the question reduces to c: the automatic estimate behaves like c ≈ 6 and the Hb-guided one like c ≈ 1 in Hb-poor samples. A post hoc check adds a caveat: for the two knockouts, SoupX automatic's flat-prior posterior peaks at 0.004-0.005, below its allowed minimum of 0.01 and close to the Hb-guided 0.005; the reported 0.047-0.049 is the best value inside the allowed range. The peak below 0.01 is the higher one (1.8 and 1.4 times the in-range peak, with the default prior as well), although most of the posterior mass (0.89 and 0.91) lies above 0.01; in the wild-type samples the in-range peak at 0.036-0.037 is clearly higher. So for the knockouts, SoupX automatic's own likelihood is bimodal and its sharpest peak coincides with the Hb-guided estimate: the Phase 3 disagreement is partly an artefact of SoupX's 0.01 floor rather than two methods reading the data differently. The simulation brackets c but cannot identify it, and neither can droplet data alone. That question stays open.

### 7.3 The c uncertainty

The main conclusions hold at both c values; three results depend on c:

- subtraction and marker-guided over-correct class C only at c = 6;
- DecontX underestimates the rho gap only at c = 1 (by 17-52%);
- the default soup range empties only at c = 1 (f = 0.10).

The tools' own f = 0 estimates point to c well above 1 in most samples (7-18 times the implied native rho) but close to 1 in pool 24 (1.1-3.6). SoupX automatic returns about 0.02 in every sample outside pool 24, though their implied native rho differs sevenfold, so these estimates may say more about the tools' behaviour at low contamination than about c. SoupX's prior is not the cause: with a flat or very wide prior its estimates move by at most 0.003 (post hoc). Given the knockout caveat in section 7.2, the c = 6 anchor rests mainly on the Tal1 wild-type samples, where both SoupX estimates are 5-7 times the implied level. One c for all samples is therefore a simplification, and pool 24 is where it matters most.

### 7.4 Which contamination levels are realistic

f is the extra ambient fraction of the median cell in the more contaminated group, so it measures the *gap* between groups. In Phase 3, the Tal1 groups differed by about 0.01 by SoupX's automatic estimate (0.048 vs 0.037) and about 0.04 by its Hb-guided estimate (0.047 vs 0.005). That places f = 0.02-0.05 in the range of a real comparison, and f = 0.10-0.20 among severe cases, such as one condition with heavy cell lysis.

Read at f = 0.02-0.05, the conclusions change in emphasis, not direction:

- **Uncorrected DE is already unreliable:** 43-155 class B genes called and an FDP of 0.14-0.32.
- **The OSCA filters stay near nominal** (FDP 0.04-0.08). Their failure to control false discoveries is a high-contamination result; their loss of class C (0.06 at f = 0.02, about 0 at f = 0.05) is not.
- **Corrections stay at nominal FDP** and keep 0.47-0.73 of class C.
- **Dilution false calls** (genes with r < 1) are 11-13 per seed at f = 0.05, 16-21 at f = 0.10 and 150-190 at f = 0.20, for uncorrected DE and both filters (post hoc).

### 7.5 How this relates to earlier work

The results agree with earlier studies where they overlap and add the missing ground truth for the condition-level question:

- **FastCAR** (Berg et al. 2023) found that correction changed which of 5,067 genes were significant, without being able to say which result was right. Phase 4 supplies that answer under controlled conditions, but FastCAR itself was not tested.
- **scCDC** (Wang et al. 2024) reported that some tools under-correct heavily contaminated genes while others over-correct lightly contaminated ones. Here, DecontX under-corrects and subtraction and SoupX marker-guided over-correct at c = 6, a similar split by method, although part of it depends on c.
- **Schroeder et al. (2026)** found tools that generate counts above the input. SoupX automatic and DecontX never did here.
- **The OSCA book** warned that subtraction can create spurious DE. Subtraction kept the FDP at nominal levels here, but over-corrected fold changes at c = 6.
- **Recent benchmarks of decontamination accuracy** (Cargnelli et al., Nie et al., both 2026) score how well counts are cleaned, not condition-level DE. A full-text assessment of Nie et al. found cell-type marker testing with a cell-level Wilcoxon test rather than sample-replicated condition-level DE (Methods, "Single-cell differential expression analysis"; Fig. 4), PBMC donors multiplexed within single libraries (Methods, PBMC processing; Discussion), and contamination levels compared between libraries only to test tool robustness (Fig. 5), with no deliberately condition-associated contamination. It therefore does not address the inferential benchmark evaluated here; one paper's scope does not rule out other overlapping work. It does test FastCAR (version 0.1.0 with the tool's recommended empty-droplet cutoff; Methods, "Computational background noise estimation"), finds DecontX best at ranking contamination across cells, and, like Phase 4, simulates contamination with the empty-droplet profile (Methods, "Simulation of contaminated PBMC datasets"), so it shares the composition-match assumption.
- **Squair et al. (2021) and Junttila et al. (2022)** showed pseudobulk tests are well calibrated on planted data; the null and recovery results here reproduce that before any contamination is added.

### 7.6 What this means for researchers

These points come from one dataset under best-case conditions, so they are guidance to check, not rules:

1. **Don't compare groups uncorrected** when their ambient RNA may differ. Even a 2% added fraction made about 1 in 8 strongly ambient genes look changed.
2. **Distrust "down" calls in the contaminated group too.** Dilution creates false decreases in genes the soup lacks, which no ambient-share filter flags.
3. **Treat the OSCA filters as a flag, not a fix.** They remove ambient-driven calls along with nearly all real changes in ambient-like genes, and leave dilution calls in.
4. **If the biology lies in ambient-like genes, run more than one correction.** All corrections controlled false positives here; they differed in which real changes they kept, and the ranking was not robust.
5. **Check where the empty-droplet peak sits.** SoupX and OSCA use droplets under about 100 UMIs; pool 24's peak was at 516-588 natively, so their soup profiles came from a low-count tail that is only about half soup-like (check 04g). This checks the soup profile, not mismatch: in Phase 5 the peak lay outside the default range in 24% of matched contaminated units (signal S5), so it cannot flag a mismatched soup.
6. **For marker-guided correction, check the marker in every sample's soup**, and inspect large fold changes in the marker genes after correction. If the automatic and marker-guided estimates disagree about which group is more contaminated, treat that as a warning.

### 7.7 Limitations

- **Best cases.** Composition matches by construction; the tools get the true cell types and, where relevant, the true markers; set 3 gives SoupX the true soup window.
- **c is bracketed, not identified,** and one c is applied to every sample.
- **One dataset:** 11 mouse embryo samples, 5 seeds sharing those samples; comparisons between methods are descriptive. Pool 24's three samples are technical replicates of one suspension; the null and f = 0 calibration were measured with them included, so calibration is checked within this dataset but not established for independent biological samples.
- **Untested genes:** real changes in strongly ambient genes (r >= 10) were never planted.
- **Simplifications:** planted changes do not enter the soup; thinning ignores the native ambient share of cell counts; low-count tail barcodes gain extra soup although part of the tail may come from cells.
- **Subsets reuse primary splits,** so "without pool 24" has three unbalanced seeds and its group effect rests on two stages.
- **CellBender** and FastCAR, the method designed for this question, are not included.
- **Post hoc analyses** (sections 5.1, 5.6, 6.2) are descriptive and were not planned before the results were known.
- **Cell calls were fixed, not re-run.** At c = 1, f = 0.10 the typical empty droplet of some samples grows to about 2,400 UMIs; a real pipeline would call some of these droplets cells. Keeping cell calls fixed is a best-case assumption.
- **The sensitivity rule judges direction only.** With about 140 class C genes per seed, a recovery rate has a sampling error of about 0.04, so changes like 0.48 vs 0.49-0.51 (S4a without pool 24) are within noise even though the pre-specified rule counts them.
- **Not done in Phase 4:** FastCAR, a symmetric control with equal contamination in both groups, a cell versus empty-droplet composition mismatch, and power compared at matched error rates. All four were done later in Phase 4b; see section 9.

### 7.8 Implications for Phase 5

Phase 5 will test whether a diagnostic score can flag ambient-driven DE genes better than the OSCA filters. The results suggest what it should use and what it must beat:

- **Features:** direction relative to the more contaminated group, together with ambient enrichment (up for ambient genes, down for genes the soup lacks); the shift in fold change after correction, especially extreme shifts; disagreement between automatic and marker-guided rho; whether the soup range contains the empty-droplet peak.
- **The bar:** the 10% filter catches class B but flags nearly all class C and misses dilution calls. A useful score must flag class B and dilution calls while sparing class C.
- **Held-out testing** should include the without-pool-24 set, since two headline rankings depended on it.

## 8. Reproducibility

Every number in sections 1–8 comes from the data pack built by `analysis/04_report_pack.R` from existing outputs only (commit `08d4423`), which cites the output file behind each value. A copy edited for publication is [numbers/phase4_benchmark_numbers.md](numbers/phase4_benchmark_numbers.md). The simulation is deterministic given the recorded seeds, so the 40 GB of stored scenarios can be rebuilt.

**Table 16. Software and code.**

| Item | Detail |
| --- | --- |
| Container | `ambient-r:0.3` (outputs identical under `ambient-r:0.4`; the repository now builds `ambient-r:0.5`, which reproduces seed 1 exactly, see `docs/REPRODUCE.md`): Bioconductor 3.23, R 4.6.1, SoupX 1.6.2, celda 1.28.0 (DecontX), edgeR quasi-likelihood with `legacy = FALSE` |
| Data | MouseGastrulationData 1.26.0 (EmbryoAtlasData, 11 samples) |
| Design | `docs/phase4_design.md` v4 and its dated additions; decision log `docs/decision_log.md`; decision timeline in section 2 of [numbers/phase4_benchmark_numbers.md](numbers/phase4_benchmark_numbers.md) |
| Simulation | `analysis/sim_helpers.R`, `04_sim_prepare.R`, `04_sim_plan.R`, `04_sim_generate.R` |
| Checks | `analysis/checks/04a`-`04r`; known exceptions in `04k_known_exceptions.csv` |
| Methods and DE | `analysis/04_method_helpers.R`, `04_methods_sample.R`, `04_methods_de.R`, `04_de_helpers.R` |
| Null and recovery | `analysis/04_null.R`, `04_recovery.R` |
| Summaries | `analysis/04_grid_summary.R` (tables T1-T8, figures F1-F6, primary and robust; F2, F5 and F6 are shown above unchanged) |
| Sensitivity sets | `analysis/04_sens_sets.R`, `04_sens_compare.R`, `04_soupx_range_sample.R` |
| Report pack | `analysis/04_report_pack.R`, `04_report_de_detail.R` (per-gene refit, identical to the saved scores in all 5 seeds) |

Which script writes each results file: [decision log, "Where results/ files come from"](../decision_log.md#where-results-files-come-from).

Commits: full grid scored `2b1bf98`; sensitivity sets from `df699e0`; report data pack `08d4423`; model-change check plan 06e4cb5 (committed before any run), regression fix c959727, results 6e1c72c (analysis/04\_false\_calls\_by\_class.R for the post hoc false-call tables).

## 9. Addendum: Phase 4b stress tests (October 2026)

Phase 4b tested the Phase 4 conclusions under conditions Phase 4 had left untested. The central result: **correction removes the false positives only when the ambient RNA in the empty droplets has the same composition as the ambient RNA in the cells.** When the two differ, SoupX, DecontX and OSCA subtraction leave most of the false positives in place.

### 9.1 What was tested

The design was frozen on 11 October 2026, before any Phase 4b run (`docs/phase4b_design.md`). It used the same 11 samples, seeds, planted genes, DE test and scoring as Phase 4, so these are internal stress tests, not validation on new data.

**Table 17. Phase 4b parts.**

| Part | Question | What was run |
| --- | --- | --- |
| A. FastCAR | How does the tool built for condition-level DE do? | FastCAR 0.1.0 in three settings: primary (the README's latest code: cutoff 150, contamination-chance 0.005), secondary (100 / 0.05), and its own experimental cutoff recommendation |
| B. Equal contamination | Does correction itself create differences when both groups are equally contaminated? | Both groups get extra soup at c = 6, f = 0.05; a null version (no planted changes, the 10 Phase 4 null splits) and a planted version |
| C. Composition mismatch | What if the soup entering cells differs from the soup in empty droplets? | Empty droplets keep the 50:50 own-soup / erythroid mix; cells receive 0%, 25%, 75% or 100% erythroid soup, at f = 0.10 (and 25% / 75% at f = 0.05) |
| D. Data-derived clusters | Did Phase 4 rely on giving the tools the true cell types? | SoupX (both modes) and DecontX given Louvain clusters computed from each sample |
| E. Matched-error recovery | Is a method more powerful, or just less conservative? | Recovery compared at equal realized FDP (0.01, 0.05, 0.10); exploratory, fixed after the verdicts were known |

Statements were judged as **holds** (seed mean and at least 3 of the seeds support), **fails** (seed mean and at least 3 seeds against) or **inconclusive** (anything else).

### 9.2 Verdicts

**Table 18. Phase 4b verdicts** (identical with and without the known-exception cell, seed 4 x mm\_w0.25\_c6\_f0.10).

| Statement | Verdict | Key numbers |
| --- | --- | --- |
| F1 FastCAR primary removes nearly all class B excess | **Fails** | Excess 23-240 vs None's 43-364 at c = 6; 0 of 5 seeds at every f |
| E1 No correction creates calls under equal contamination | **Fails** (SoupX marker-guided, DecontX) | Runs with any call, of 40: marker-guided 6 vs 1 at f = 0; DecontX 7 vs 0; all others within 2 |
| E2 Recovery unchanged under equal contamination | **Fails** | Only SoupX automatic holds; DecontX inconclusive |
| M1a Marker-guided under-corrects when cells get less erythroid RNA than the soup | **Holds** | Class B excess 1.0 -> 40.2 -> 241.6 as cells' erythroid share falls 50% -> 25% -> 0% |
| M1b It over-corrects when cells get more | **Inconclusive** | First step holds (class C bias -0.13 -> -0.40); second step not assessable: the tool failed at 100% |
| M2 Corrections still remove class B under mismatch | **Fails** | Only both OSCA filters hold |
| D1 Corrections still remove class B with data-derived clusters | **Holds** | Excess at most 2 genes for SoupX automatic and DecontX |

### 9.3 Composition mismatch breaks correction

This is the most important Phase 4b result, because it marks where the Phase 4 headline stops applying.

**Table 19. Class B excess under composition mismatch** (anchor classes, seed mean; H = holds, F = fails for S2).

| Cells' erythroid share, f | None | SoupX automatic | SoupX marker-guided | DecontX | OSCA subtraction | OSCA filters |
| --- | --- | --- | --- | --- | --- | --- |
| 0%, 0.10 | 205.0 | 182.2 F | 159.8 F | 167.8 F | 164.6 F | 0 H |
| 25%, 0.10 | 285.0 | 13.4 H | 35.6 F | 19.2 H | 43.8 F | 0 H |
| 75%, 0.10 | 265.6 | 117.0 F | 1.2 H | 4.4 H | 1.0 H | 0 H |
| 100%, 0.10 | 195.0 | 187.6 F | tool failed | 45.4 F | 1.6 H | 0-2 H |
| 25%, 0.05 | 164.6 | 6.8 H | 4.6 H | 1.0 H | 3.2 H | 0 H |
| 75%, 0.05 | 145.6 | 27.8 F | 1.4 H | 0.6 H | 0.6 H | 0 H |

<p align="center"><img src="../figures/fig_mismatch.svg" alt="Bar chart in six panels, one per method: excess class B false positives at f = 0.10 when the erythroid share of the soup reaching the cells is 0%, 25%, 75% or 100% (the soup in empty droplets is always 50%). No correction: 195-285. All four corrections fail at 0% and differ at the other levels; marker-guided SoupX did not complete at 100%; OSCA filters stay at 0-2." width="780"></p>

*The f = 0.10 rows of Table 19 as a chart.*

**These failures are under-correction** (*post hoc*). In every failing cell, nearly all class B false calls go **up** in the contaminated group; calls going down never exceed about 2 per cell. When the empty-droplet soup misrepresents the cells' soup, the tools subtract a profile with the wrong proportions, and the genes that actually contaminate the cells are under-removed. The OSCA filters are unaffected because they drop ambient-looking genes outright, at the cost of real changes (section 9.4).

**M1a confirms the Phase 3 mechanism.** When cells carry less erythroid RNA than the soup suggests, the hemoglobin-guided estimate sees too little Hb, underestimates contamination and leaves false positives: the situation proposed for the Phase 3 knockouts. In the opposite direction, marker-guided correction over-corrects (class C bias -0.13 to -0.40), and at 100% its estimate exceeds SoupX's own limit (0.54-0.63 against 0.5) in every pool 24 sample, so it produces no result. That failure was not predicted (a recorded prediction of "no method failure" did not hold).

### 9.4 Equal contamination and the common-profile control

**E1.** With both groups equally contaminated, SoupX marker-guided and DecontX produced calls in 6 and 7 of 40 null runs. Every call by both methods was **down in whichever group held two pool 24 samples**, and the same genes flipped sign when pool 24's allocation flipped (*post hoc*). For marker-guided this was predicted before scoring; for DecontX it was not.

**The control** (required by the frozen design once E1 failed) gave every sample the **same** added soup composition. The extra calls disappeared: at most 2 runs above each method's own f = 0 level for every method.

**Table 20. Runs with any call** (of 40; d = difference from the method's own f = 0 null).

| Method | f = 0 null | Equal contamination | d | Common-profile control | d |
| --- | --- | --- | --- | --- | --- |
| None (not judged) | 1 | 1 | 0 | 1 | 0 |
| OSCA filters | 1 | 0 | -1 | 0 | -1 |
| OSCA subtraction | 1 | 3 | 2 | 2 | 1 |
| SoupX automatic | 1 | 1 | 0 | 3 | 2 |
| SoupX marker-guided | 1 | 6 | **5** | 3 | 2 |
| DecontX | 0 | 7 | **7** | 2 | 2 |
| FastCAR primary | 0 | 0 | 0 | 0 | 0 |

So the false calls come from **samples' soups differing in composition** (pool 24 is the extreme case), not from contamination as such. Equal contamination does not guarantee these two methods stay neutral when samples' soups differ, which in real data they usually do.

**E2.** Even with no group difference in contamination, most corrections lose real changes against their own f = 0 run:

**Table 21. Class C recovery, equal contamination vs own f = 0** (seed mean).

| Correction | Equal contamination | f = 0 | Verdict (A and C) |
| --- | --- | --- | --- |
| OSCA 10% filter | 0.000 | 0.209 | fails |
| OSCA control genes | 0.000 | 0.123 | fails |
| OSCA subtraction | 0.466 | 0.640 | fails |
| SoupX automatic | 0.724 | 0.749 | **holds** |
| SoupX marker-guided | 0.457 | 0.749 | fails |
| DecontX | 0.463 | 0.520 | inconclusive |
| FastCAR primary | 0.426 | 0.656 | fails |

### 9.5 FastCAR

At its author's latest settings, FastCAR leaves more than half of uncorrected DE's class B excess and keeps the fewest real ambient-like changes:

**Table 22. FastCAR primary at c = 6** (seed mean, 5 seeds).

| f | Class B excess (None) | Class C recovery (SoupX automatic; None) | Class C log2FC bias |
| --- | --- | --- | --- |
| 0.02 | 23.4 (43.4) | – | +0.12 |
| 0.05 | 99.8 (155.0) | – | +0.26 |
| 0.10 | 211.6 (314.6) | 0.334 (0.686; 0.613) | +0.44 |
| 0.20 | 239.6 (363.8) | 0.256 (0.581; 0.514) | +0.59 |

The positive, growing bias means it under-corrects. A likely reason, supported by a post hoc look at c = 1 below: FastCAR subtracts the largest count seen in an empty droplet, while at c = 6 cells capture six times as much ambient RNA as empty droplets. At c = 1, where cells capture no more ambient RNA than empty droplets, FastCAR's bias turns negative from f = 0.05 (−0.52 and −0.90 at f 0.05 and 0.10) and its class B excess falls (6.0 to 95.2), while class C recovery stays low (0.18-0.34 against None's 0.61-0.74). So its fixed subtraction under- or over-corrects depending on c, and loses real changes either way (post hoc). The secondary setting (100 / 0.05) behaves almost exactly like None. The recommended cutoff failed in 76 grid units (contamination emptied the bottom of its search grid, so it fell back to 10) and, where it ran, chose the grid maximum of 500 in 77% of units, so it largely reflects the search range rather than the data.

### 9.6 Data-derived clusters

Giving SoupX and DecontX clusters computed from the data instead of the true cell types did not hurt. Class B excess stayed at most 2 genes (D1 holds), and class C recovery rose slightly: +0.01 to +0.06 for SoupX automatic and DecontX, -0.003 to +0.02 for marker-guided (D2, descriptive). The "true cell types" best case was not propping up the Phase 4 results.

### 9.7 Recovery at matched error (exploratory)

Comparing methods at the same realized FDP removes any advantage from being less conservative (*post hoc*, rules fixed on 17 October before any refit; recovery of class C, method minus None, FDP 0.05, seed mean; n = 5 unless given).

**Table 23. Class C recovery at matched FDP 0.05, method - None.**

| Scenario (None's own recovery) | OSCA 10% filter | OSCA subtraction | SoupX automatic | SoupX marker-guided | DecontX | FastCAR primary |
| --- | --- | --- | --- | --- | --- | --- |
| c6\_f0.02 (0.510) | -0.446 | +0.013 | **+0.261** | +0.031 | +0.049 | -0.024 |
| c6\_f0.05 (0.100) | -0.097 | +0.449 | **+0.671** | +0.460 | +0.444 | +0.021 |
| Equal contamination (0.739) | -0.739 | -0.206 | **+0.017** | -0.201 | -0.224 | -0.247 |
| Mismatch 25%, f 0.10 (0.080) | -0.079 | +0.371 | +0.343 | **+0.414** | +0.327 (n 4) | +0.002 (n 4) |
| Mismatch 25%, f 0.05 (0.229) | -0.220 | +0.427 | **+0.467** | +0.449 | +0.307 | +0.007 |

- **Under one-group contamination,** None makes so many false calls that at matched error it finds little; at c6\_f0.20 it never reaches the target at all. The corrections recover far more, SoupX automatic most.
- **Under equal contamination,** the E2 losses are real power losses, not caution: at matched error, marker-guided, DecontX, subtraction and FastCAR keep about 0.20-0.25 fewer class C changes than None. SoupX automatic stays level.
- **Under severe mismatch** (0% erythroid), SoupX automatic and DecontX never reach the target; under mild mismatch (25%), corrections still beat None.
- Several comparisons rest on few seeds (None attains c6\_f0.10 in only 2), so these are descriptive.

### 9.8 What changes for researchers

The Phase 4 recommendations (section 7.6) stand, with three additions:

1. **Correction is only as good as the soup profile.** If the empty droplets may not represent what entered the cells (for example, a lysing population confined to some droplets, or samples prepared differently), corrected results can keep most false positives. No current tool checks for this.
2. **Equal contamination is not automatically safe** when samples' soups differ in composition: marker-guided correction and DecontX then create calls tied to the odd sample out.
3. **Among the tools tested, SoupX automatic was the most consistent:** it held E2, led at matched error in most settings, and was unaffected by data-derived clusters. It still fails under strong mismatch (M2). FastCAR at its documented settings under-corrects.

### 9.9 Validity and process

- **Pre-specification.** Design, statements and verdict rules were frozen before any run; every later rule (M1b, M2, the class re-binning for the scenario-truth set, the verdict mechanics, E) was recorded in `docs/decision_log.md` before the scores it governed existed. Two predictions were recorded before scoring: E1 for marker-guided (held) and "no method failure" under mismatch (did not hold).
- **Known exceptions.** One simulation-check failure in Phase 4b, listed as Phase 4b exception 1 (cap 2): seed 4, mismatch 25% at f 0.10, sample 24, composition test max |z| 5.30 against 5.29, driven by one gene (Zfp410). It regenerates identically, is the only failing row of 168 (190 tests of this check across 4b) and is plausible as chance (exact P of at least one such row 0.35); the test was not changed after the failure. Every verdict is identical without that scenario x seed cell.
- **Regressions.** Every code change was checked against stored outputs byte for byte before use. Four regression stops occurred; all traced to the checks themselves (random temporary-folder names, out-of-date guard expectations, row-name formatting, a missing column-name reset) and none changed a result. All 25 matched-error refits reproduced the stored scores exactly.
- **Interruptions.** Some runs were interrupted and resumed, and one step list was rerun by accident. Outputs are written atomically and runs are deterministic, so each interruption was resumed without redoing finished work; the interrupted units were rerun and checked.
- **Phase 4 design-text clarification.** The Phase 4 design text says contamination is sized to the library after planting; the implementation sizes it from the base (unplanted) median library. Planting changes the realized median added fraction by at most +0.00013 (Phase 4 Poisson spread at c6\_f0.05 +/-0.00023); no Phase 4 result changes.

### 9.10 Limitations and next steps

- **Still one dataset.** Phase 4b varies conditions, not biology. A second base dataset is required before any general claim.
- **How common mismatch is in real data is unknown.** Phase 4b shows mismatch is damaging, not that it is frequent.
- **c remains unidentified,** and several results (FastCAR, over-correction) depend on it.
- **Phase 5 is revised** in light of these results: instead of a gene-level score, a diagnostic that tells whether a comparison's correction can be trusted, by detecting soup-composition mismatch and between-sample soup differences. It will be tested on freshly generated held-out data, including a mismatch type not seen here.

### 9.11 Reproducibility

Phase 4b used image `ambient-r:0.4` (adds FastCAR 0.1.0, RUG commit `42b2d34`). Key commits: design frozen `b87c669`; verdicts recorded `e7361aa`; matched-error results `05f6124`; Phase 4b computation complete `e342a69` (`docs/decision_log.md`, 2026-10-21). All tables in this section come from [numbers/phase4b_stress_test_numbers.md](numbers/phase4b_stress_test_numbers.md), which names the source file of every value.
