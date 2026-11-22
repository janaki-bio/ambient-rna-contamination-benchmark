# Phase 5: A Trust Diagnostic for Ambient Correction, Stopped in Development

28 October 2026

*Commit identifiers refer to the development repository, which is archived privately and available on request.*

*Status: results frozen 24 October 2026. Earlier reports: [Phase 0](phase0_report.md), [Phases 2-3](phase2-3_report.md), [Phase 4](phase4_report.md).*

> **Reading this report.** The plain-language version of this result is finding 7 in [Key findings in full](../FINDINGS.md); terms are defined in the [glossary](../GLOSSARY.md). Labels used here:
>
> | Label | Meaning |
> | --- | --- |
> | S1–S5 | The five candidate signals (section 2). These are not the Phase 4 statements S1–S5 |
> | "Fails S2" | Used in sections 3 and 6 for the Phase 4 statement S2: a correction fails when it leaves more than 5 excess class B false positives and more than 10% of no correction's |
> | C1–C4 | The four candidate diagnostics (section 5); unrelated to gene class C |
> | M2, E1, D1 | Phase 4b statements (Phase 4 report, section 9.2) |
> | w_cell | In the mismatch test, the share of red-blood-cell RNA in the ambient RNA reaching cells; in empty droplets it is always 0.5 |
> | JSD, τ_j | Jensen–Shannon divergence between the ambient RNA reaching a sample's cells and that in its empty droplets; τ_j is the sample's divergence at w_cell 0.25, the threshold for counting it as mismatched |
> | Sensitivity, specificity | The share of mismatched samples flagged; the share of matched samples passed |
> | Out-of-fold | Measured on samples not used to choose the thresholds |
> | Step 2; 3a, 3b, 3c | Stages of the work: development inputs (step 2); units and labels (3a); single signals (3b); candidates (3c) |
> | Tier 1 | Held-out test data, never generated because the work stopped |

## Abstract

Phase 4b showed that ambient-RNA corrections work when the soup in empty droplets matches the ambient RNA that entered the cells, and fail when it does not. Phase 5 asked whether a user could tell, from data they actually have, which of those situations they are in.

We designed a sample-level "trust diagnostic" from signals computable on real data, froze the design and its go/no-go rules before any development work, and, after the single-signal results but before the candidates were computed, set an early-stop rule: if no candidate reached 0.70 sensitivity at 0.90 specificity in development, the work would stop before any held-out test data was generated.

The best candidate, C1, combined two signals: bimodality in the full-range contamination posterior (S1), and disagreement between SoupX's automatic and hemoglobin-guided estimates. It reached an out-of-fold sensitivity of **0.659** (cluster bootstrap 0.477-0.892) at 0.923 specificity, below the 0.70 bar. **Phase 5 stopped under that rule.** No held-out data was generated and no rescue was attempted.

The diagnostic caught strong mismatch in either direction, caught about half of moderate mismatch, and missed every positive at w\_cell 0.75. At the comparison level it flagged most failing comparisons but also raised false alarms on 57% of comparisons where correction worked. The practical conclusion is negative: we found no reliable way, from real-data signals, to tell a user whether their correction can be trusted when the soup may be unrepresentative.

## 1. Why Phase 5 changed

The original Phase 5 plan was a gene-level score to flag ambient-driven DE genes, judged against the OSCA filters. Phase 4b made that question less useful and pointed to a harder one, so the phase was redesigned on 21 October 2026, before any Phase 5 code was written.

**What Phase 4b showed** (Phase 4 report, section 9): corrections removed nearly all excess false positives when the empty-droplet soup matched the ambient RNA in the cells (S2, D1), but not when its composition differed (M2). Under equal contamination, two corrections also produced calls when the samples' own soups differed (E1).

**The redesigned question.** From data a user has, can a corrected group comparison be trusted? Concretely: does a sample's empty-droplet soup misrepresent the ambient RNA in its cells, and will correction leave inflated false positives in this comparison?

A gene-level score built on the soup profile would inherit the same blind spot as the corrections. A sample-level check aims at the failure itself.

## 2. The frozen design

The design (`docs/phase5_design.md`) was agreed and frozen on 23 October 2026, before any development result was read. Every later change is a dated amendment, listed below.

### What counts as "true"

| Level | Positive | Negative |
| --- | --- | --- |
| Sample | Mismatch exposure JSD >= τ\_j between the soup added to cells and the soup added to empty droplets. τ\_j is the sample's w\_cell 0.25 level (0.0038-0.0068 bits) | Matched contamination (primary grid, equal contamination); uncontaminated f0 reported separately. Mismatch below τ\_j is excluded |
| Comparison | A judged correction fails S2: class B excess without Hb > 10% of None's and > 5 genes | The correction holds S2 |

Judged corrections: SoupX automatic, SoupX marker-guided, DecontX (data clusters), OSCA subtraction.

### Signals (computable on real data)

| Signal | Idea |
| --- | --- |
| S1 | Contamination estimates across marker sets (Hb, SoupX automatic, data-derived sets), as flat-prior posteriors: disagreement and bimodality |
| S2 | Residual soup signal left after SoupX automatic |
| S3 | Distance between a sample's soup and the other samples' soups |
| S4 | Tool estimate against the depth-implied estimate from empty droplets |
| S5 | Whether the empty-droplet peak lies inside the tool's soup range |

### Go/no-go and the early-stop rule

The go/no-go criteria were to be judged once, on held-out Tier 1 data (new seeds from unused splits, plus scenario families unseen in development):

1. Sensitivity >= 0.80 at specificity >= 0.90, with the cluster-bootstrap lower bound >= 0.60.
2. Sensitivity >= 0.70 in each unseen family.
3. At the comparison level, flags >= 80% of S2 failures with <= 20% false alarms.
4. Beats the best single signal.
5. Flags the Tal1 knockouts (the Phase 3 puzzle).

The **early-stop rule**, fixed on 24 October before the candidates were computed: if the best development candidate's out-of-fold sensitivity was below 0.70, stop before generating Tier 1 data.

The early-stop rule was not part of the 23 October freeze. It was added after the single-signal results (3b) had been read and before the candidates (3c) were computed. It made stopping easier, not passing, so it cannot have flattered the result.

### Amendments after the freeze

| Date | Amendment |
| --- | --- |
| 2026-10-23 | FastCAR primary not run in Tier 1 (neither judged nor a signal input). |
| 2026-10-23 | Development reports the bootstrap CI width; the 0.60 floor stays unless structurally unreachable, and only if changed before Tier 1. |
| 2026-10-24 | Note, no rule change: data-derived marker sets can be absent at the heaviest contamination; Hb can have 0 usable cells; both recorded as explicit feature values. |
| 2026-10-24 | Step-3 rules: development data only; Tal1 untouched; leave-one-physical-sample-out CV; few candidates, each logged before its performance is read. |
| 2026-10-24 | Uniform availability: no feature whose availability differs by scenario family may enter a score. |
| 2026-10-24 | Before 3c: S4 and S5 dropped; no sample- or pool-specific features; early-stop rule set; candidates C1-C4 fixed. |
| 2026-10-24 | Phase 5 stopped: the early-stop rule triggered. |

## 3. Development data

Development used only data already generated in Phases 4 and 4b (seeds 1-5, the same 11 physical samples): 474 sample units and 260 comparison units. Tal1 was not touched.

### Sample units by label

| Set | Scenarios | Units | Positive | Negative, contaminated matched | Negative, f0 | Excluded |
| --- | --- | --- | --- | --- | --- | --- |
| f0 | f0 | 55 | 0 | 0 | 55 | 0 |
| Primary grid | c1 × 3, c6 × 4 | 196 | 0 | 196 | 0 | 0 |
| Equal contamination | eq\_c6\_f0.05 | 55 | 0 | 55 | 0 | 0 |
| Mismatch, w\_cell 0 / 0.25 / 1 | 4 scenarios | 112 | 112 | 0 | 0 | 0 |
| Mismatch, w\_cell 0.75 | 2 scenarios | 56 | 14 | 0 | 0 | 42 |
| **Total** |  | **474** | **126** | **251** | **55** | **42** |

Of the 251 contaminated matched negatives, 248 were scored. The 3 units with undefined soup (see Data-arising states) were not, so the signal tables in sections 4 and 5 use 248.

Most w\_cell 0.75 units fall below τ\_j and are excluded, so the development positives come mainly from w\_cell 0, 0.25 and 1. Mismatch below 0.5 means cells received less erythroid soup than the empty droplets; above 0.5, more.

### Comparison units: where S2 failed

| Correction | Matched: S2 fails / holds / tool failure | Mismatch: S2 fails / holds / tool failure |
| --- | --- | --- |
| SoupX automatic | 4 / 28 / 3 | 21 / 9 / 0 |
| SoupX marker-guided | 1 / 31 / 3 | 9 / 18 / 3 |
| DecontX (data clusters) | 1 / 34 / 0 | 11 / 19 / 0 |
| OSCA subtraction | 1 / 31 / 3 | 9 / 21 / 0 |

**A ceiling on the comparison criterion.** 7 of the 57 development S2 failures arise without any mismatch, all at c1\_f0.02, each only just above the "> 5 genes" floor (6-12 genes). A perfect mismatch detector could therefore flag at most 50 / 57 = 0.877 of failures in development. Tier 1 would not have contained c1\_f0.02.

### Data-arising states

Some features cannot be computed in some units because of the data itself. These were recorded as explicit values, not dropped:

- **Hb, 0 usable cells** (9 units, all pool 24 at w\_cell 0.75 or 1): no cluster looked Hb-free, so no Hb estimate. This is itself a sign of strong mismatch.
- **No qualifying data-derived marker set** (10 units, all c6\_f0.20).
- **Soup undefined** (3 units: sample 28 at c1\_f0.10, seeds 1, 2, 5): the default soup range is empty, so S1-S4 cannot be computed; not scored.

After running the data-cluster methods on the equal-contamination units as well, no feature was unavailable in a whole scenario family, so the availability rule was met.

## 4. Single signals: each sees one side of the mismatch

No single signal came close to the bar. The best, S1 bimodality, reached 0.516, and the signals that worked covered opposite directions of mismatch, with nothing covering w\_cell 0.75.

**Method (3b).** Leave-one-physical-sample-out: for each held-out sample, the threshold was set to give 0.90 specificity on the other 10 samples' contaminated matched negatives. Sensitivity was pooled over held-out positives. Uncertainty comes from a cluster bootstrap over the 11 physical samples (2,000 resamples, seed 20261024), with Wilson intervals alongside. The plan was logged before computing.

### Sensitivity by mismatch level (out-of-fold)

| Scenario | S1 bimodality | (ii) SoupX auto − Hb | S2 residual | S1 disagreement |
| --- | --- | --- | --- | --- |
| w\_cell 0, f 0.10 | **1.00** | 0.14 | 0 | 0 |
| w\_cell 0.25, f 0.10 | **0.54** | 0 | 0 | 0 |
| w\_cell 0.25, f 0.05 | **0.46** | 0 | 0 | 0 |
| w\_cell 0.75, f 0.10 | 0 | 0 | 0 | 0 |
| w\_cell 0.75, f 0.05 | 0 | 0 | 0 | 0 |
| w\_cell 1, f 0.10 | 0.32 | **0.93** | 0.79 | 0.54 |
| **Overall** | **0.516** | 0.238 | 0.175 | 0.119 |

All seven signals, with intervals, specificity and per-sample results: [source numbers, section 5](numbers/phase5_diagnostic_numbers.md#5-checkpoint-3b-single-signal-baselines-sample-level).

**Reading the table.**

- **Bimodality sees cells with too little erythroid soup** (w\_cell < 0.5). Our reading: when the cells' ambient RNA lacks the erythroid component the empty droplets carry, SoupX's contamination likelihood splits into two peaks.
- **The Hb-based signals see cells with too much** (w\_cell > 0.5). The automatic and Hb-guided estimates disagree, and residual Hb survives correction.
- **Almost nothing sees w\_cell 0.75.** The 14 positives there come from samples 36 and 37. Only S3 caught any (0.14 at f 0.05), and S3 was weak overall (0.024).
- **Specificity falls short out of fold.** Thresholds set for 0.90 gave 0.871-0.895 on held-out samples. Pool 24 (samples 33-35) drives this for the Hb-based signals, probably because its Hb-poor native soup looks like mismatch.

### Two signals dropped before the candidates

- **S4 measured a constant, not mismatch.** Tool estimates (0.05-0.23) sat roughly 20-300 times above the depth-implied value (0.0007-0.0023) in every scenario, matched or not. Sensitivity 0.032, AUROC 0.381.
- **S5 could not keep specificity.** The empty-droplet peak lies outside the default soup range in 24% of matched contaminated negatives and 25 of 55 f0 units, so at 0.90 specificity it flags nothing. That is equivalent to "always trust".

## 5. Candidates and the stop

Combining the two complementary signals helped, but not enough: C1 reached 0.659 against the 0.70 early-stop bar, so Phase 5 stopped before any Tier 1 data was generated.

<p align="center"><img src="../figures/fig_phase5_candidates.svg" alt="Dot-and-interval chart of out-of-fold sensitivity: S1 bimodality 0.52, tools' automatic minus hemoglobin-guided 0.24, C1 0.66, C2 0.60, C3 0.66, C4 0.58, each with a wide cluster-bootstrap interval, against dashed lines at 0.70 (early stop) and 0.80 (final target). Specificity 0.86-0.92 is listed at right." width="760"></p>

*Out-of-fold sensitivity with cluster-bootstrap intervals for the two best single signals and the four candidates, with each one's specificity on contaminated matched samples. Dashed lines: 0.70 (early stop) and 0.80 (go/no-go target). Values: [source numbers, sections 5 and 6](numbers/phase5_diagnostic_numbers.md#6-checkpoint-3c-candidates-c1-c4).*

**Method (3c).** Four candidates were fixed and logged before computing (section 9, decision timeline). C1-C3 are OR rules over the signals, with thresholds chosen jointly on each training fold for the highest sensitivity at OR-specificity >= 0.90. C4 is a ridge logistic regression on five signals plus two state indicators, with its penalty chosen by inner leave-one-sample-out log-loss. Cross-validation and bootstrap were the same as for the single signals.

**What C1 catches.** C1 combines the two sides: it catches cells with too little erythroid soup through bimodality, and too much through the tools' disagreement.

| Mismatch | f 0.10 | f 0.05 |
| --- | --- | --- |
| w\_cell 0 (none of the erythroid soup) | 1.00 | — |
| w\_cell 0.25 | 0.50 | 0.46 |
| w\_cell 0.75 | 0 | 0 |
| w\_cell 1 (only erythroid soup) | 1.00 | — |

Strong mismatch in either direction is caught every time. Moderate mismatch is caught about half the time at w\_cell 0.25 and never at 0.75.

**Where it fails, by sample.**

- **Pool 24 (samples 33-35):** sensitivity 0.50, and specificity on matched negatives falls to 0.69-0.92. Its unusual native soup probably makes matched samples look mismatched, and real mismatch harder to separate.
- **Samples 36 and 37:** sensitivity 0.33, partly because their positives include the w\_cell 0.75 units nothing detects.
- **The other six samples:** sensitivity 0.75-1.00 at specificity 0.92-1.00.

**Adding more did not help.** C3 (adding the residual signal S2) matched C1's sensitivity with lower specificity, and the ridge model C4 did worse than the simple OR rule, though its AUROC was 0.821. More signals added noise, not coverage.

## 6. Comparison level: flags too much to be useful

At the comparison level C1 flagged 53 of 57 S2 failures (0.93), but also 108 of 191 comparisons where the correction worked (0.57). The criterion allowed at most 0.20 false alarms.

**Rule.** A one-group comparison is flagged if any of its group B samples is flagged, using each sample's own out-of-fold flag. Comparisons with a tool failure are not judged.

| C1 | S2 failures flagged | False alarms on S2 holds |
| --- | --- | --- |
| Matched scenarios (primary grid) | 3 / 7 | 41 / 124 |
| Mismatch scenarios | 50 / 50 | 67 / 67 |
| **All** | **53 / 57** | **108 / 191** |

By method and for all four candidates: [source numbers, section 6](numbers/phase5_diagnostic_numbers.md#6-checkpoint-3c-candidates-c1-c4).

The other candidates did no better: false alarms were 0.59 (C3), 0.69 (C2) and 0.73 (C4).

**Two reasons the false-alarm share is high.**

1. **Mismatch does not always harm DE.** Every mismatch comparison where the correction still passed S2 was flagged (67 / 67), because its samples are genuine sample-level positives. A sample-level detector cannot tell harmful mismatch from harmless mismatch.
2. **Several samples, several chances.** A comparison has 5-6 group B samples and is flagged if any one is a false positive. At C1's \~8% per-sample false-positive rate, a matched comparison is flagged with probability about 1 − 0.92^5-6 = 0.34-0.39, close to the 41 / 124 observed.

The second reason is structural: at the per-sample specificity reached here, any detector combined by "any sample flagged" raises false alarms on about a third of matched comparisons. Meeting the comparison criterion would need a different rule, which the frozen design did not specify and which was not tried.

## 7. Discussion

The result is negative and was reached by a rule set before the candidates were computed. Phase 5 does not show that mismatch is undetectable; it shows that the signals we could compute from real data did not detect it reliably enough to act on.

### What the negative result means

- **For users.** When the empty-droplet soup may not represent what entered the cells, we found no data-based check that tells a user whether their correction can be trusted. Strong mismatch leaves visible traces (bimodal contamination estimates, disagreeing tools, Hb with no clean cells). Moderate mismatch, the more realistic case, mostly does not.
- **For the benchmark.** Phase 4b's mismatch failure (M2) is therefore not just a simulated weakness that a careful user would spot. It is hard to see in the data the user has, which makes it more important to report.
- **A practical precaution, not a validated test.** Running both SoupX estimates, or more than one correction, and treating disagreement as a warning follows from these results: disagreement was the signal that caught w\_cell 1 (0.93). But a disagreement-based signal is part of C1, which did not reach the bar. Agreement between tools should not be read as evidence that the soup is representative.

### Why it might have failed

These are interpretations, not tested in Phase 5:

- **The signals are directional.** Each worked on one side of w\_cell = 0.5 and was blind on the other, and nothing covered w\_cell 0.75. A detector built from tool behaviour may only see the side where that tool visibly struggles.
- **Native soup differences look like mismatch.** Pool 24's Hb-poor native soup made matched samples look mismatched and lowered specificity, the same mechanism behind its earlier rho overshoot and E1 calls.
- **Development data was small where it mattered.** 11 physical samples, with pool 24 counting as three, give wide intervals: C1's bootstrap interval runs from 0.48 to 0.89 and crosses both bars. A larger sample set might have placed C1 on either side of 0.70.

### Why we did not rescue it

The early-stop rule existed to prevent exactly this: tuning candidates on development data until one passes. C1's interval reaching 0.89 is not evidence that it works, and running Tier 1 after a failed development stage would have spent \~41 hours of compute on a test the best candidate was unlikely to pass (its development sensitivity already sat below the 0.80 Tier 1 bar). Stopping keeps the negative result clean and citable.

## 8. Limitations and what was not done

- **Development only.** No Tier 1 data was generated, so no go/no-go criterion was ever judged. The result is "did not reach the bar in development", not "failed the held-out test".
- **One mismatch family.** Development mismatch varied only the erythroid share of the cells' soup. The planned unseen families (ExE endoderm as lysed type; cross-sample soup swaps) were never run, so we cannot say whether other kinds of mismatch are easier or harder to detect.
- **One base dataset.** All 11 samples come from one mouse embryo atlas, with pool 24 as an unusual triplet. Tier 2 (a second dataset, Phase 6.1) does not include the diagnostic.
- **Tal1 was not tested.** Criterion 5, flagging the Tal1 knockouts from Phase 3, was never reached, so the diagnostic was not applied to Tal1. Separately, the Phase 4 review (check 04zp) found that SoupX's 0.01 floor explains much of the Phase 3 knockout disagreement.
- **Comparison rule not explored.** Only the pre-specified "any group B sample flagged" rule was used. A rule weighing how many samples are flagged, or by how much, might do better, but was not designed or tested.
- **Signals depend on SoupX.** S1, S2 and (ii) all come from SoupX runs, the tools' clusters are data-derived, and the Hb marker set is the only user-supplied input. Signals from other tools or other marker knowledge were not tried.
- **Development ceiling.** 7 of 57 S2 failures arose without mismatch (c1\_f0.02), so the comparison criterion was capped at 0.877 in development regardless of the detector.

## 9. Reproducibility

Every decision is dated in `docs/decision_log.md` and every rule was committed before the result it governs. All steps ran in `ambient-r:0.4` under the 10 GiB cap, one R process per step.

### Decision timeline

| Date | Event | Commit(s) |
| --- | --- | --- |
| 2026-10-24 | Phase 5 closed; pack written | `22d43d3` |
| 2026-10-24 | 3c decisions logged before computing; 3c computed; early-stop rule triggered | `1456f79`, `e77e05e`, `567c1ba` |
| 2026-10-24 | 3b computed and logged | `3c62198`, `9277344` |
| 2026-10-24 | 3a accepted; ceiling note; 3b plan logged (and clarified) before computing | `5b5339e`, `70e7d9b` |
| 2026-10-24 | Availability rule; data-cluster methods on equal contamination; 3a v2 | `5293503`, `8bd2ff5`, `bf01fca` |
| 2026-10-24 | Step-3 rules and 3a definitions logged | `8280783`, `4eab90b` |
| 2026-10-24 | Step 2 fixes (check-script bug, missing Hb set); step 2 complete | `1a2c026` ... `6f21a94` |
| 2026-10-23 | Design agreed and frozen; step 2 code | `6fb057a`, `605d1f1` |
| 2026-10-23 | Design draft and feasibility checks 05a | `b171456` |
| 2026-10-21 | Phase 5 redesigned after Phase 4b | `f6a4cf1` |

### Compute

| What | Steps | Hours | Peak memory (GiB) |
| --- | --- | --- | --- |
| Step 2: data-cluster methods (168 mismatch units), 474 signal units, DE, checks | 645 | 15.9 | 6.04 |
| Data-cluster methods on 55 equal-contamination units | 56 | 2.61 | 5.95 |
| Checks, reruns, depth and tables | 40 | 1.38 | 5.13 |
| 3b and 3c | 2 | 0.02 | 0.17 |
| **Total** | **743** | **19.9** | **6.04** |

Tier 1 (\~33 h of method runs and \~8 h of generation) was not spent.

### Files

Every number in this report: [numbers/phase5_diagnostic_numbers.md](numbers/phase5_diagnostic_numbers.md). The frozen design, with dated amendments: [`docs/phase5_design.md`](../phase5_design.md). The chart in section 5 is drawn by `docs/figures/src/make_phase5_fig.py`. The scripts are `analysis/05_*.R` and `analysis/05c_*.R`, with checks `analysis/checks/05a_*`, `05b_*` and `05c_*`. Which script writes each results file: [decision log, "Where results/ files come from"](../decision_log.md#where-results-files-come-from).
