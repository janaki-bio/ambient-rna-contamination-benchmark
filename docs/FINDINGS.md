# Key findings in full

The seven findings summarised in the [README](../README.md#key-findings), each with its evidence and figure. Unfamiliar terms are explained in the [glossary](GLOSSARY.md); gene classes A, B and C are defined in the [README](../README.md#gene-classes).

A **false difference** means a gene falsely reported as different between groups. A **planted difference** is a change made on purpose to the cells' own RNA in one group, which a good method should find. The added soup is different: extra RNA laid over the cells, so any difference it creates is false. The class B counts are **false differences caused by the added soup**: a method's false differences with added soup minus its own on the same data without added soup, averaged over 5 splits (the reports call this the *excess*). "False differences" on its own means all of them, as in the share of reported differences that were false. The splits share samples, so the ranges over splits are not confidence intervals.

## Methods at a glance

How each approach did in every test, at c = 6. ✓ means it met the benchmark criterion for that test; ✗ means it did not. The sections below give the detail; all values are in the [source numbers](reports/numbers/phase4_benchmark_numbers.md) and the [stress-test numbers](reports/numbers/phase4b_stress_test_numbers.md).

| Approach | Matching soup: false differences caused by the added soup (2–20% added soup) | Planted differences in soup-rich genes kept (class C, 2–5%) | Strong mismatch: cells got none of the red-cell soup (10%) | Other mismatch levels | Equal contamination: new false calls (runs of 40, against its own baseline) | Equal contamination: planted differences in soup-rich genes kept (class C, against its own baseline) |
| --- | --- | --- | --- | --- | --- | --- |
| No correction | 43–364 | 70–75% | 205 | 146–285 | 1 against 1 | not judged |
| SoupX automatic | ✓ 5 or fewer | 72–73% | ✗ 182 | ✗ at 75% and 100%; ✓ at 25% | ✓ 1 against 1 | ✓ 72% against 75% |
| SoupX marker-guided | ✓ 5 or fewer | 47–50% | ✗ 160 | ✗ at 25% (10% soup); no result at 100%; ✓ otherwise | ✗ 6 against 1 | ✗ 46% against 75% |
| DecontX | ✓ 5 or fewer | 50–52% | ✗ 168 | ✗ at 100%; ✓ otherwise | ✗ 7 against 0 | unclear: 46% against 52% |
| OSCA subtraction | ✓ 5 or fewer | 47–50% | ✗ 165 | ✗ at 25% (10% soup); ✓ otherwise | ✓ 3 against 1 | ✗ 47% against 64% |
| OSCA gene filters | ✓ 0 (genes removed) | 0–6% | ✓ 0 | ✓ 0–2 | ✓ 0 against 1 | ✗ none kept |
| FastCAR (documented settings) | ✗ 54–67% of no correction's | 33% at 10% (not scored at 2–5%) | not scored | not scored | ✓ 0 against 0 | ✗ 43% against 66% |

How to read the columns:
- **False differences caused by the added soup** are counted among soup-rich genes with no planted difference (class B), averaged over 5 splits; a correction passes when it leaves 5 or fewer, or 10% or less of no correction's count.
- **Mismatch** levels are the red-blood-cell share of the soup that reached the cells; the empty droplets always had 50% (finding 1). "Other mismatch levels" covers 25%, 75% and 100% at 10% added soup, and 25% and 75% at 5%.
- **Equal contamination** (finding 6) gave both groups the same amount of extra soup. New false calls fail the test when a method has 3 or more extra runs with any false call. Planted differences kept compares class C recovery with the method's own run without added soup (the test also checks class A). DecontX was inconclusive: it kept class A, and its class C recovery fell by more than 5 percentage points on average but in only 2 of 5 splits.
- **OSCA filters** pass the false-difference tests only by discarding the genes, including genes with planted differences (finding 4).

## 1. When the empty-droplet soup misrepresents the soup in cells, correction can fail

- **The assumption.** All four correction configurations tested here estimate the soup's make-up from empty droplets, so they assume the soup inside cells is the same.
- **The test.** The soup reaching cells was made to differ from the empty-droplet soup, in four steps.
- **The result.** Every correction failed at some level, and when cells got none of the red-blood-cell RNA (0%), all of them did. Example: with 10% added soup and cells receiving none of the red-blood-cell RNA that made up half of the empty-droplet soup, SoupX automatic still reported 182 false differences caused by the added soup, against 205 with no correction (mean of 5 splits). A milder mismatch could be enough: at 5% added soup with 75% red-cell RNA in cells, SoupX automatic left 28 against 146.
- **Why it matters.** In real data the soup inside cells is not observed directly, and the diagnostic tested here (finding 7) did not reliably detect a mismatch.

<p align="center"><img src="figures/fig_mismatch.svg" alt="Bar chart in six panels, one per method: soup-rich genes with no planted difference (class B) falsely reported as different between groups (counts caused by the added soup), at 10% added soup, when the red-blood-cell share of the soup reaching the cells is 0%, 25%, 75% or 100% (the soup in empty droplets is always 50%). No correction: 195-285. All four corrections fail at 0% and differ at the other levels; marker-guided SoupX did not complete at 100%; OSCA filters stay at 0-2." width="820"></p>

**How to read the figure.**
- **Panels and bars.** Each panel is one method. Each bar is one level of mismatch: the share of red-blood-cell RNA in the soup that reached the cells, while the soup in empty droplets was always 50%. The amount of soup is fixed at 10%; only its make-up changes.
- **The 50% level is not shown.** At 50% the two soups match, which is the main benchmark at the same 10% of added soup, where every correction kept this count at 2 or fewer on average.
- **The yardstick.** The "No correction" bars (195–285) show how many false results the extra soup creates.
- **The y-axis.** Soup-rich genes with no planted difference (class B) falsely reported as different between groups, as counts caused by the added soup: the same 351–382 gene–cell-type pairs per split as in the main benchmark, hemoglobin genes excluded. These genes have no planted difference but are common in the added soup. Counted above each method's own count with no added soup; mean of 5 splits.
- **How to judge a correction.** Compare its bar with No correction at the same level. Near the dashed line means it worked; near No correction's height means it barely helped.

**Scorecard** (✓ holds, ✗ fails; values are the bar heights; same numbers as Table 19 in section 9.3 of the [main report](reports/phase4_report.md)):

| Soup that reached cells | No correction | SoupX automatic | SoupX marker-guided | DecontX | OSCA subtraction | OSCA filters |
|---|---|---|---|---|---|---|
| 0% red-cell (strong mismatch) | 205 | ✗ 182 | ✗ 160 | ✗ 168 | ✗ 165 | ✓ 0 |
| 25% (moderate) | 285 | ✓ 13 | ✗ 36 | ✓ 19 | ✗ 44 | ✓ 0 |
| *50% (match, main benchmark)* | – | *✓ ≤ 5* | *✓ ≤ 5* | *✓ ≤ 5* | *✓ ≤ 5* | *✓ 0* |
| 75% (moderate) | 266 | ✗ 117 | ✓ 1 | ✓ 4 | ✓ 1 | ✓ 0 |
| 100% (strong mismatch) | 195 | ✗ 188 | did not complete† | ✗ 45 | ✓ 2 | ✓ 0–2 |

†Marker-guided SoupX did not run to completion at 100%: its contamination estimate exceeded SoupX's own limit, so there is no result to score.

A correction **fails** when it leaves more than 5 genes *and* more than 10% of the No-correction count at that level. So DecontX's 19 at 25% still holds: 19 is under 10% of 285.

**Which genes are scored.** Class B here is the same gene set as in the main benchmark, defined from the planned soup (the composition of the soup in empty droplets). Scoring instead on the soup that actually reached the cells gives the same picture, with higher counts at 0% and 100% ([source numbers, section 6](reports/numbers/phase4b_stress_test_numbers.md#6-m2-direction-post-hoc-descriptive)).

FastCAR was also run in this test but is not scored here. As decided before scoring ([decision log](decision_log.md), 16 October 2026), its only judged test was the one with matching soup, which it failed (finding 3).

**What it shows.**
- **Every correction fails somewhere.** No tool is safe at every level of mismatch.
- **0% is the only level where all four configurations failed.** When cells got none of the red-cell RNA that the empty droplets suggested, corrections removed only a small part of the false differences. (It is not the worst level for every tool: SoupX automatic did slightly worse at 100%.)
- **Tools fail in different places.** SoupX automatic copes with 25% but not 75%; marker-guided SoupX and OSCA subtraction are the reverse. Tools differ in how they estimate the *amount* of soup, so a wrong recipe hurts each one differently.
- **The filters look perfect here, but at a cost.** They score 0–2 because they delete soup-rich genes outright, including genes with planted differences (see finding 4).
- **In real data the row is not known.** The soup inside cells is not observed directly, so a user does not know whether their data sits at 50% (fine) or 0% (correction barely helps). Finding 7 is the attempt to detect this.

<details>
<summary><b>What happens when a method subtracts the wrong profile: a worked example</b></summary>

The corrections tested here learn the soup's recipe from empty droplets and subtract that recipe from every cell. Suppose a group B cell picked up 10 units of extra soup, the tool estimates the amount correctly, and the empty-droplet recipe is 5 red-cell + 5 own-soup:

| What the cell actually got | Tool removes | Left behind |
|---|---|---|
| 50%: 5 red-cell + 5 own-soup | 5 red-cell + 5 own-soup | Nothing. Correct. |
| 0%: 0 red-cell + 10 own-soup | 5 red-cell + 5 own-soup | 5 units of own-soup genes |
| 100%: 10 red-cell + 0 own-soup | 5 red-cell + 5 own-soup | 5 units of red-cell genes, such as hemoglobin |

Only group B got extra soup, so whatever is left behind makes those genes falsely look higher in group B. Section 9.3 of the main report confirms that nearly all the false results in the failing cases were genes that looked higher in group B. The tool also removes what was never there, which can wipe out real signal in those genes.

Tools can misjudge the *amount* as well. Marker-guided SoupX measures it from hemoglobin, so at 0%, where cells received no extra hemoglobin, it concludes there is almost no soup and removes very little.
</details>

## 2. Without correction, false differences appear even at 2% extra soup

- **Genes falsely higher.** With 2% added soup in group B, 43 of 351–382 soup-rich gene–cell-type pairs with no planted difference (class B, about 1 in 8) were false differences caused by the added soup. At 20%, nearly all were (99%).
- **Genes falsely lower.** The added soup makes up part of each group B cell's RNA, so genes the soup lacks take up a smaller share and look lower. At 20% extra soup, 150–190 such genes per split were falsely reported as lower (a post hoc analysis; the chart under finding 4 shows how they compare with the other false calls).

<p align="center"><img src="figures/fig_false_positives.svg" alt="Line chart: soup-rich genes with no planted difference (class B) falsely reported as different between groups rise from 0 to about 364 for no correction and to about 240 for FastCAR as extra soup rises from 0% to 20%; four corrections stay at 5 or fewer; OSCA filters stay at 0." width="700"></p>

## 3. With a representative soup, correction tools remove almost all false differences

- **Four configurations pass.** OSCA subtraction, both SoupX modes and DecontX kept false differences among class B genes to 5 or fewer at every level of added soup, on average over the 5 splits. The worst single split was 11, for SoupX automatic at 20%.
- **Error rate on target.** Among all genes these four reported as different, 2–4% were false at every level of added soup, and 2–3% at 2–5%, against the nominal 5% used for every method.
- **FastCAR does not.** The tool designed for group comparisons, at its documented settings, left more than half of the false differences caused by the added soup at every level, 54–67% of no correction's (figure above).
- **The condition.** All of this is with the soup in empty droplets matching the soup in cells. Finding 1 shows what happens when it does not.

## 4. Gene filters remove false differences by throwing away genes with planted differences

- **How they work.** The OSCA book's filters drop genes that look ambient instead of correcting them, so class B genes are never reported (0 false differences caused by the added soup).
- **The cost.** They also drop soup-rich genes with a planted difference (class C): 6% of those planted differences were kept at 2% extra soup, and almost none from 5% on.
- **The blind spot.** Genes that falsely look lower (finding 2) do not look ambient, so the filters keep them. At 20% extra soup, 74–80% of the genes the filters still reported as different were false. At lower levels (2–5%) this stayed at 4–8%.

<p align="center"><img src="figures/fig_false_call_kinds.svg" alt="Stacked bar chart of all genes reported as different at 20% added soup. No correction: 62% genes more common in the soup, 12% diluted genes, 1% planted genes in the wrong direction, 25% true calls, of 1,632 calls. OSCA 10% filter: 77% diluted genes, 23% true calls, of 214. OSCA control-gene filter: 82% diluted genes, 18% true calls, of 182." width="700"></p>

*At 20% added soup the filters remove the ambient false calls, but the diluted genes they cannot see make up most of what they still report (shares of seed-mean totals, Table 9 of the main report).*

<p align="center"><img src="figures/fig_fdp.svg" alt="Line chart: the share of reported genes that are false rises to 75% for no correction and to 74-80% for the OSCA filters at 20% extra soup, while four corrections stay at 2-4%." width="700"></p>

## 5. Corrections keep only some planted differences in soup-rich genes, and differ in which

- **Why soup-rich genes are hard.** The soup always adds counts to group B. A soup-rich gene with a planted difference that was made higher in group B looks even higher; one made lower gets filled back in until the difference disappears.
- **No correction.** At 20% extra soup, it found every class C gene made higher in group B and none made lower.
- **Corrections.** They were more balanced but found only 32–70%, depending on the tool and on whether the gene was made higher or lower. At lower levels (2–5%) they kept 47–73% overall. At 2% added soup, the share of genes made higher vs made lower that each found was: SoupX automatic 74% vs 73%, DecontX 55% vs 49%, OSCA subtraction 47% vs 47%, marker-guided SoupX 47% vs 48%; no correction 86% vs 63%.
- **They differ.** DecontX leaves some soup behind (under-correction); OSCA subtraction and marker-guided SoupX remove some real signal (over-correction). SoupX automatic kept the most, but its lead disappeared when pool 24, the sample pool with the most ambient RNA, was reduced or removed, so no tool is a clear winner.

<p align="center"><img src="figures/report/phase4_F5_fold_change_bias.png" alt="F5: median class C fold-change bias against f at c = 1 and c = 6. No correction rises to about +1 log2 at f = 0.20; DecontX rises to about +0.26; SoupX automatic stays near 0; subtraction and marker-guided SoupX sit below 0 at c = 6. The lower panels repeat the corrections without None on their own scale." width="700"></p>

*How far each method misjudges the size of planted differences in soup-rich genes (median estimated minus planted log2 fold change). Above zero, soup is left behind (DecontX, and no correction); below zero, real signal is removed (OSCA subtraction and marker-guided SoupX at c = 6).*

<p align="center"><img src="figures/fig_real_changes.svg" alt="Bar chart: share of planted differences found at 20% extra soup. No correction finds all genes made higher in group B and none of the genes made lower; corrections find 48-70% of genes made higher and 32-46% of genes made lower; OSCA filters find none." width="700"></p>

## 6. Equal contamination in both groups is not automatically safe

- **The test.** Both groups received the same amount of extra soup, with no differences planted, across 40 runs (10 splits, the 5 main ones and 5 more, × 4 cell types).
- **The result.** Each sample's extra soup was built as in the main benchmark, half its own ambient RNA and half red-blood-cell RNA, so the two groups' soups still differed in make-up. SoupX marker-guided and DecontX then reported false differences in 6 and 7 of the 40 runs, against 1 and 0 without added soup. Every one of these calls went down in whichever group held two of the three pool 24 samples. The other tools stayed within 2 runs of their baseline.
- **The control.** When every sample was given the same added soup, the extra false differences largely disappeared: every method stayed within 2 runs of its baseline.
<p align="center"><img src="figures/fig_equal_contamination.svg" alt="Grouped bar chart of runs with any false call, out of 40, for seven methods in three settings: no added soup, equal contamination, and the same added soup in every sample. SoupX marker-guided: 1, 6, 3. DecontX: 0, 7, 2. Every other method stays within 2 runs of its no-added-soup count. Both failures are marked." width="700"></p>

- **Why it matters.** The counts are small, so this is a warning rather than a measured rate: matching the amount of contamination between groups may not be enough when samples' soups differ in make-up, which in real data they usually do.

## 7. No reliable warning for an unrepresentative soup could be built

- **The aim.** A check, using only signals available in real data, that flags samples whose soup is unrepresentative.
- **The bars.** In development, the best candidate had to flag at least 70% of mismatched samples while passing at least 90% of samples with matching soup, or the work would stop; this early-stop rule was set before the candidates were computed. The final target, on new held-out data, was 80% at 90%.
- **The result.** The best version reached 66% sensitivity at 92% specificity: it flagged 66% of mismatched samples while passing 92% of samples with matching soup. It caught strong mismatch and about half of moderate mismatch. Measured separately per comparison, it flagged 53 of 57 comparisons where correction failed, but also 108 of 191 where it worked (57%), including all 67 mismatched comparisons where correction still worked: a sample-level check cannot tell harmful mismatch from harmless.
<p align="center"><img src="figures/fig_phase5_candidates.svg" alt="Dot-and-interval chart of out-of-fold sensitivity: S1 bimodality 0.52, tools' automatic minus hemoglobin-guided 0.24, C1 0.66, C2 0.60, C3 0.66, C4 0.58, each with a wide cluster-bootstrap interval, against dashed lines at 0.70 (early stop) and 0.80 (final target). Specificity 0.86-0.92 is listed at right." width="700"></p>

- **The decision.** It fell short of the development threshold, so the work stopped there, before any held-out data was generated, rather than changing the rules after seeing the results. Details are in the [diagnostic report](reports/phase5_report.md).
