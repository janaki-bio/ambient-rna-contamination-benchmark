# Does ambient-RNA correction protect group comparisons in single-cell data?

**In this benchmark, yes when the ambient RNA in empty droplets matches the ambient RNA in cells; often not when the two differ.**

Four correction configurations (SoupX automatic, SoupX marker-guided, DecontX and OSCA subtraction) cut excess false differences from 43–155 to 5 or fewer on average, at 2–5% added ambient RNA with matching profiles. At 10% added ambient RNA they left 2 or fewer when the profiles matched, but 160–182, against 205 without correction, when the ambient RNA reaching the cells strongly differed from the empty-droplet profile. Matching profiles were built into the main simulation, and the tools were given the true cell types and marker genes, so the matched results are a best case.

At 2–5% added ambient RNA in group B, with matching profiles (main benchmark, with cells picking up six times as much ambient RNA as an empty droplet, c = 6). Class B: genes with no real change that are strongly common in ambient RNA, such as hemoglobin. Class C: genes with a real planted change that are moderately common in ambient RNA ([gene classes](#gene-classes)).

| Approach | Excess false differences among no-change ambient genes (class B; 351–382 gene–cell-type pairs per split) | Share of all reported differences that were false | Real-change ambient genes (class C) still found |
| --- | --- | --- | --- |
| No correction | 43–155 | 14–32% | 70–75%\* |
| Correction (SoupX automatic, SoupX marker-guided, DecontX, OSCA subtraction) | 5 or fewer on average | 2–3% | 47–73% |
| OSCA gene filters | 0 | 4–8% | 0–6% (the genes are removed) |

\*Higher overall recovery does not mean a more reliable comparison. At 2% added ambient RNA, no correction found 86% of genes made higher in group B but only 63% of those made lower, and it also reported 43 excess false differences. The corrections were more even between the two directions ([details](docs/FINDINGS.md#5-corrections-keep-only-some-real-changes-in-ambient-genes-and-differ-in-which)).

- **Excess false differences:** a net count, equal to a method's false calls with added ambient RNA minus its own false calls without it, averaged over 5 splits. A single split can be higher: SoupX automatic averaged 4.6 at 20% added soup, with one split at 11. Zero excess does not mean zero false calls. Counts add up four cell types, so a gene can count once per cell type. Hemoglobin genes are excluded from scoring, because two methods are told that hemoglobin genes are pure soup, which would give them an unfair advantage on exactly those genes. This also hides a cost: marker-guided SoupX widened or reversed some hemoglobin differences (section 5.6 of the [main report](docs/reports/phase4_report.md#56-correction-on-marker-genes)).
- **The share of reported differences that were false** is the observed false-discovery proportion, over all genes, at the same nominal 5% threshold for every method.
- **2–5%** is the share of a typical group B cell's total counts, after the addition, that comes from added ambient RNA. This is similar to the contamination difference between the two groups that SoupX estimated in the real Tal1 data of Phases 2–3, 1 to 4 percentage points.

**What was tested.** When one group of samples carries more ambient RNA than the other, genes common in that RNA can look higher in that group even though the cells have not changed. Hemoglobin RNA from broken red blood cells is the classic example. The benchmark starts from 11 healthy mouse embryo samples, splits them into two groups, plants known gene-expression changes, and adds ambient RNA to one group only. Every method then feeds the same sample-level (pseudobulk) comparison, which is scored against the planted answer. The known answer covers the planted changes and the added ambient RNA, not the ambient RNA already present in the original samples.

> **Manuscript:** Janaki Balasubramanian, *Ambient RNA correction can leave false group differences when empty droplets misrepresent contamination: a ground-truth benchmark* (in preparation).
>
> New to the terms? See the [glossary](docs/GLOSSARY.md).

---

## The problem

<p align="center">
  <img src="docs/figures/ambient_problem.svg" alt="Diagram. Top: droplets from group B hold more ambient RNA than droplets from group A, so an ambient gene such as hemoglobin looks higher in group B although the cells never changed. Bottom: correction tools estimate the ambient RNA from empty droplets and subtract it; this works when the ambient RNA in empty droplets matches the ambient RNA in cells, and fails when it differs strongly." width="820">
</p>

In droplet-based single-cell RNA sequencing, each droplet also captures RNA released by cells that broke open during sample preparation. This ambient RNA, or "soup", is counted as if the cell had made it, and when one group carries more of it, false differences follow; this has been reported in studies of mouse embryos, asthma, COVID-19 and dengue (see the [literature review](docs/reports/phase0_report.md)). Tools such as SoupX, DecontX, CellBender and FastCAR remove soup and are often run by default. **But removing soup does not guarantee a correct comparison:** a tool can leave a little soup behind, or remove some real signal. In the studies reviewed ([literature review](docs/reports/phase0_report.md), a targeted search), none combined planted, known changes; sample-level group comparisons; deliberately uneven contamination between groups; and correction tools and gene filters tested side by side.

## Aim and approach

**Aim.** To measure, against a known answer, whether ambient-RNA correction tools and gene filters protect comparisons between groups when one group carries more ambient RNA than the other.

**Objectives.** Measure how many false differences uneven ambient RNA creates without correction; test whether gene filters and correction tools remove them while keeping real changes, and whether correction itself creates new ones; find when correction stops working; and test whether a user could detect that from real data.

<p align="center"><img src="docs/figures/benchmark_pipeline.svg" alt="Diagram of how the benchmark works. Top row, build test data with a known answer: 1, 11 healthy mouse embryo samples with their empty droplets; 2, two fake groups A and B, balanced for age and batch, over 5 random splits; 3, 540 planted real changes in 4 cell types, half made higher in B and half lower; 4, extra soup added to group B, 0 to 20% of a typical cell's counts, half from red blood cells. Bottom row, test every method the same way: 5, handle the soup (no correction, two OSCA filters, OSCA subtraction, SoupX in two modes, DecontX, and FastCAR in the stress tests); 6, the same pseudobulk edgeR test for every method at a 5% false-discovery rate; 7, score against the known answer. A dashed box notes the stress tests and the Phase 5 diagnostic." width="820"></p>

<details>
<summary><b>Approach, step by step</b></summary>

1. **Real data as the starting point.** 11 healthy mouse embryo samples from a public atlas (Pijuan-Sala et al. 2019), at embryonic days 8.0 to 8.5, including their empty droplets.
2. **Fake groups.** The samples were split into a group A and a group B (5 and 6 samples), balanced for embryo age and sequencing batch. Five different random splits ("seeds") were used.
3. **A known answer.** Known changes were planted in four cell types: 540 genes per split, 140 of them in genes that are fairly common in ambient RNA. Half of the planted genes were made higher in group B than in group A, and half were made lower. Genes are scored by class (below).
4. **Extra soup in group B only.** Amounts ranged from 0% to 20% of a typical cell's RNA. Half of the added soup came from red blood cells.
5. **Every method, one shared test.** Methods in the main benchmark: no correction, the three approaches from the OSCA book, SoupX (two modes) and DecontX. FastCAR was added later, in the stress tests. Every method fed the same pseudobulk test (edgeR).
6. **Scoring** of every result against the known answer, which covers the planted changes and the added soup only. False differences in class B genes are counted as the excess over each method's own run with no added soup, because the ambient RNA already in the original samples is not known. Real changes in class C genes are scored directly: found, in the right direction, or not.
7. **Stress tests:** equal contamination in both groups; soup in cells that differs from soup in empty droplets; cell clusters found from the data instead of given.
8. **A diagnostic attempt:** a check for unrepresentative soup, built only from signals available in real data.

</details>

### Gene classes

Groups A and B are the samples being compared. Classes A, B and C are kinds of genes; the letters are unrelated.

| Class | How it was set up | In short | What a good method should report |
| --- | --- | --- | --- |
| **A: real change, not ambient** | Planted change, in a gene not common in ambient RNA (r ≤ 1) | Should be found (little ambient interference) | Different between groups (a real change) |
| **B: no change, ambient** | No real change, in a gene strongly common in the extra ambient RNA added to group B (r ≥ 10), with enough added counts to matter. Example: hemoglobin in non-blood cells | Should *not* be found (soup makes it look changed) | Not different between groups. Reporting it as different is a false positive |
| **C: real change, ambient** | Planted change, in a gene moderately common in ambient RNA (3 ≤ r < 10) | Should be found despite the ambient RNA | Different between groups (a real change). The hardest case, since filters may discard it |

Classes are set per cell type and per split, before any method runs. Genes outside these classes are also checked for false results. r is how much commoner a gene is in the added soup than in the cell type; see the figure below.

The figure below explains the settings the reports refer to: f (how much extra soup), c (how much soup a cell picks up), r (how soup-like a gene is) and w_cell (soup mismatch).

<details>
<summary><b>Show the settings explained (f, c, r, w_cell, scenario names)</b></summary>
<p align="center"><img src="docs/figures/parameters_explained.svg" alt="Explainer of f, c, r, w_cell and scenario names" width="820"></p>
</details>

The [decision log](docs/decision_log.md) records, with dates, when each judged statement and pass/fail rule was set and what results had been seen at the time. Analyses added after results were known are labelled post hoc in the reports.

## Key findings

A **false difference** below means a gene falsely reported as different between groups; counts are excess counts, as defined under the opening table. A **real change** means a change planted on purpose, which a good method should find. The **false-discovery proportion** is the share of all genes a method reported as different that were in fact false; all methods used the same nominal 5% false-discovery-rate threshold.

| Finding | Benchmark result | Why it matters |
| --- | --- | --- |
| 1. When the empty-droplet soup strongly misrepresented the soup in cells, correction left most false differences in place. | At 10% added soup, with cells receiving none of the red-blood-cell RNA in the empty-droplet soup: 160–182 excess false differences after the four correction configurations, against 205 without (mean of 5 splits). At moderate mismatch, results depended on the method; even at 5% added soup, SoupX automatic left 28 against 146 without correction. | Main contribution: tests directly what happens when the empty-droplet soup does not represent the soup in cells. |
| 2. Without correction, extra soup made unchanged genes look higher, and diluted others so they looked lower. | At 2% added soup, 43 of 351–382 no-change ambient gene–cell-type pairs (class B) were excess false differences; at 20%, 99%. At 20%, another 150–190 genes per split falsely looked lower, because the added soup takes up part of each cell's counts and dilutes the genes it lacks (post hoc). | Measures a known risk against a known answer. The false decreases were not reported in the studies reviewed. |
| 3. With a representative soup, four of five correction configurations removed nearly all false differences. | SoupX automatic, SoupX marker-guided, DecontX and OSCA subtraction: 5 or fewer excess false differences among class B genes at every level (mean of 5 splits; one split reached 11); observed false-discovery proportion 2–4% at every level (2–3% at 2–5% added soup), against the nominal 5%. FastCAR left more than half at every level (54–67% of no correction's excess). | Tests correction on the outcome that matters: differences reported between groups, not just ambient RNA removed. |
| 4. Gene filters removed false differences in ambient genes, but discarded real changes and missed false decreases. | 0 excess false differences among class B genes. Kept 6% of real changes in class C genes at 2% extra soup, almost none from 5%. False-discovery proportion 4–8% at 2–5% extra soup, 74–80% at 20%. | Measures the cost of filtering, and shows how zero false differences in one gene class can coexist with a high overall false-discovery proportion. |
| 5. Corrections kept only some real changes in ambient genes, and no tool was a clear winner. | 47–73% of class C real changes kept at 2–5% extra soup. At 20% without correction: 100% of genes made higher in group B found, 0% of those made lower. SoupX automatic kept the most, but its lead disappeared when pool 24, the sample pool with the most ambient RNA, was reduced or removed. | Measures what survives correction in group comparisons, and shows why genes made higher and lower should be reported separately. |
| 6. Equal amounts of contamination did not always give a fair comparison. | Both groups got the same amount of sample-specific soup and no real changes: false differences in 6 of 40 runs (10 splits × 4 cell types) with marker-guided SoupX and 7 of 40 with DecontX, against 1 and 0 without added soup. When every sample got the same added soup, the extra false differences largely disappeared. | Suggests that the make-up of the soup matters as well as its amount. The counts are small, so treat this as a warning, not a measured rate. |
| 7. The warning check tested here did not reliably detect a mismatched soup. | Per sample: 66% sensitivity at 92% specificity, against a development bar of 70% at 90% (the final target on new data, never tested, was 80%). Per comparison: flagged 53 of 57 comparisons where correction failed, but also 108 of 191 where it worked, including all 67 mismatched comparisons where correction still worked. | A negative result for this check, not evidence that a reliable check is impossible. |

"Studies reviewed" means the [literature review](docs/reports/phase0_report.md) and section 7.5 of the [main report](docs/reports/phase4_report.md).

### What happens when the soups do not match?

<p align="center"><img src="docs/figures/fig_mismatch.svg" alt="Bar chart in six panels, one per method: excess no-change ambient genes (class B) falsely reported as different between groups, at 10% added soup, when the red-blood-cell share of the soup reaching the cells is 0%, 25%, 75% or 100% (the soup in empty droplets is always 50%). No correction: 195-285. All four corrections fail at 0% and differ at the other levels; marker-guided SoupX did not complete at 100%; OSCA filters stay at 0-2." width="820"></p>

The amount of added ambient RNA is fixed at 10% in every bar; only its make-up changes. The share of red-blood-cell RNA in the soup that reached the cells runs from 0% to 100%, while the soup in empty droplets always had 50%. The matched 50% setting is the main benchmark run with the same genes and amounts, where all four correction configurations kept excess false differences at 2 or fewer on average.

The scorecard behind this figure, how to read it, and a worked example of what happens when a method subtracts the wrong profile are under [finding 1](docs/FINDINGS.md#1-when-the-empty-droplet-soup-misrepresents-the-soup-in-cells-correction-can-fail) in the full findings.

**All seven findings in full, with their figures:** [docs/FINDINGS.md](docs/FINDINGS.md).

## What this means if you compare groups in single-cell data

This guidance comes from one dataset under favourable conditions, so treat it as things to check, not rules.

- **When ambient RNA may differ between groups, don't treat the uncorrected comparison as definitive.** Even 2% added ambient RNA made about 1 in 8 strongly ambient genes look different.
- **Examine apparent decreases as well as increases.** In this benchmark, added ambient RNA made some unchanged genes look lower, and gene filters did not flag them. This does not mean any particular decrease in real data is false.
- **Treat ambient-gene filters as a warning flag, not a substitute for correction.** They avoid false differences in ambient genes by discarding those genes, including real changes.
- **If the conclusion depends on ambient genes, compare correction methods as a sensitivity check, not as validation.** Disagreement shows the conclusion depends on the method. Agreement does not prove the ambient profile was representative: in the strongest mismatch tested, all four missed the benchmark criterion in the same scenario.
- **Ask whether the empty droplets represent the ambient RNA in the cells.** If a fragile cell population breaks open unevenly, or samples were prepared differently, corrected results can still be wrong. None of the tools tested checks this, and the diagnostic tested here could not reliably detect it. One check you can run: whether the range of droplets a tool uses as empty (often those under about 100 UMIs) contains each sample's empty-droplet peak. In one pool here the peak sat at 516–588 UMIs, so the default range missed it.
- **For marker-guided SoupX, check the marker genes in every sample's ambient RNA.** Treat disagreement between its automatic and marker-guided estimates as a warning, not as proof of a mismatch.

## Limitations

- **One dataset:** 11 mouse embryo samples. Three of them (pool 24) are technical replicates of one cell suspension. The 5 random splits all reuse the same samples, so they are not independent.
- **Simulated contamination:** extra soup was added to real data, not produced in a lab.
- **Partial ground truth:** the known answer covers the planted changes and the added soup, not the ambient RNA already in the original samples.
- **Best-case tool settings:** the tools were given the true cell types and true marker genes. Giving SoupX and DecontX clusters found from the data instead did not make their results worse; the other methods were not tested this way.
- **Real changes in genes most common in ambient RNA (r ≥ 10) were never planted,** so the benchmark says nothing about those.
- **Unknown capture rate:** how much soup a cell picks up compared with an empty droplet (c) is unknown, so two values were tested: c = 6, which matches SoupX's automatic estimates on a different dataset (Tal1), and c = 1, equal capture. The headline results are at c = 6.
- **Tool failures at c = 1:** at 10% added soup, one sample's typical empty droplet grew to about 2,400 UMIs, so none fell below the 100-UMI cutoff the tools use for empty droplets, and the five methods that use that range could not run in the 3 of 5 splits that put this sample in group B. Their results for that scenario rest on the other 2 splits.
- **CellBender was not tested,** because it needs a GPU at this data size.

## Where to go next

| If you want to… | Start here |
| --- | --- |
| See all seven findings with their figures | [Key findings in full](docs/FINDINGS.md) |
| Look up a term | [Glossary](docs/GLOSSARY.md) |
| Read the reports, starting with the most important sections | [Reading guide](docs/reports/README.md) |
| Inspect the benchmark design, scoring and stress tests | [Main benchmark report](docs/reports/phase4_report.md) |
| Check where a number in the main report comes from | [Source numbers](docs/reports/numbers/phase4_benchmark_numbers.md) |
| Inspect the analysis code, and see how script names map to the reports | [Analysis scripts](analysis/README.md) |
| Rerun the benchmark or check the seed-1 outputs | [Reproduction guide](docs/REPRODUCE.md) |
| See which step list runs each part of the benchmark | [Scripts guide](scripts/README.md) |

An optional one-split rerun checks the pipeline against the seed-1 reference outputs (about 5 hours on a 6-core machine). It confirms that the computation reproduces exactly; it does not test whether the conclusions hold for other data. The reproduction guide has the commands, requirements and expected outputs, and the full benchmark instructions.

## Citation

A manuscript is in preparation, and an archived release with a DOI will follow. Until then, please cite this repository; GitHub's "Cite this repository" button gives the details from `CITATION.cff`.

## Use of AI tools

Claude Code (Anthropic) was used to assist with figure-generation scripts, code review and repository documentation. The author designed the benchmark, wrote the analysis code, made and documented the analytical decisions in the decision log, and checked the code and results.

## License

Code, including the figure scripts in `docs/figures/src/`: MIT License (see `LICENSE`). All other content of `docs/`: CC BY 4.0 (see `LICENSE-docs`).

## Contact

Questions and bug reports: please open an issue on this repository.
