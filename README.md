# Does ambient-RNA correction protect group comparisons in single-cell data?

**In this benchmark, yes when the ambient RNA in empty droplets matches the ambient RNA in cells; often not when the two differ.**

Four correction configurations (SoupX automatic, SoupX marker-guided, DecontX and OSCA subtraction) cut false differences caused by the added soup from 43–155 to 5 or fewer on average, at 2–5% added soup with matching profiles. At 10% added soup they left 2 or fewer when the profiles matched, but 160–182, against 205 without correction, when the ambient RNA reaching the cells lacked the red-blood-cell RNA that made up half of the empty-droplet profile. Matching profiles were built into the main simulation, and the tools were given the true cell types and marker genes, so the matched results are a best case. All results come from one dataset with simulated contamination.

**What was tested.** When one group of samples carries more ambient RNA (also called soup) than the other, genes common in that RNA can look higher in that group even though the cells have not changed. Hemoglobin RNA from broken red blood cells is the classic example. The benchmark starts from 11 healthy mouse embryo samples, splits them into two groups, plants known differences in the cells' own RNA, and adds ambient RNA to one group only. Every method then feeds the same sample-level (pseudobulk) comparison, which is scored against the planted answer. The added soup comes on top of the ambient RNA each sample already had (the original soup), and the known answer covers the planted differences and the added soup, not the original soup ([how the added soup is built, and why](#why-the-added-soup-is-built-this-way)).

The table shows the main benchmark at 2–5% added soup in group B, with matching profiles and cells picking up six times as much soup as an empty droplet (c = 6). Class B: soup-rich genes with no planted difference; hemoglobin is the clearest case, but hemoglobin genes are left out of the scores (see below). Class C: moderately soup-rich genes with a planted difference ([gene classes](#gene-classes)).

| Approach | Class B: false differences caused by the added soup (number, of 351–382 gene–cell-type pairs per split) | Share of all reported differences that were false (%) | Class C: planted differences still found (%) |
| --- | --- | --- | --- |
| No correction | 43–155 | 14–32% | 70–75%\* |
| Correction (SoupX automatic, SoupX marker-guided, DecontX, OSCA subtraction) | 5 or fewer on average | 2–3% | 47–73% |
| OSCA gene filters | 0 | 4–8% | 0–6% (the genes are removed) |

\*Higher overall recovery does not mean a more reliable comparison. At 2% added soup, no correction found 86% of genes made higher in group B but only 63% of those made lower, and it also reported 43 false differences caused by the added soup. The corrections were more even between the two directions ([details](docs/FINDINGS.md#5-corrections-keep-only-some-planted-differences-in-soup-rich-genes-and-differ-in-which)).

**Common misreadings**

- Zero false differences caused by the added soup means no more false calls than the method already made without added soup, not no false calls.
- The matched results assume that the empty droplets represent the cells' soup, and the tools were given the true cell types and marker genes. Neither is guaranteed in real data.
- The benchmark says nothing about real changes in genes extremely common in soup, such as hemoglobin in non-blood cells ([Limitations](#limitations)).

<details>
<summary><b>How to read the numbers: what each term and count means</b></summary>

| Term | What it means | Example |
| --- | --- | --- |
| **Original soup** | The ambient RNA each sample already had, in its cells and empty droplets, in both groups. It is not part of the known answer. | – |
| **Added soup** | Extra ambient RNA put into group B only, on top of the original soup: half each sample's own ambient RNA and half red-blood-cell RNA, added to both the cells and the empty droplets. The level is the share of a typical group B cell's counts, after the addition, that comes from it ([why it is built this way](#why-the-added-soup-is-built-this-way)). | At 2% added soup, 2% of a typical group B cell's counts come from the added soup. The 2–5% range is similar to the contamination difference between groups that SoupX estimated in the real Tal1 data (1 to 4 percentage points). |
| **Planted difference** | A change made on purpose to the cells' own RNA in one group. It is true, and a good method should find it. | 540 per split, in 4 cell types; half made higher in group B, half lower. |
| **Soup-rich gene** | A gene much commoner in the added soup than in the cell type: at least 10 times for class B, 3 to 10 times for class C. Set per cell type. | Hemoglobin in non-blood cells. |
| **False differences** | All genes a method reports as different between groups that have no planted difference, plus planted genes reported in the wrong direction. Some happen even without added soup, from noise or from the method itself. | – |
| **False differences caused by the added soup** | Among class B genes: a method's false differences with added soup, minus its own false differences on the same data without added soup. Averaged over 5 splits; summed over 4 cell types, so a gene can count once per cell type. The reports call this the *excess*; the findings table shortens it to *class B false differences*. | Made-up example: 3 without added soup and 8 with it gives 5 caused by the added soup. |
| **Share of reported differences that were false** | All false differences, over all genes, divided by all genes the method reported as different, at the same nominal 5% false-discovery-rate threshold for every method. The reports call this the observed false-discovery proportion (FDP). | No correction at 2–5% added soup: 14–32%. |
| **Planted differences still found** | The share of class C planted differences that a method reported as different, in the right direction. | Corrections at 2–5% added soup: 47–73%. |

- **Averages hide single splits.** SoupX automatic averaged 4.6 false differences caused by the added soup at 20% added soup, with one split at 11.

</details>

**Hemoglobin genes are left out of the scores,** because two methods are told that hemoglobin genes are pure soup, which would give them an unfair advantage on exactly those genes. This also hides a cost: marker-guided SoupX widened or reversed some hemoglobin differences (section 5.6 of the [main report](docs/reports/phase4_report.md#56-correction-on-marker-genes)).

> **Manuscript:** Janaki Balasubramanian, *Ambient RNA correction can leave false group differences when empty droplets misrepresent contamination: a ground-truth benchmark* (in preparation).
>
> New to the terms? See the [glossary](docs/GLOSSARY.md).

---

## The problem

<p align="center">
  <img src="docs/figures/ambient_problem.svg" alt="Diagram. Top: droplets from group B hold more ambient RNA than droplets from group A, so an ambient gene such as hemoglobin looks higher in group B although the cells never changed. Bottom: correction tools estimate the ambient RNA from empty droplets and subtract it; this works when the ambient RNA in empty droplets matches the ambient RNA in cells, and fails when it differs strongly." width="820">
</p>

In droplet-based single-cell RNA sequencing, each droplet also captures RNA released by cells that broke open during sample preparation. This ambient RNA, or "soup", is counted as if the cell had made it, and when one group carries more of it, false differences follow; this has been reported in studies of mouse embryos, asthma, COVID-19 and dengue (see the [literature review](docs/reports/phase0_report.md)). Tools such as SoupX, DecontX, CellBender and FastCAR remove soup and are often run by default. **But removing soup does not guarantee a correct comparison:** a tool can leave a little soup behind, or remove some real signal. In the studies reviewed ([literature review](docs/reports/phase0_report.md), a targeted search), none combined planted, known differences; sample-level group comparisons; deliberately uneven contamination between groups; and correction tools and gene filters tested side by side.

## Aim and approach

**Aim.** To measure, against a known answer, whether ambient-RNA correction tools and gene filters protect comparisons between groups when one group carries more ambient RNA than the other.

**Objectives.** Measure how many false differences uneven ambient RNA creates without correction; test whether gene filters and correction tools remove them while keeping planted differences, and whether correction itself creates new ones; find when correction stops working; and test whether a user could detect that from real data.

<p align="center"><img src="docs/figures/benchmark_pipeline.svg" alt="Diagram of how the benchmark works. Top row, build test data with a known answer: 1, 11 healthy mouse embryo samples with their empty droplets; 2, two fake groups A and B, balanced for age and batch, over 5 random splits; 3, plant differences: 540 genes in 4 cell types, half made higher in B and half lower; 4, extra soup added to group B, 0 to 20% of a typical cell's counts, half from red blood cells. Bottom row, test every method the same way: 5, handle the soup (no correction, two OSCA filters, OSCA subtraction, SoupX in two modes, DecontX, and FastCAR in the stress tests); 6, the same pseudobulk edgeR test for every method at a 5% false-discovery rate; 7, score against the known answer. A dashed box notes the stress tests and the Phase 5 diagnostic." width="820"></p>

The samples come from a public mouse embryo atlas (Pijuan-Sala et al. 2019); the 5 random splits are called seeds in the reports. Of the 540 planted differences per split, 140 are in moderately soup-rich genes (class C below). The benchmark scores two things: the false differences caused by the added soup in class B genes, and whether the planted differences in class C genes are found in the right direction.

### Why the added soup is built this way

- **Group B only:** that is the situation being tested, one group carrying more ambient RNA than the other, as when one condition has more broken cells.
- **Half each sample's own ambient RNA:** so the added soup looks like that sample's real ambient RNA, taken from its true empty droplets.
- **Half red-blood-cell RNA:** to imitate a fragile cell type that bursts more in one group. Red blood cells are in every sample, and their marker genes, the hemoglobins, are almost absent from the four tested cell types, so in those cell types they come almost only from soup: clean soup-rich genes, and the markers marker-guided SoupX needs. The original soup already contains red-blood-cell RNA, so this is realistic. Red blood cells are never one of the tested cell types.
- **Into the empty droplets as well as the cells:** correction tools learn the soup from empty droplets, so adding the same mix there shows the tools the soup that reached the cells, the matched case. The mismatch test breaks this on purpose: the empty droplets keep the half-and-half mix while the cells get a different one.
- **Level as a share of a cell's counts:** comparable across samples of different sizes, and the same quantity the correction tools estimate (a contamination fraction).

The half-and-half split itself is a fixed design choice, set before any method was run.

### Gene classes

Groups A and B are the samples being compared. Classes A, B and C are kinds of genes; the letters are unrelated.

| Class | How it was set up | What a good method should report |
| --- | --- | --- |
| **A: planted difference, not soup-rich** | A planted difference, in a gene no commoner in the added soup than in the cell type (r ≤ 1) | The difference. Little soup interferes, so this is the easy case |
| **B: no planted difference, soup-rich** | No planted difference, in a gene at least 10 times commoner in the added soup than in the cell type (r ≥ 10), with enough added counts to matter. Example: hemoglobin in non-blood cells (left out of the scores) | No difference. The soup makes it look different, so reporting it is a false positive |
| **C: planted difference, moderately soup-rich** | A planted difference, in a gene 3 to 10 times commoner in the added soup than in the cell type (3 ≤ r < 10) | The difference, despite the soup. The hardest case, since filters may discard it |

Classes are set per cell type and per split, before any method runs. Genes outside these classes are also checked for false results. The figure below explains r and the other settings the reports use: f (how much extra soup), c (how much soup a cell picks up) and w_cell (soup mismatch).

<details>
<summary><b>Show the settings explained (f, c, r, w_cell, scenario names)</b></summary>
<p align="center"><img src="docs/figures/parameters_explained.svg" alt="Explainer of f, c, r, w_cell and scenario names" width="820"></p>
</details>

The [decision log](docs/decision_log.md) records, with dates, when each judged statement and pass/fail rule was set and what results had been seen at the time. Analyses added after results were known are labelled post hoc in the reports.

## Key findings

Terms are as defined under the opening table (*How to read the numbers*). In this table, **class B false differences** are the false differences caused by the added soup among class B genes.

| Finding | Benchmark result | Why it matters |
| --- | --- | --- |
| 1. When the empty-droplet soup strongly misrepresented the soup in cells, correction left most class B false differences in place. | At 10% added soup, with cells receiving none of the red-blood-cell RNA in the empty-droplet soup: 160–182 class B false differences after the four correction configurations, against 205 without (mean of 5 splits). At moderate mismatch, results depended on the method; even at 5% added soup, with cells receiving 75% red-blood-cell RNA, SoupX automatic left 28 against 146 without correction. | Main contribution: tests directly what happens when the empty-droplet soup does not represent the soup in cells. |
| 2. Without correction, extra soup made unchanged genes look higher, and diluted others so they looked lower. | At 2% added soup, 43 of the 351–382 class B pairs (about 1 in 8) became class B false differences; at 20% added soup, 99% of them did. At 20% added soup, another 150–190 genes per split falsely looked lower, because the added soup takes up part of each cell's counts and dilutes the genes it lacks (post hoc). | Measures a known risk against a known answer. The false decreases were not reported in the studies reviewed. |
| 3. With a representative soup, four of five correction configurations removed nearly all class B false differences. | SoupX automatic, SoupX marker-guided, DecontX and OSCA subtraction: 5 or fewer class B false differences at every soup level (mean of 5 splits; one split reached 11); 2–4% of reported differences were false at every soup level (2–3% at 2–5% added soup), against the nominal 5%. FastCAR left more than half at every soup level (54–67% of no correction's count). | Tests correction on the outcome that matters: differences reported between groups, not just ambient RNA removed. |
| 4. Gene filters removed class B false differences, but discarded genes with planted differences and missed false decreases. | 0 class B false differences. Kept 6% of class C planted differences at 2% added soup, almost none from 5% added soup on. 4–8% of reported differences were false at 2–5% added soup, 74–80% at 20% added soup. | Measures the cost of filtering, and shows how zero class B false differences can coexist with a high share of reported differences that were false. |
| 5. Corrections kept only some planted differences in soup-rich genes, and no tool was a clear winner. | 47–73% of class C planted differences kept at 2–5% added soup. At 20% added soup without correction: 100% of genes made higher in group B found, 0% of those made lower. SoupX automatic kept the most, but its lead disappeared when pool 24, the sample pool with the most ambient RNA, was reduced or removed. | Measures what survives correction in group comparisons, and shows why genes made higher and lower should be reported separately. |
| 6. Equal amounts of contamination did not always give a fair comparison. | Both groups got the same level of added soup, built as in the main benchmark (so half of each sample's was its own ambient RNA), and no planted differences. Runs with any false difference: 6 of 40 (10 splits, the 5 main ones and 5 more, × 4 cell types) with marker-guided SoupX and 7 of 40 with DecontX, against 1 and 0 without added soup. When every sample got the same added soup, the extra false differences largely disappeared. | Suggests that the make-up of the soup matters as well as its amount. The counts are small, so treat this as a warning, not a measured rate. |
| 7. The warning check tested here did not reliably detect a mismatched soup. | Per sample: 66% sensitivity at 92% specificity, below the 70% at 90% it had to reach in development, so the work stopped there and the planned final test on new data (target 80%) was never run. Per comparison: it flagged nearly every comparison where correction failed (53 of 57), but also more than half of those where it worked (108 of 191), including all 67 mismatched comparisons where correction still worked. | A negative result for this check, not evidence that a reliable check is impossible. |

"Studies reviewed" means the [literature review](docs/reports/phase0_report.md) and section 7.5 of the [main report](docs/reports/phase4_report.md).

### What happens when the soups do not match?

<p align="center"><img src="docs/figures/fig_mismatch.svg" alt="Bar chart in six panels, one per method: soup-rich genes with no planted difference (class B) falsely reported as different between groups (counts caused by the added soup), at 10% added soup, when the red-blood-cell share of the soup reaching the cells is 0%, 25%, 75% or 100% (the soup in empty droplets is always 50%). No correction: 195-285. All four corrections fail at 0% and differ at the other levels; marker-guided SoupX did not complete at 100%; OSCA filters stay at 0-2." width="820"></p>

The amount of added soup is fixed at 10% in every bar; only its make-up changes. The share of red-blood-cell RNA in the soup that reached the cells runs from 0% to 100%, while the soup in empty droplets always had 50%. The matched 50% setting is the main benchmark run with the same genes and amounts, where all four correction configurations kept class B false differences at 2 or fewer on average.

The scorecard behind this figure, how to read it, and a worked example of what happens when a method subtracts the wrong profile are under [finding 1](docs/FINDINGS.md#1-when-the-empty-droplet-soup-misrepresents-the-soup-in-cells-correction-can-fail) in the full findings.

**All seven findings in full, with their figures:** [docs/FINDINGS.md](docs/FINDINGS.md).

## What this means if you compare groups in single-cell data

This guidance comes from one dataset under favourable conditions, so treat it as things to check, not rules.

- **When ambient RNA may differ between groups, don't treat the uncorrected comparison as definitive.** In this benchmark, 2% added soup made about 1 in 8 soup-rich genes with no planted difference look different.
- **Examine apparent decreases as well as increases.** In this benchmark, added soup made some unchanged genes look lower, and gene filters did not flag them. This does not mean any particular decrease in real data is false.
- **Treat ambient-gene filters as a warning flag, not a substitute for correction.** They avoid false differences in ambient genes by discarding those genes, including real changes.
- **If the conclusion depends on ambient genes, compare correction methods as a sensitivity check, not as validation.** Disagreement shows the conclusion depends on the method. Agreement does not prove the ambient profile was representative: when the cells' ambient RNA lacked the red-blood-cell RNA in the empty-droplet profile, all four missed the benchmark criterion together.
- **Ask whether the empty droplets represent the ambient RNA in the cells.** If a fragile cell population breaks open unevenly, or samples were prepared differently, corrected results can still be wrong. None of the tools tested checks this, and the diagnostic tested here could not reliably detect it.
- **Check that each tool's soup profile comes from real empty droplets.** Tools often treat droplets under about 100 UMIs as empty. In one pool here the empty-droplet peak sat at 516–588 UMIs, so the default range missed it and the profile came from a low-count tail that is only about half soup-like. This checks the quality of the soup profile, not mismatch: the peak also sat outside the default range in 24% of contaminated samples whose soup matched (Phase 5, signal S5).
- **For marker-guided SoupX, check the marker genes in every sample's ambient RNA.** Treat disagreement between its automatic and marker-guided estimates as a warning, not as proof of a mismatch.

## Limitations

- **One dataset:** 11 mouse embryo samples. Three of them (pool 24) are technical replicates of one cell suspension. The 5 random splits all reuse the same samples, so they are not independent, and the ranges over splits given throughout are not confidence intervals.
- **Simulated contamination:** extra soup was added to real data, not produced in a lab.
- **Partial ground truth:** the known answer covers the planted differences and the added soup, not the original soup already in the samples.
- **Best-case tool settings:** the tools were given the true cell types and true marker genes. Giving SoupX and DecontX clusters found from the data instead did not make their results worse; the other methods were not tested this way.
- **No differences were planted in genes most common in soup (r ≥ 10), such as hemoglobin in non-blood cells,** so the benchmark says nothing about real changes in those genes.
- **Unknown capture rate:** how much soup a cell picks up compared with an empty droplet (c) is unknown, so two values were tested: c = 6, which matches SoupX's automatic estimates on a different dataset (Tal1), and c = 1, equal capture. The headline results are at c = 6.
- **The 2–5% range comes from one dataset and one tool:** it matches the contamination difference SoupX estimated between groups in the Tal1 data, so it is not independent of a tool being tested.
- **Tool failures at c = 1:** at 10% added soup, every empty droplet of one sample gained about 118 times its own count, so even a droplet with a single UMI ended above the 100-UMI cutoff the tools use for empty droplets, and the five methods that use that range could not run in the 3 of 5 splits that put this sample in group B. Their results for that scenario rest on the other 2 splits.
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

An optional one-split rerun checks the pipeline against the seed-1 reference outputs (about 5 hours on a 6-core machine). A second optional rerun checks the soup-mismatch stress test on the same split (about 6.5 hours more). Both confirm that the computation reproduces exactly; they do not test whether the conclusions hold for other data. The reproduction guide has the commands, requirements and expected outputs, and the full benchmark instructions.

## Citation

A manuscript is in preparation, and an archived release with a DOI will follow. Until then, please cite this repository; GitHub's "Cite this repository" button gives the details from `CITATION.cff`.

## Use of AI tools

Claude Code (Anthropic) was used to assist with figure-generation scripts, code review and repository documentation. The author designed the benchmark, wrote the analysis code, made and documented the analytical decisions in the decision log, and checked the code and results.

## License

Code, including the figure scripts in `docs/figures/src/`: MIT License (see `LICENSE`). All other content of `docs/`: CC BY 4.0 (see `LICENSE-docs`).

## Contact

Questions and bug reports: please open an issue on this repository.
