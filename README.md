# Does ambient-RNA correction protect group comparisons in single-cell data?

**In this benchmark, yes when the ambient RNA in empty droplets matches the ambient RNA in cells; can fail badly when the two differ.**

Four correction configurations (SoupX automatic, SoupX marker-guided, DecontX and OSCA subtraction) cut false differences caused by the added soup from 43–155 to 5 or fewer on average, at 2–5% added soup, when the soup in empty droplets matched the soup in the cells (matching soup). At 10% added soup they left 2 or fewer with matching soup, but 160–182, against 205 without correction, when the ambient RNA reaching the cells lacked the red-blood-cell RNA that made up half of the empty-droplet profile.

> [!IMPORTANT]
> Results with matching soup are a best case: matching soup was built into the main simulation, and the tools were given the true cell types and marker genes. All results come from one dataset with simulated contamination.

## At a glance

**What was tested.** Cells that break open during sample preparation release RNA, called ambient RNA or soup, which every droplet captures, empty or not. When one group of samples carries more of it than the other, genes common in that RNA can look higher in that group even though the cells have not changed. Hemoglobin RNA from broken red blood cells is the classic example. The benchmark starts from 11 healthy mouse embryo samples, splits them into two groups, plants known differences in the cells' own RNA, and adds ambient RNA to one group only. Every method then feeds the same sample-level (pseudobulk) comparison, which is scored against the planted answer. The added soup comes on top of the ambient RNA each sample already had (the original soup), and the known answer covers the planted differences and the added soup, not the original soup ([how the added soup is built](#how-the-benchmark-works)).

The table shows the main benchmark at 2–5% added soup in group B, with matching soup and cells picking up six times as much soup as an empty droplet (c = 6). Class B: soup-rich genes with no planted difference; hemoglobin is the clearest case, but hemoglobin genes are left out of the scores (see below). Class C: moderately soup-rich genes with a planted difference ([gene classes](#how-the-benchmark-works)).

| Approach | Class B: false differences caused by the added soup (number, of 351–382 gene–cell-type pairs per split) | Share of all reported differences that were false (%) | Class C: planted differences still found (%) |
| --- | --- | --- | --- |
| No correction | 43–155 | 14–32% | 70–75%\* |
| Correction (SoupX automatic, SoupX marker-guided, DecontX, OSCA subtraction) | 5 or fewer on average | 2–3% | 47–73% |
| OSCA gene filters | 0 | 4–8% | 0–6% (the genes are removed) |

\*No correction's higher recovery is lopsided: at 2% added soup it found 86% of genes made higher in group B but only 63% of those made lower. The corrections were more even ([details](docs/FINDINGS.md#5-corrections-keep-only-some-planted-differences-in-soup-rich-genes-and-differ-in-which)).

### How to read the numbers

**Common misreadings**

- Zero false differences caused by the added soup means no more false calls than the method already made without added soup, not no false calls.
- Results with matching soup show what correction does when the empty droplets represent the cells' soup and the tools know the true cell types and marker genes. Neither is guaranteed in real data.
- The benchmark says nothing about real changes in genes extremely common in soup, such as hemoglobin in non-blood cells ([Limitations](#limitations)).

<details>
<summary><b>What each term and count means</b></summary>

| Term | What it means | Example |
| --- | --- | --- |
| **Original soup** | The ambient RNA each sample already had, in its cells and empty droplets, in both groups. It is not part of the known answer. | – |
| **Added soup** | Extra ambient RNA put into group B only, on top of the original soup: half each sample's own ambient RNA and half red-blood-cell RNA, added to both the cells and the empty droplets. The level is the share of a typical group B cell's counts, after the addition, that comes from it ([why it is built this way](#how-the-benchmark-works)); a share, so levels compare across samples of different sizes and match the contamination fraction the tools estimate. | At 2% added soup, 2% of a typical group B cell's counts come from the added soup. The 2–5% range is similar to the contamination difference between groups that SoupX estimated in the real Tal1 data (1 to 4 percentage points). |
| **Planted difference** | A change made on purpose to the cells' own RNA in one group. It is true, and a good method should find it. | 540 per split, in 4 cell types; half made higher in group B, half lower. |
| **Soup-rich gene** | A gene much commoner in the added soup than in the cell type: at least 10 times for class B, 3 to 10 times for class C. Set per cell type. | Hemoglobin in non-blood cells. |
| **False differences** | All genes a method reports as different between groups that have no planted difference, plus planted genes reported in the wrong direction. Some happen even without added soup, from noise or from the method itself. | – |
| **False differences caused by the added soup** | Among class B genes: a method's false differences with added soup, minus its own false differences on the same data without added soup. Averaged over 5 splits; summed over 4 cell types, so a gene can count once per cell type. The reports call this the *excess*; the findings table shortens it to *class B false differences*. | Made-up example: 3 without added soup and 8 with it gives 5 caused by the added soup. |
| **Share of reported differences that were false** | All false differences, over all genes, divided by all genes the method reported as different, at the same nominal 5% false-discovery-rate threshold for every method. The reports call this the observed false-discovery proportion (FDP). | No correction at 2–5% added soup: 14–32%. |
| **Planted differences still found** | The share of class C planted differences that a method reported as different, in the right direction. | Corrections at 2–5% added soup: 47–73%. |

- **Averages hide single splits.** SoupX automatic averaged 4.6 false differences caused by the added soup at 20% added soup, with one split at 11.
- **More terms** are in the [glossary](docs/GLOSSARY.md).

</details>

> [!NOTE]
> **Hemoglobin genes are left out of the scores,** because two methods are told that hemoglobin genes are pure soup, which would give them an unfair advantage on exactly those genes. This also hides a cost: marker-guided SoupX widened or reversed some hemoglobin differences (section 5.6 of the [main report](docs/reports/phase4_report.md#56-correction-on-marker-genes)).


---

## The problem

<details>
<summary><b>Show the problem</b></summary>

<p align="center">
  <img src="docs/figures/ambient_problem.svg" alt="Diagram. Top: droplets from group B hold more ambient RNA than droplets from group A, so an ambient gene such as hemoglobin looks higher in group B although the cells never changed. Bottom: correction tools estimate the ambient RNA from empty droplets and subtract it; this works when the ambient RNA in empty droplets matches the ambient RNA in cells, and fails when it differs strongly." width="820">
</p>

Soup in a droplet with a cell is counted as if the cell had made it, and false differences between groups carrying different amounts have been reported in studies of mouse embryos, asthma, COVID-19 and dengue (see the [literature review](docs/reports/phase0_report.md)). Tools such as SoupX, DecontX, CellBender and FastCAR remove soup and are often run by default. **But removing soup does not guarantee a correct comparison:** a tool can leave a little soup behind, or remove some real signal. In the studies reviewed (a targeted search), none combined planted, known differences; sample-level group comparisons; deliberately uneven contamination between groups; and correction tools and gene filters tested side by side.

</details>

## How the benchmark works

<details>
<summary><b>Show how the benchmark works: design, added soup, gene classes</b></summary>

<p align="center"><img src="docs/figures/benchmark_pipeline.svg" alt="Diagram of how the benchmark works. Top row, build test data with a known answer: 1, 11 healthy mouse embryo samples with their empty droplets; 2, two fake groups A and B, balanced for age and batch, over 5 random splits; 3, plant differences: 540 genes in 4 cell types, half made higher in B and half lower; 4, extra soup added to group B, 0 to 20% of a typical cell's counts, half from red blood cells. Bottom row, test every method the same way: 5, handle the soup (no correction, two OSCA filters, OSCA subtraction, SoupX in two modes, DecontX, and FastCAR in the stress tests); 6, the same pseudobulk edgeR test for every method at a 5% false-discovery rate; 7, score against the known answer: false differences caused by the added soup (class B) and planted differences kept (class C). A dashed box notes the stress tests and the Phase 5 diagnostic." width="820"></p>

The samples come from a public mouse embryo atlas ([Pijuan-Sala et al. 2019](#references)); the 5 random splits are called seeds in the reports. Of the 540 planted differences per split, 140 are in moderately soup-rich genes (class C below). The benchmark scores two things: the false differences caused by the added soup in class B genes, and whether the planted differences in class C genes are found in the right direction.

### The added soup

<p align="center"><img src="docs/figures/soup_mix.svg" alt="Diagram in two rows. Top, what the benchmark adds to group B: an added soup, half soup like the sample's own and half soup from burst red blood cells, goes into the empty droplets (soup only, where tools learn the soup) and into the droplets with a cell (the cell's own RNA plus soup); correction tools assume the soup in cells has the same mix as the soup in empty droplets. Bottom, at 10% added soup: with the same mix (main benchmark), tools subtract the mix they learned, which matches the cells' soup, and 2 or fewer class B false differences are left; with a different mix (mismatch test), the cells get no red-blood-cell soup, tools subtract the wrong mix, and 160-182 are left, against 205 without correction." width="820"></p>

The added soup is half each sample's own soup, so it looks like that sample's real soup, and half red-blood-cell RNA, to imitate a fragile cell type bursting more in one group. Red-blood-cell RNA is already in these samples' original soup, and its hemoglobin genes are almost absent from the four tested cell types, which makes them clean test genes and gives marker-guided SoupX its markers. It goes into the empty droplets as well as the cells, because the tools learn the soup from empty droplets.

### Gene classes

Groups A and B are the samples being compared. Classes A, B and C are kinds of genes; the letters are unrelated.

| Class | Planted difference? | How soup-rich (r: share in the added soup ÷ share in the cell type) | A good method reports |
| --- | --- | --- | --- |
| **A** | Yes | No more common in the soup (r ≤ 1) | The difference (the easy case) |
| **B** | No | At least 10 times (r ≥ 10), with at least 10 expected added counts per group B sample at 10% added soup. Example: hemoglobin in non-blood cells (not scored) | No difference; reporting one is a false positive |
| **C** | Yes | 3 to 10 times (3 ≤ r < 10) | The difference, despite the soup (the hardest case; filters may discard it) |

Classes are set per cell type and per split, before any method runs. Genes outside these classes, including those between classes A and C (1 < r < 3), are also checked for false results. The figure below explains r and the other settings the reports use: f (how much extra soup), c (how much soup a cell picks up) and w_cell (soup mismatch).

<details>
<summary><b>Show the settings explained (f, c, r, w_cell, scenario names)</b></summary>
<p align="center"><img src="docs/figures/parameters_explained.svg" alt="Explainer of f, c, r, w_cell and scenario names" width="820"></p>
</details>

The [decision log](docs/decision_log.md) records, with dates, when each judged statement and pass/fail rule was set and what results had been seen at the time. Analyses added after results were known are labelled post hoc in the reports.

</details>

## Key findings

Terms are as defined under [How to read the numbers](#how-to-read-the-numbers). **Class B false differences** are the false differences caused by the added soup among class B genes, and **matching soup** means the empty droplets hold the same soup mix as the cells; unless stated, values are means of the 5 splits. The evidence for each finding is in [FINDINGS.md](docs/FINDINGS.md), under the same number.

**1. When the empty-droplet soup strongly misrepresented the soup in cells, correction left most class B false differences in place.** This is the main contribution. At 10% added soup, with cells receiving none of the red-blood-cell RNA that made up half of the empty-droplet soup, the four corrections left 160–182, against 205 without correction and 2 or fewer with matching soup.

<details>
<summary>At moderate mismatch</summary>

Results depended on the method: at 5% added soup, with cells receiving 75% red-blood-cell RNA, SoupX automatic left 28 against 146 without correction. The figure below shows every level at 10% added soup.

</details>

<p align="center"><img src="docs/figures/fig_mismatch.svg" alt="Bar chart in six panels, one per method: soup-rich genes with no planted difference (class B) falsely reported as different between groups (counts caused by the added soup), at 10% added soup, when the red-blood-cell share of the soup reaching the cells is 0%, 25%, 75% or 100% (the soup in empty droplets is always 50%). No correction: 195-285 (205 at 0%). All four corrections fail at 0% and differ at the other levels; marker-guided SoupX did not complete at 100%; OSCA filters stay at 0-2." width="820"></p>

The amount of added soup is fixed at 10% in every bar; only its make-up changes. The share of red-blood-cell RNA in the soup that reached the cells runs from 0% to 100%, while the soup in empty droplets always had 50%. The 50% setting, matching soup, is the main benchmark. The scorecard behind this figure, how to read it, and a worked example of what happens when a method subtracts the wrong profile are under [finding 1](docs/FINDINGS.md#1-when-the-empty-droplet-soup-misrepresents-the-soup-in-cells-correction-can-fail) in the full findings.

**2. Without correction, extra soup made unchanged genes look higher, and diluted others so they looked lower.** At 2% added soup, 43 of the 351–382 class B pairs (about 1 in 8) became false differences, and at 20% added soup 99% did; at 20%, another 150–190 genes per split falsely looked lower (post hoc), false decreases not reported in the studies reviewed.

**3. With matching soup, four of five correction configurations removed nearly all class B false differences.** SoupX automatic, SoupX marker-guided, DecontX and OSCA subtraction left 5 or fewer at every level from 2% to 20% added soup, with 2–4% of their reported differences false; FastCAR, tested in the stress tests, left 54–67% of no correction's count.

**4. Gene filters removed class B false differences, but discarded genes with planted differences and missed false decreases.** They left 0 class B false differences, but kept 6% of class C planted differences at 2% added soup and almost none from 5% on; at 20% added soup, 74–80% of what they reported was false.

<details>
<summary>What the filters miss</summary>

Those false results at 20% added soup were mostly genes falsely lower from dilution, which the filters do not remove ([report §5.1](docs/reports/phase4_report.md#51-false-discoveries-beyond-class-b-dilution)). At 2–5% added soup, 4–8% of reported differences were false. Zero class B false differences can coexist with many false results.

</details>

**5. Corrections kept only some planted differences in soup-rich genes, and no tool was a clear winner.** They kept 47–73% of class C planted differences at 2–5% added soup. SoupX automatic kept the most, but its lead disappeared when pool 24, the pool with the most ambient RNA, was reduced or removed.

<details>
<summary>Higher against lower</summary>

Without correction at 20% added soup, 100% of genes made higher in group B were found and 0% of those made lower. The corrections were more even but still lost more of the genes made lower: SoupX automatic, for example, found 70% of those made higher and 46% of those made lower. Report genes made higher and lower separately.

</details>

**6. Equal amounts of contamination did not always give a fair comparison.** With the same level of added soup in both groups and no planted differences, marker-guided SoupX and DecontX reported false differences in 6 and 7 of 40 runs (10 splits, the 5 main ones and 5 more, × 4 cell types), against 1 and 0 without added soup; with an identical soup mix in every sample, the extra false differences largely disappeared. The counts are small, so treat this as a warning, not a measured rate.

**7. The warning check tested here did not reliably detect a mismatched soup, and raised many false alarms.** It reached 66% sensitivity at 92% specificity per sample, below the 70% development bar; per comparison it flagged 53 of 57 failures but also 108 of 191 working comparisons, including all 67 mismatched comparisons where correction still worked. This is a negative result for this check, not proof that none can work.

"Studies reviewed" means the [literature review](docs/reports/phase0_report.md) and section 7.5 of the [main report](docs/reports/phase4_report.md).

## What this means if you compare groups in single-cell data

<details>
<summary><b>Show the guidance</b></summary>

This guidance comes from one dataset under favourable conditions, so treat it as things to check, not rules.

- **Don't treat an uncorrected comparison as definitive when ambient RNA may differ between groups.** Here, 2% added soup made about 1 in 8 soup-rich genes with no planted difference look different.
- **Examine decreases as well as increases.** Added soup made some unchanged genes look lower, and gene filters did not flag them.
- **Treat ambient-gene filters as a warning flag, not a correction.** They avoid false differences by discarding the genes, including real changes.
- **Compare correction methods as a sensitivity check, not as validation.** Agreement does not prove the soup profile was right: when the cells' soup lacked the red-blood-cell RNA in the empty-droplet profile, all four left 160–182 false differences, against 205 without correction.
- **Ask whether the empty droplets represent the soup in the cells,** for example if a fragile cell type bursts unevenly or samples were prepared differently. None of the tools tested checks this, and the diagnostic tested here could not reliably detect it.
- **Check that each tool's soup profile comes from real empty droplets.** Tools often treat droplets under about 100 UMIs as empty; in one pool here the empty-droplet peak sat at 516–588 UMIs.
- **For marker-guided SoupX, check the marker genes in every sample's soup,** and treat disagreement with SoupX's automatic estimate as a warning, not proof of a mismatch.

</details>

## Limitations

- **One dataset:** 11 mouse embryo samples and four tested cell types; no second dataset was run. Three of them (pool 24) are technical replicates of one cell suspension. The 5 random splits all reuse the same samples, so they are not independent, and the ranges over splits given throughout are not confidence intervals.
- **Simulated contamination:** extra soup was added to real data, not produced in a lab. Every cell received the same expected amount of added soup, whatever its size, and the planted differences were made in the cells only: in real data a gene that rises in a cell type also rises slightly in the soup, so correction could remove part of a true difference, which this benchmark does not test ([report §7.7](docs/reports/phase4_report.md#77-limitations)).
- **Partial ground truth:** the known answer covers the planted differences and the added soup, not the original soup already in the samples.
- **Best-case tool settings:** the tools were given the true cell types and true marker genes. Giving SoupX and DecontX clusters found from the data instead did not make their results worse; the other methods were not tested this way.
- **No differences were planted in genes most common in soup (r ≥ 10), such as hemoglobin in non-blood cells,** so the benchmark says nothing about real changes in those genes.
- **Unknown capture rate:** how much soup a cell picks up compared with an empty droplet (c) is unknown, so two values were tested: c = 6, which matches SoupX's automatic estimates on a different dataset (Tal1), and c = 1, equal capture. The headline results are at c = 6.
- **The 2–5% range comes from one dataset and one tool:** it matches the contamination difference SoupX estimated between groups in the Tal1 data, so it is not independent of a tool being tested.
- **Tool failures at c = 1:** at 10% added soup, one sample's empty droplets grew too large for the tools' empty-droplet range, so five methods could not run in the 3 of 5 splits that put it in group B; their results there rest on 2 splits ([report §5.5](docs/reports/phase4_report.md#55-results-at-c--1-and-tool-failures)).
- **One kind of mismatch:** the only mismatch tested was in red-blood-cell RNA. How often, and how strongly, the soup in empty droplets misrepresents the soup in cells in real data was not measured, so how much finding 1 matters in practice is unknown.
- **The red-blood-cell share of the added soup was fixed at 50%** before any method was run and was not varied (only a check of class sizes tried other shares); the mismatch test varied only the share reaching the cells.
- **One test for group differences:** every method fed the same pseudobulk edgeR test; other tests, and adding each sample's contamination to the model as a covariate, were not tried.
- **CellBender was not tested,** because it needs a GPU at this data size.
- **Clusters found from the data were checked under an earlier software image:** that stress test has not been rerun with the current image, whose clustering package (Seurat) changed version ([reproduction guide](docs/REPRODUCE.md)).

## Where to go next

<details>
<summary><b>Show where to go next</b></summary>

| If you want to… | Start here |
| --- | --- |
| See all seven findings with their figures | [Key findings in full](docs/FINDINGS.md) |
| Look up a term | [Glossary](docs/GLOSSARY.md) |
| Read the reports, or check where a number comes from | [Reading guide](docs/reports/README.md), [source numbers](docs/reports/numbers/phase4_benchmark_numbers.md) |
| Inspect the code or rerun the benchmark | [Analysis scripts](analysis/README.md), [reproduction guide](docs/REPRODUCE.md) |

Two optional reruns, about 5 and 6.5 hours, check that the pipeline reproduces the seed-1 reference outputs exactly; they do not test whether the conclusions hold for other data.

</details>

## References

<details>
<summary><b>Show the references</b></summary>

Methods and data used in the benchmark. The full literature review is in the [Phase 0 report](docs/reports/phase0_report.md#references).

- Young M.D., Behjati S. (2020). SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. *GigaScience* 9, giaa151. [doi:10.1093/gigascience/giaa151](https://doi.org/10.1093/gigascience/giaa151)
- Yang S. et al. (2020). Decontamination of ambient RNA in single-cell RNA-seq with DecontX. *Genome Biology* 21, 57. [doi:10.1186/s13059-020-1950-6](https://doi.org/10.1186/s13059-020-1950-6)
- Berg M. et al. (2023). FastCAR: fast correction for ambient RNA to facilitate differential gene expression analysis in single-cell RNA-sequencing datasets. *BMC Genomics* 24, 722. [doi:10.1186/s12864-023-09822-3](https://doi.org/10.1186/s12864-023-09822-3)
- Lun A. et al. (2021). Multi-Sample Single-Cell Analyses with Bioconductor, chapter 5: Problems with ambient RNA (the OSCA filters and subtraction). [Bioconductor book](https://bioconductor.org/books/3.13/OSCA.multisample/ambient-problems.html)
- Chen Y., Chen L., Lun A.T.L., Baldoni P.L., Smyth G.K. (2025). edgeR v4: powerful differential analysis of sequencing data with expanded functionality and improved support for small counts and larger datasets. *Nucleic Acids Research* 53, gkaf018. [doi:10.1093/nar/gkaf018](https://doi.org/10.1093/nar/gkaf018)
- Pijuan-Sala B. et al. (2019). A single-cell molecular map of mouse gastrulation and early organogenesis. *Nature* 566, 490–495. [doi:10.1038/s41586-019-0933-9](https://doi.org/10.1038/s41586-019-0933-9)

</details>

## Citation, licence and contact

<details>
<summary><b>Show citation, licence, contact and use of AI tools</b></summary>

A manuscript is in preparation: Janaki Balasubramanian, *Ambient RNA correction can leave false group differences when empty droplets misrepresent contamination: a ground-truth benchmark*. An archived release with a DOI will follow. Until then, please cite this repository; GitHub's "Cite this repository" button gives the details from `CITATION.cff`.

**Licence.** Code, including the figure scripts in `docs/figures/src/`: MIT License (see `LICENSE`). All other content of `docs/`: CC BY 4.0 (see `LICENSE-docs`).

**Contact.** Questions and bug reports: please open an issue on this repository.

### Use of AI tools

Claude Code (Anthropic) was used to assist with figure-generation scripts, code review and repository documentation. The author designed the benchmark, wrote the analysis code, made and documented the analytical decisions in the decision log, and checked the code and results.

</details>
