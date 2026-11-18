# Does ambient-RNA correction protect group comparisons in single-cell data?

**Reliably when the ambient RNA in empty droplets matches the ambient RNA in cells; not reliably when the two differ.**

In this benchmark, four correction configurations (SoupX automatic, SoupX marker-guided, DecontX and OSCA subtraction) cut excess false differences from 43–155 to 5 or fewer, at 2–5% added ambient RNA with matching profiles. In a separate test at 10% added ambient RNA, where the ambient RNA reaching the cells strongly differed from the empty-droplet profile, the same four left 160–182 excess false differences, against 205 without correction. The same correction can nearly remove false differences in one setting and leave most of them in another.

At 2–5% added ambient RNA in group B, with matching profiles:

| Approach | Excess false differences among no-change ambient genes (class B; 351–382 gene–cell-type pairs per split) | Real-change ambient genes (class C) still found |
| --- | --- | --- |
| No correction | 43–155 | 70–75%\* |
| Correction (SoupX automatic, SoupX marker-guided, DecontX, OSCA subtraction) | 5 or fewer | 47–73% |
| OSCA gene filters | 0 | 0–6% (the genes are removed) |

\*Higher overall recovery does not mean a more reliable comparison. At 2% added ambient RNA, no correction found 86% of genes made higher in group B but only 63% of those made lower, and it also reported 43–155 excess false differences. The corrections were more even between the two directions ([details](docs/FINDINGS.md#5-corrections-keep-only-some-real-changes-in-ambient-genes-and-differ-in-which)).

- **Excess false differences:** a method's false calls with added ambient RNA minus its own false calls without it, averaged over 5 splits. Zero excess does not mean zero false calls. Counts add up four cell types, so a gene can count once per cell type. Hemoglobin genes are excluded from scoring, because two configurations are given them as markers.
- **The two columns score different genes.** Class B genes have no real change but are strongly common in the added ambient RNA, such as hemoglobin. Class C genes carry a real planted change and are moderately common in ambient RNA. See [gene classes](#gene-classes).
- **2–5%** is the share of a typical group B cell's total counts, after the addition, that comes from added ambient RNA. This is the same kind of measure as a tool's contamination estimate, and similar to the between-group gaps estimated in the Phase 2–3 dataset.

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

<details>
<summary><b>Approach, step by step</b></summary>

1. **Real data as the starting point.** 11 healthy mouse embryo samples from a public atlas (Pijuan-Sala et al. 2019), at embryonic days 8.0 to 8.5, including their empty droplets.
2. **Fake groups.** The samples were split into a group A and a group B (5 and 6 samples), balanced for embryo age and sequencing batch. Five different random splits ("seeds") were used.
3. **A known answer.** Known changes were planted in four cell types: 540 genes per split, 140 of them in genes that are fairly common in ambient RNA. Half of the planted genes were made higher in group B than in group A, and half were made lower. Genes are scored by class (below).
4. **Extra soup in group B only.** Amounts ranged from 0% to 20% of a typical cell's RNA. Half of the added soup came from red blood cells.
5. **Every method, one shared test.** Methods: no correction, the three approaches from the OSCA book, SoupX (two modes), DecontX and FastCAR. Every method fed the same pseudobulk test (edgeR).
6. **Scoring** of every result against the known answer. The known answer covers the planted changes and the added soup only. The ambient RNA already in the original samples is not known, so each method is scored against its own run with no added soup.
7. **Stress tests:** equal contamination in both groups; soup in cells that differs from soup in empty droplets; cell clusters found from the data instead of given.
8. **A diagnostic attempt:** a check for unrepresentative soup, built only from signals available in real data.

</details>

### Gene classes

Groups A and B are the samples being compared. Classes A, B and C are kinds of genes; the letters are unrelated.

| Class | How it was set up | In short | What a good method should report |
| --- | --- | --- | --- |
| **A: real change, not ambient** | Planted change, in a gene not common in ambient RNA (r ≤ 1) | Should be found (no ambient interference) | Different between groups (a real change) |
| **B: no change, ambient** | No real change, in a gene strongly common in the extra ambient RNA added to group B (r ≥ 10). Example: hemoglobin in non-blood cells | Should *not* be found (soup makes it look changed) | Not different between groups. Reporting it as different is a false positive |
| **C: real change, ambient** | Planted change, in a gene moderately common in ambient RNA (3 ≤ r < 10) | Should be found despite the ambient RNA | Different between groups (a real change). The hardest case, since filters may discard it |

Classes are set per cell type and per split, before any method runs. Genes outside these classes are also checked for false results. r is how much commoner a gene is in the added soup than in the cell type; see the figure below.

The figure below explains the settings the reports refer to: f (how much extra soup), c (how much soup a cell picks up), r (how soup-like a gene is) and w_cell (soup mismatch).

<details>
<summary><b>Show the settings explained (f, c, r, w_cell, scenario names)</b></summary>
<p align="center"><img src="docs/figures/parameters_explained.svg" alt="Explainer of f, c, r, w_cell and scenario names" width="820"></p>
</details>

Every judged statement and pass/fail rule was written down before the runs it governs. The dated record is in the [decision log](docs/decision_log.md).

## Key findings

A **false difference** below means a gene falsely reported as different between groups; counts are excess counts, as defined under the opening table. A **real change** means a change planted on purpose, which a good method should find. The **false-discovery proportion** is the share of all genes a method reported as different that were in fact false; the test itself is set to allow 5%.

| Finding | Benchmark result | Why it matters |
| --- | --- | --- |
| 1. When the empty-droplet soup strongly misrepresented the soup in cells, correction left most false differences in place. | At 10% added soup, with cells receiving none of the red-blood-cell RNA in the empty-droplet soup: 160–182 excess false differences after the four correction configurations, against 205 without (mean of 5 splits). At moderate mismatch, results depended on the method. | Main contribution: tests directly what happens when the empty-droplet soup does not represent the soup in cells. |
| 2. Without correction, extra soup made unchanged genes look higher, and others look lower. | At 2% added soup, 43 of 351–382 no-change ambient gene–cell-type pairs (class B) were excess false differences; at 20%, 99%. At 20%, another 150–190 genes per split falsely looked lower (post hoc). | Measures a known risk against a known answer. The false decreases were not reported in the studies reviewed. |
| 3. With a representative soup, four of five correction configurations removed nearly all false differences. | SoupX automatic, SoupX marker-guided, DecontX and OSCA subtraction: 5 or fewer excess false differences among class B genes at every level; observed false-discovery proportion 2–4%, with the test set to 5%. FastCAR left more than half at every level (54–67% of no correction's excess). | Tests correction on the outcome that matters: differences reported between groups, not just ambient RNA removed. |
| 4. Gene filters removed false differences in ambient genes, but discarded real changes and missed false decreases. | 0 excess false differences among class B genes. Kept 6% of real changes in class C genes at 2% extra soup, almost none from 5%. False-discovery proportion 4–8% at 2–5% extra soup, 74–80% at 20%. | Measures the cost of filtering, and shows how zero false differences in one gene class can coexist with a high overall false-discovery proportion. |
| 5. Corrections kept only some real changes in ambient genes, and no tool was a clear winner. | 47–73% of class C real changes kept at 2–5% extra soup. At 20% without correction: 100% of genes made higher in group B found, 0% of those made lower. SoupX automatic kept the most, but that ranking changed with the sample set. | Measures what survives correction in group comparisons, and shows why genes made higher and lower should be reported separately. |
| 6. Equal amounts of contamination did not guarantee a fair comparison. | Both groups got the same amount of sample-specific soup and no real changes: false differences in 6 of 40 runs with marker-guided SoupX and 7 of 40 with DecontX, against 1 and 0 without added soup. | Separates the amount of contamination from its make-up: groups can carry the same amount but different soups. |
| 7. The warning check tested here did not reliably detect a mismatched soup. | Per sample: flagged 66% of mismatched samples while passing 92% of matched ones, below the pre-set bar of 70% at 90% or better. Separately, per comparison: flagged 57% of comparisons where correction had met the benchmark criterion. | A negative result for this check, not evidence that a reliable check is impossible. |

"Studies reviewed" means the [literature review](docs/reports/phase0_report.md) and section 7.5 of the [main report](docs/reports/phase4_report.md).

### Finding 1 in one figure

<p align="center"><img src="docs/figures/fig_mismatch.svg" alt="Small multiples: no-change ambient genes (class B) falsely reported as different between groups, for each method across four levels of soup mismatch. Corrections fail at strong mismatch; OSCA filters stay at 0-2." width="820"></p>

The amount of added ambient RNA is fixed at 10% in every bar; only its make-up changes. The share of red-blood-cell RNA in the soup that reached the cells runs from 0% to 100%, while the soup in empty droplets always had 50%. The matched 50% setting is the main benchmark run with the same genes and amounts, where all four correction configurations kept excess false differences at 5 or fewer.

The scorecard behind this figure, how to read it, and a worked example of what happens when a method subtracts the wrong profile are under [finding 1](docs/FINDINGS.md#1-when-the-empty-droplet-soup-misrepresents-the-soup-in-cells-correction-can-fail) in the full findings.

**All seven findings in full, with their figures:** [docs/FINDINGS.md](docs/FINDINGS.md).

## What this means if you compare groups in single-cell data

This guidance comes from one dataset under favourable conditions, so treat it as things to check, not rules.

- **When ambient RNA may differ between groups, don't treat the uncorrected comparison as definitive.** Even 2% added ambient RNA made about 1 in 8 strongly ambient genes look different.
- **Examine apparent decreases as well as increases.** In this benchmark, added ambient RNA made some unchanged genes look lower, and gene filters did not flag them. This does not mean any particular decrease in real data is false.
- **Treat ambient-gene filters as a warning flag, not a substitute for correction.** They avoid false differences in ambient genes by discarding those genes, including real changes.
- **If the conclusion depends on ambient genes, compare correction methods as a sensitivity check, not as validation.** Disagreement shows the conclusion depends on the method. Agreement does not prove the ambient profile was representative: in the strongest mismatch tested, all four corrections failed together.
- **Ask whether the empty droplets represent the ambient RNA in the cells.** If a fragile cell population breaks open unevenly, or samples were prepared differently, corrected results can still be wrong. None of the tools tested checks this, and the diagnostic tested here could not reliably detect it.
- **For marker-guided SoupX, check the marker genes in every sample's ambient RNA.** Treat disagreement between its automatic and marker-guided estimates as a warning, not as proof of a mismatch.

## Limitations

- **One dataset:** 11 mouse embryo samples. The 5 random splits all reuse those same samples.
- **Simulated contamination:** extra soup was added to real data, not produced in a lab.
- **Partial ground truth:** the known answer covers the planted changes and the added soup, not the ambient RNA already in the original samples.
- **Best-case tool settings:** the tools were given the true cell types and true marker genes. Giving them clusters found from the data instead did not make the results worse.
- **Real changes in genes most common in ambient RNA (r ≥ 10) were never planted,** so the benchmark says nothing about those.
- **Unknown capture rate:** how much soup a cell picks up compared with an empty droplet (c) is unknown, so two values were tested.
- **CellBender was not tested,** because it needs a GPU at this data size.

## Where to go next

| If you want to… | Start here |
| --- | --- |
| See all seven findings with their figures | [Key findings in full](docs/FINDINGS.md) |
| Look up a term | [Glossary](docs/GLOSSARY.md) |
| Read the reports, starting with the most important sections | [Reading guide](docs/reports/README.md) |
| Inspect the benchmark design, scoring and stress tests | [Main benchmark report](docs/reports/phase4_report.md) |
| Inspect the analysis code, and see how script names map to the reports | [Analysis scripts](analysis/) and the [reading guide](docs/reports/README.md#repository-layout) |
| Rerun the benchmark or check the seed-1 outputs | [Reproduction guide](docs/REPRODUCE.md) |

An optional one-split rerun checks the pipeline against the seed-1 reference outputs (about 5 hours on a 6-core machine). It confirms that the computation reproduces exactly; it does not test whether the conclusions hold for other data. The reproduction guide has the commands, requirements and expected outputs, and the full benchmark instructions.

## Use of AI tools

The author used Claude Code (Anthropic) to help write the analysis code, and Claude (Anthropic) to assist with planning, checking and drafting. The author designed the study, made and documented all analytical decisions, and reviewed all code and results.

## Citation

A manuscript is in preparation, and an archived release with a DOI will follow. Until then, please cite this repository.

## License

Code: MIT License (see `LICENSE`). Documents in `docs/`: CC BY 4.0 (see `LICENSE-docs`).

## Contact

Questions and bug reports: please open an issue on this repository.
