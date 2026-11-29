# Glossary

Plain-language meanings of the terms used in this repository and its reports. Terms are grouped by topic; within each group, the most basic come first.

The four simulation settings (f, c, r, w_cell) and the scenario names are also drawn in [this figure](figures/parameters_explained.svg).

## The data

| Term | Meaning |
| --- | --- |
| **E8.0, E8.25, E8.5** | Mouse embryos at 8.0, 8.25 and 8.5 days after fertilisation ("E" = embryonic day), the stage when the first organs begin to form. |
| **Mouse gastrulation atlas** | A public single-cell dataset of mouse embryos from E6.5 to E8.5 (Pijuan-Sala et al. 2019, *Nature*), available in R as the Bioconductor package `MouseGastrulationData`. The benchmark uses its 11 healthy samples from E8.0–E8.5. |
| **Sample** | One sequenced batch of cells from one or more embryos at the same stage. The benchmark treats each sample as one "patient". |
| **Pool** | One suspension of cells from embryos pooled together; samples from the same pool are technical replicates of it. **Pool 24** (samples 33–35) has 10–40 times more ambient RNA than the other samples, and is reported separately where it matters. |
| **Batch** | Samples sequenced together. Fake groups were balanced for batch and stage so neither could explain a difference. |
| **Cell type** | A kind of cell, e.g. mesenchyme. Changes were planted in four types: paraxial mesoderm, surface ectoderm, mesenchyme and pharyngeal mesoderm. |
| **Erythroid cells** | Early red blood cells. They make hemoglobin and break open easily, so their RNA is a common, recognisable contaminant. In the benchmark, half of the added ambient RNA comes from them. |
| **Hemoglobin (Hb) genes** | Genes such as *Hba-a1* and *Hbb-bs* that only red blood cells make. Finding them in other cells is a classic sign of ambient RNA. |
| **Tal1 chimera data** | A separate mouse embryo dataset, used in Phases 2–3, in which some cells lack the *Tal1* gene and so cannot become blood cells. It is the OSCA book's worked example of a false hemoglobin difference. |
| **Knockout (KO) / wild type (WT)** | Cells with a gene removed / normal cells. |

## Single-cell basics

| Term | Meaning |
| --- | --- |
| **scRNA-seq** | Single-cell RNA sequencing: counting which genes are active in each of thousands of individual cells. |
| **Droplet** | A tiny oil droplet that should capture one cell plus a barcode, so every RNA molecule can be traced back to its cell. |
| **UMI** | Unique molecular identifier: a tag that lets each original RNA molecule be counted once. "Counts" in this project are UMI counts. |
| **Ambient RNA / soup** | RNA floating free in the sample, mostly from cells that broke open. Every droplet captures some, and it is counted as if the cell had made it. |
| **Original soup / added soup** | The **original soup** is the ambient RNA each sample already had, in its cells and empty droplets, in both groups; it is not part of the known answer. The **added soup** is extra ambient RNA put into group B only, on top of the original: half each sample's own ambient RNA and half red-blood-cell RNA, added to both the cells and the empty droplets. |
| **Empty droplet** | A droplet with no cell, so it holds only soup. Correction tools use empty droplets to learn what the soup looks like. |
| **Soup profile** | The relative amount of each gene in the soup, estimated from empty droplets. |
| **Soup range / window** | Which droplets (by total UMI count) are treated as empty when building the soup profile. SoupX and OSCA use droplets under about 100 UMIs by default. |
| **Contamination fraction (rho, ρ)** | The share of a cell's counts that come from soup, as estimated by a tool. |

## Comparing groups

| Term | Meaning |
| --- | --- |
| **Differential expression (DE)** | Testing which genes differ in activity between two groups, e.g. disease versus healthy. |
| **Condition-level DE** | DE between conditions (groups of samples), as opposed to between cell types. This is the question the benchmark is about. |
| **Pseudobulk** | Adding up the counts of all cells of one type within each sample, then comparing samples. This treats samples, not cells, as the replicates, and is the recommended way to compare conditions. |
| **edgeR** | The R package used for every pseudobulk test in this project. The `legacy` setting switches between its old and new default test. |
| **TMM** | edgeR's normalisation, which adjusts for differences in sequencing depth between samples. |
| **log2 fold change (log2FC)** | The size of a difference on a doubling scale: 1 = twice as high, −1 = half, 0 = no change. |
| **False positive** | A gene falsely reported as different between groups: the test says the groups differ, but the cells do not. In this project the main example is a **soup-rich gene with no planted difference** (class B) that looks higher in group B only because group B's droplets carry more soup. |
| **FDR** | False discovery rate: the share of false positives that the test allows on average among the genes it reports (here 5%). Compare FDP, the share actually observed in one run. |
| **FDP** | False discovery proportion: the share that actually were false in a given run. A well-behaved method has FDP close to its FDR target. The README calls it the share of reported differences that were false. |
| **False differences caused by the added soup (excess)** | Among class B genes, a method's false differences with added soup minus its own on the same data without added soup, averaged over 5 splits. "False differences" on its own means all of them. |
| **Planted difference** | A change made on purpose to the cells' own RNA in one group (see binomial thinning). The groups are random splits of healthy samples, so the planted differences are the only true differences between them, and a good method should find them. The added soup is different: extra RNA laid over the cells, so any difference it creates is false. |
| **Recovery** | The share of the planted differences that a method still finds. |
| **Sensitivity / specificity** | For the Phase 5 diagnostic: the share of truly problematic cases it flagged / the share of fine cases it correctly left alone. |

## Methods tested

| Term | Meaning |
| --- | --- |
| **OSCA** | *Orchestrating Single-Cell Analysis with Bioconductor*, an online book. Its chapter on ambient RNA in multi-sample studies proposes the three OSCA approaches below. |
| **OSCA 10% filter** | Runs DE, then drops genes whose soup share in the group could exceed 10% (`ambientContribMaximum`). |
| **OSCA control-gene filter** | Like the above, but estimates the soup share from genes known not to be expressed in the cell type (here, hemoglobin genes; `ambientContribNegative`). |
| **OSCA subtraction** | Subtracts the estimated soup from each pseudobulk before testing. |
| **SoupX** | A correction tool that estimates each cell's contamination and removes it. **Automatic** mode estimates contamination itself; **marker-guided** mode uses genes you name (here hemoglobin) that the cells should not express. |
| **DecontX** | A correction tool (in the R package celda) that models each cell as a mix of its own RNA and soup. |
| **FastCAR** | A correction tool designed specifically for group comparisons. Tested in Phase 4b. |
| **CellBender** | A widely used correction tool based on deep learning. Not tested here because it needs a GPU at this data size. |
| **Filter vs correction** | A filter removes whole genes from the results. A correction changes the counts and keeps every gene. |
| **Over-correction / under-correction** | Removing more / less soup than was really there. Over-correction can hide real changes; under-correction leaves false ones. |

## How the benchmark was built

| Term | Meaning |
| --- | --- |
| **Ground truth** | Knowing the right answer in advance, so each method's result can be scored. Real data never has this, so it is built by simulation. |
| **Fake groups / split** | The 11 healthy samples divided into a group A (5 or 6 samples) and a group B (6 or 5). Because no real difference exists, any difference a test finds is either planted or false. |
| **Seed** | One complete repeat with a different random split and random draws. There are 5 seeds. |
| **Binomial thinning** | How the differences were planted: in one group, each count of a chosen gene is kept with a set probability, lowering that gene by a known amount without changing anything else. Half of the planted genes were made higher in group B than in group A, and half were made lower, at each of three sizes (about 1.4×, 2× and 4×). |
| **Gene classes A / B / C** | Kinds of genes, unrelated to groups A and B. Each class has a set-up (how the gene was built in the test data) and a right answer (what a good method should report). **A: planted difference, not soup-rich**: set up with a planted difference, in a gene no more common in the added soup than in the cell type (r ≤ 1); a good method reports it as different between groups. **B: no planted difference, soup-rich**: set up with no planted difference, in a gene at least 10 times more common in the added soup than in the cell type (r ≥ 10), and expected to gain at least 10 counts per group B sample at 10% added soup, e.g. hemoglobin in non-blood cells; a good method does not report it as different, and reporting it is a false positive. **C: planted difference, moderately soup-rich**: set up with a planted difference, in a gene 3 to 10 times more common in the added soup than in the cell type (3 ≤ r < 10); a good method reports it as different. This is the hardest case, since filters may discard it. Classes are set per cell type and per split, before any method runs. Genes outside these classes (unplanted class C candidates, genes with r between 1 and 3, all others) are also checked for false results. |
| **r** | How soup-like a gene is: its share of the added soup divided by its share of the cell type's own RNA. **r = 1**: the gene is equally common in soup and cells. **r = 10**: ten times more common in the soup, as hemoglobin is in non-blood cells. The value of r decides a gene's class: **r ≥ 10** (≥ means "10 or more") → class B; **3 ≤ r < 10** ("from 3 up to, but not including, 10") → can be class C; **r ≤ 1** ("1 or less") → can be class A. Genes between 1 and 3 were never planted. |
| **f** | How much extra soup group B gets, as a share of a typical group B cell's counts. The five levels tested: **f = 0** (none, the baseline); **0.02** (2 of every 100 counts come from added soup); **0.05** (5%); **0.10** (10%); **0.20** (20%). Group A always gets none, so f is the *gap* between the groups. Real comparisons probably sit around 2–5% (from the Phase 3 estimates); 10–20% stands for severe cases, such as heavy cell breakage in one condition. |
| **c** | How much soup a droplet with a cell picks up, compared with an empty droplet. **c = 1**: the same amount (a lower bound). **c = 6**: six times as much, matching SoupX's estimates on the Phase 2–3 dataset (a different dataset, so the simulation is not built from a tool's output on its own samples). Nobody can measure c in real data, so both were tested; c = 1 was run only up to f = 0.10. Results are reported at c = 6 unless stated. |
| **Scenario names** | Combine c and f, e.g. **c6_f0.10** = c = 6 with 10% extra soup; **f0** = no extra soup. |
| **Dilution** | Added soup makes up part of each cell's counts, so genes the soup lacks look slightly lower. So genes can falsely look lower in the contaminated group. |
| **Matching soup / composition mismatch** | **Matching soup:** the soup in empty droplets has the same make-up as the soup that reached the cells, as in the main benchmark; correction tools assume this. **Composition mismatch:** the two differ, as in the mismatch stress test. |
| **w_cell** | In the mismatch tests, the share of red-blood-cell RNA in the soup given to cells (0, 0.25, 0.75 or 1), while empty droplets always got 0.5. Scenario names such as **mm_w0.25_c6_f0.10** combine it with c and f. |
| **Null scenario** | Fake groups with no planted differences and no added soup, used to check that the test almost never reports a gene as different between groups when nothing differs. |
| **Sensitivity set** | A rerun of the benchmark with one thing changed (e.g. without pool 24), to see whether a conclusion holds. |
| **Stress test** | A Phase 4b rerun under harder conditions (equal contamination, mismatch, data-derived clusters). |
| **Known exception** | One of three single files where a pre-planned simulation check failed narrowly. Each was investigated, judged a chance result, and every main result is also reported without it. |

## Labels used in the reports

**Why the labels exist.** Before each set of runs, the expected results were written down as short testable statements, with a rule for judging each one (holds, fails, or changed). Writing them down first stops the conclusions from being bent to fit the results afterwards. The labels (S2, E1, M2 …) are short names for those statements, so tables and later reports can refer to them.

**Where they are defined.** T1 and T2 are defined in section 2.6 of the [main report](reports/phase4_report.md). S1–S5 are defined only as the row names of its Table 12 (section 6), although they are used earlier. F1, E1–E2, M1a–M2 and D1–D2 are defined as the row names of its Table 18 (section 9.2), and in full in section F of the [Phase 4b design](phase4b_design.md). The [diagnostic report](reports/phase5_report.md) reuses S2, E1, M2 and D1 without defining them again.

Some labels are reused with different meanings (marked †).

| Label | Meaning |
| --- | --- |
| **T1, T2** | The two primary results: T1 = false positives among class B genes; T2 = recovery of class C genes. |
| **F1–F6** † (Phase 4) | Figures of the main benchmark. |
| **S1–S5** † (Phase 4) | Statements checked in the sensitivity sets. S1: uncorrected false positives rise with f. S2: corrections remove nearly all of them. S3: the OSCA filters lose class C. S4a/S4b: SoupX automatic keeps most class C / more than no correction. S5: subtraction and marker-guided SoupX over-correct class C. |
| **F1** † (Phase 4b) | Statement that FastCAR removes nearly all class B false positives (it fails). |
| **E1, E2** | Phase 4b statements under equal contamination: no correction makes genes falsely reported as different between groups (E1); recovery is unchanged (E2). |
| **M1a, M1b, M2** | Phase 4b statements under composition mismatch: marker-guided SoupX under-corrects / over-corrects in each direction (M1a, M1b); corrections still remove class B (M2). |
| **D1, D2** | Phase 4b statements with data-derived clusters. |
| **S1** † (Phase 5) | A diagnostic *signal* (disagreement and bimodality in contamination estimates), unrelated to the Phase 4 statement S1. |
| **C1–C4** † (Phase 5) | Candidate diagnostics, unrelated to gene class C. |
| **Holds / fails / inconclusive** | In Phase 4b, a statement holds if the average over seeds and at least 3 of 5 seeds support it, fails if they go against it, and is inconclusive otherwise. |
| **Decision N** | A numbered decision in the [decision log](decision_log.md). |

## Project phases

| Phase | What it was | Report |
| --- | --- | --- |
| 0 | Literature review and study design | [phase0_report.md](reports/phase0_report.md) |
| 1 | Computing environment (Docker image) | – |
| 2 | Reproducing the OSCA book's ambient RNA example | [phase2-3_report.md](reports/phase2-3_report.md) |
| 3 | First comparison with SoupX on the same data | [phase2-3_report.md](reports/phase2-3_report.md) |
| 4 | Main benchmark | [phase4_report.md](reports/phase4_report.md), sections 1–8 |
| 4b | Stress tests and FastCAR | [phase4_report.md](reports/phase4_report.md), section 9 |
| 5 | Warning diagnostic (stopped in development, below its early-stop threshold) | [phase5_report.md](reports/phase5_report.md) |
