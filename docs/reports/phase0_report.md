# Does Ambient RNA Correction Protect Differential Expression Results? A Phase 0 Review and Study Design

*26 September 2026. Figures 1 and 2 are drawn; Figure 3 is described in text.*

## Abstract

Single-cell RNA sequencing lets researchers compare gene activity between groups, such as diseased and healthy samples. A known problem is ambient RNA: stray RNA from broken cells that gets counted as if it came from intact cells. When one group has more of this contamination than the other, genes can look different between groups even though nothing real has changed.

Several software tools remove ambient RNA, and several studies have compared them. We reviewed ten studies and found that none tests whether these tools actually protect comparisons between groups, using data where the correct answer is known in advance. The studies that ask about group comparisons use real data with no known answer; the studies with known answers do not look at group comparisons.

We propose a benchmark that fills this gap. We will build test datasets with planted true differences and deliberately uneven contamination, then measure how often each correction method produces false findings or erases real ones. This Phase 0 report sets out the evidence for the gap, the study design, and the plan for the next phases.

## 1. Introduction

Single-cell RNA sequencing measures which genes are active in thousands of individual cells at once. In the most common versions, each cell is captured in a tiny droplet along with a barcode, so every RNA molecule can be traced back to its cell. A common use is comparing groups: for example, asking which genes change in T cells from diseased versus healthy people. This comparison is called differential expression (DE).

The method has a known weakness. During sample preparation some cells break open and release their RNA into the surrounding liquid. Every droplet captures a little of this free-floating RNA, called ambient RNA, alongside its cell. The result is that cells appear to contain RNA they never made, such as antibody genes in T cells or hemoglobin genes in non-blood cells.

Ambient RNA becomes a serious problem when the two groups being compared are contaminated unequally (Figure 1). Diseased tissue is often more fragile, so it can release more RNA. A gene can then look higher in the disease group simply because there was more stray RNA in those samples. This has been seen in real studies: hemoglobin genes appeared as the strongest changes in mouse cells that do not make hemoglobin [1], ambient genes appeared as disease-related changes in asthma and COVID-19 data [2], and antibody genes appeared among the top changes in T cells from dengue patients [3].

<p align="center"><img src="../figures/ambient_problem.svg" alt="Diagram. Top: droplets from group B hold more ambient RNA than droplets from group A, so an ambient gene such as hemoglobin looks higher in group B although the cells never changed. Bottom: correction tools estimate the ambient RNA from empty droplets and subtract it; this works when the ambient RNA in empty droplets matches the ambient RNA in cells, and fails when it differs strongly." width="760"></p>

***Figure 1. How uneven ambient RNA creates a false difference** (top). Group B stands for the more contaminated group, such as disease samples with more broken cells. The bottom half, how correction tools work and when they fail, anticipates later phases; the figure was drawn for this repository.*

In the healthy sample, few cells break, so droplets pick up little stray RNA. In the disease sample, many break, so the same gene appears higher in disease even though the cells themselves have not changed.

Several software tools remove ambient RNA, including SoupX [12], DecontX [13] and CellBender [14]. These tools are now built into standard processing pipelines and are often applied by default [4]. But removing contamination is not the same as producing correct group comparisons. A tool could leave some false differences behind, or remove real ones by mistake. This Phase 0 report reviews the published work to find out whether anyone has tested this, defines what is missing, and proposes a study to fill the gap.

**Table 1. Key terms used in this report**

| Term | Plain meaning |
| --- | --- |
| Ambient RNA | Free-floating RNA from broken cells that gets counted as if it came from intact cells |
| Differential expression (DE) | A gene measured as higher or lower in one group than another |
| Condition | A group being compared, such as disease or healthy |
| Pseudobulk | Adding up all cells of one type within each sample, so samples (not cells) are compared; the recommended way to test group differences [8, 9] |
| Ground truth | Test data where the correct answer is known in advance, because it was built that way |
| False positive | A gene reported as different that did not really change |
| False negative | A gene that really changed but was missed or removed |
| Correction tool | Software that edits the data to subtract estimated ambient RNA |
| Filter | A method that leaves the data alone but flags or removes genes likely affected by ambient RNA |

## 2. What has already been done

We compared nine studies against eight questions (Table 2). No study answers all eight. The studies fall into three groups: those that ask about group comparisons but have no known answer, those with known answers that do not test group comparisons, and those that test group comparisons without ambient RNA.

**Table 2. How existing studies cover the question**

| Study | Compares groups? | Samples as replicates? | Known answer? | Tests OSCA filters? | Compares tools on DE? | Varies contamination between groups? | Flags affected genes? | Measures DE errors? |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OSCA, Ch. 5 (2021) [1] | Yes | Yes | No | Yes | No | No | Partly | No |
| FastCAR (2023) [2] | Yes | Yes | No | No | Yes | No | Partly | No |
| Arora et al. (2025) [3] | Yes | No (cell-level) | Partly (species mix) | No | Yes | No | No | No |
| Cargnelli et al. (2026) [4] | No | – | Yes | No | No | No | No | No |
| Schroeder et al. (2026) [5] | No | – | Partly (species mix) | No | No | No | No | No |
| Nie et al. (2026) [7]* | No | – | Yes (simulated) | No | No | No | No | No |
| scCDC (2024) [6] | No | – | Yes | No | No | No | Partly | No |
| Squair et al. (2021) [8] | Yes | Yes | Yes | No | No ambient RNA | No | No | Yes |
| Junttila et al. (2022) [9] | Yes | Yes | Yes | No | No ambient RNA | No | No | Yes |

*Assessed from the abstract only; the full text should be checked for any group-comparison analysis.

### Studies that ask the right question, without a known answer

**OSCA** is a widely used online guide to single-cell analysis. Its chapter on ambient RNA is written specifically about group comparisons, and it provides filters that flag or remove genes likely driven by ambient RNA, for example genes where more than 10% of counts could be ambient [1]. It demonstrates them on one mouse dataset but does not test them against a known answer. It also warns that simply subtracting ambient counts can itself create false differences.

**FastCAR** is the closest earlier study. It was designed for disease-versus-control comparisons, uses the recommended pseudobulk approach, and compares itself with SoupX and CellBender [2]. After correction, 372 of 5,067 significant genes lost significance. That shows correction changes results, but without a known answer it cannot show which results are right.

**Arora et al.** showed in dengue and fetal liver data that antibody and hemoglobin genes appear among the top differences, distorting pathway results, and that SoupX and CellBender reduce this [3]. Their tests compared individual cells rather than samples. They used a human-mouse mixture as a partial known answer, and their discussion calls for studies with simulated or controlled contamination.

### Studies with known answers, without group comparisons

Three recent benchmarks compared ambient RNA tools on data with known contamination. Cargnelli et al. tested seven tools and checked effects on clustering, cell labelling and marker genes [4]. Schroeder et al. tested six tools and found that some rewrite the data far more than expected, even creating cell types that do not exist [5]. Nie et al. tested seven tools for accuracy, robustness and detection of closely related cell types [7]. The scCDC study reported that some tools under-correct heavily contaminated genes while others over-correct lightly contaminated ones [6]. None tested group comparisons.

### Studies of group comparisons, without ambient RNA

Squair et al. and Junttila et al. used data with planted differences to show that comparing samples (pseudobulk) avoids the many false positives produced by comparing individual cells [8, 9]. Their design is the template for this project, but neither includes ambient RNA.

### A real-world example

A 2026 study of insulin-producing cells is typical of current practice [11]. It removed ambient RNA with an OSCA tool and then compared knockout and control cells, using individual cells as replicates because samples were pooled. Its key conclusions were confirmed by independent lab methods, so there is no reason to doubt them. The point is that published studies routinely correct and then compare, without any evidence of how correction affects the comparison.

## 3. The gap and research questions

As of September 2026, no study we found combines all five of these elements:

1. Test data with planted, known differences between groups
2. Group comparisons done the recommended way, with samples as replicates
3. Ambient contamination that is deliberately different between groups
4. A head-to-head comparison of correction tools and OSCA-style filters
5. Direct measurement of false positives and false negatives

FastCAR asked about group comparisons without a known answer [2]. The recent benchmarks had known answers but did not test group comparisons [4–7]. Squair and Junttila tested group comparisons without ambient RNA [8, 9]. This project brings these pieces together.

The benchmark will answer four questions:

| # | Question | What we expect, and why |
| --- | --- | --- |
| Q1 | How much does uneven contamination distort group comparisons if nothing is corrected? | False positives rise as the contamination gap between groups grows [1, 2] |
| Q2 | Do OSCA-style filters remove false positives without discarding real changes? | They remove false positives but may also discard real changes in genes that resemble the ambient RNA [1] |
| Q3 | Which correction tools best keep real changes while removing false ones? | Tools that under-correct leave false positives; tools that over-correct lose real changes [6] |
| Q4 | Can the act of correction create new false differences? | Possibly, since subtracting counts can distort the data's statistics [1] |

The expectations in the last column are predictions to test, not established findings.

## 4. Proposed approach

The core idea is to build test data where we already know the right answer, add ambient RNA unevenly, and check which methods still find the right answer (Figure 2).

<p align="center"><img src="../figures/benchmark_pipeline.svg" alt="Diagram of how the benchmark works. Top row, build test data with a known answer: 1, 11 healthy mouse embryo samples with their empty droplets; 2, two fake groups A and B, balanced for age and batch, over 5 random splits; 3, 540 planted real changes in 4 cell types, half made higher in B and half lower; 4, extra soup added to group B, 0 to 20% of a typical cell's counts, half from red blood cells. Bottom row, test every method the same way: 5, handle the soup (no correction, two OSCA filters, OSCA subtraction, SoupX in two modes, DecontX, and FastCAR in the stress tests); 6, the same pseudobulk edgeR test for every method at a 5% false-discovery rate; 7, score against the known answer. A dashed box notes the stress tests and the Phase 5 diagnostic." width="760"></p>

***Figure 2. The benchmark pipeline**, as later built (drawn for this repository). The proposal here also included CellBender, which was not tested because it needs a GPU at this data size; FastCAR was added in the stress tests.*

The top row builds the test data. The middle row applies each method to the same data. The bottom row compares groups the recommended way and scores the result against what was planted.

### 4.1 Building test data with a known answer

We start from a real dataset with several samples and its raw droplet data, which includes the empty droplets needed to measure ambient RNA. We split the samples into two groups at random, so there is no real difference between them. We then plant real changes in a chosen set of genes, following the design used by Squair et al. [8]; simulation tools such as muscat can also do this [10]. Finally, we add extra ambient RNA to one group, drawn from the real empty-droplet profile, at several levels from equal to strongly uneven.

This gives three kinds of genes, each with a known correct outcome:

| Gene type | What is true | Correct result |
| --- | --- | --- |
| A: real change | Planted change; not common in ambient RNA | Still found after any method |
| B: fake change | No real change; common in the extra ambient RNA | Not reported as changed |
| C: real change that looks ambient | Planted change, and also common in ambient RNA | Still found; the hardest case, since filters may discard it |

### 4.2 Methods compared

| Approach | How it works | Methods |
| --- | --- | --- |
| No correction | Baseline: analyse the data as it is | – |
| Correction tools | Edit the counts to subtract estimated ambient RNA before comparing groups | SoupX [12], DecontX [13], CellBender [14] (CellBender needs a GPU for large data, so it may run on small data only) |
| OSCA-style filters | Leave counts alone; flag or remove genes likely driven by ambient RNA | Maximum ambient share, control-gene estimate, and cell-type-specific testing [1] |

### 4.3 How results are scored

| Measure | Plain meaning | Good result |
| --- | --- | --- |
| False positives | Type B genes wrongly reported as changed | As few as possible |
| Real changes kept | Share of type A and C genes still found | As high as possible |
| Honest error rate | Whether the error rate a method reports matches the real one | Reported and real rates match |
| Size of change | How close the measured change is to the planted change | Close to planted |
| Count check | Whether corrected counts ever exceed the original counts [5] | Recorded to explain results, not used as pass/fail |

### 4.4 Checking the pipeline first

Before running the benchmark, we will check that our code reproduces known results. We will repeat the OSCA ambient RNA chapter on its mouse dataset, where hemoglobin genes are a known false difference [1, 16], and run correction tools on 10x human-mouse mixtures, where any mouse RNA in a human cell is known contamination. Matching the published patterns shows the pipeline works before we trust it with new questions.

The whole workflow will run in software containers (Docker) linked by a workflow manager (Nextflow), so anyone can rerun it and get the same results.

## 5. Data

The benchmark needs raw droplet data that includes empty droplets, because empty droplets are how ambient RNA is measured. The first phases can run entirely on data that already meets this requirement; real disease data is needed only for the final phase.

**Table 3. Candidate datasets**

| Dataset | Groups | Empty droplets available? | Use in this project |
| --- | --- | --- | --- |
| Tal1 mouse chimera, via the MouseGastrulationData package [1, 16] | Knockout vs control | Yes, included in the package | Pipeline check: known hemoglobin false difference |
| 10x human-mouse mixtures | One mixed sample | Yes, raw files provided by 10x | Pipeline check: known contamination |
| 10x demo datasets (e.g. PBMC) | Healthy donors | Yes, raw files provided by 10x | Source of empty-droplet profiles for simulation |
| Dengue PBMC, E-MTAB-9467 [3] | Acute, convalescent, healthy | Only by re-processing the raw reads | Real-data example in the final phase |
| COVID-19 PBMC, GSE150728 [15] | COVID-19 vs healthy | No; deposited files are processed, and raw reads are in SRA | Excluded: made with Seq-Well, not droplets |
| Asthma airway, EGAS00001001755 [2] | Asthma vs healthy | Unknown | Excluded for now: needs a controlled-access application |

Two practical notes. The COVID-19 dataset was produced with Seq-Well, a well-based rather than droplet-based method [15], so including it would mix platforms. Re-processing the dengue reads with Cell Ranger needs about 32 GB of memory for the human genome; lighter tools (simpleaf or kallisto|bustools) run in 8–16 GB and fit a home computer.

## 6. Limitations of this review

This review was based on targeted web searches and a manual Google Scholar check, not a formal systematic review, so a relevant study could still have been missed. Four follow-up checks were completed:

| Check | Outcome |
| --- | --- |
| Google Scholar citation check (FastCAR, scCDC, OSCA functions) | Completed; no study doing this benchmark found |
| Study behind GEO dataset GSE337237 | Identified as Nie et al. (2026) [7]; tests tool accuracy, not group comparisons |
| How Arora et al. tested differences | Confirmed from their Methods: individual cells compared with a Wilcoxon test, not samples [3] |
| Empty droplets in candidate disease datasets | Dengue: available by re-processing; COVID-19: not droplet-based (Table 3) |

Two gaps remain. Nie et al. was assessed from its abstract only, so its full text should be checked for any group-comparison analysis. Several statements about tool behaviour come from the tools' own papers and may not hold for newer versions, which the benchmark itself will test.

## 7. Plan

The project runs in seven phases, with a checkpoint wherever a failure would change the plan (Figure 3). Phase 0 is complete, and its checkpoint is passed: no earlier study doing this benchmark was found.

> **Figure 3. Project roadmap with checkpoints.** Phase 0 literature review (done) → Phase 1 set up Docker and R → Phase 2 reproduce OSCA chapter → Phase 3 first tool comparison → Phase 4 simulation benchmark → Phase 5 diagnostic prototype → Phase 6 Nextflow and real data. Checkpoints: after Phase 0, no prior benchmark; after Phase 2, hemoglobin result matches; after Phase 4, error rates measurable; after Phase 5, beats OSCA filters? If the diagnostic does not beat the OSCA filters, stop after Phase 5 and report the benchmark alone.

Phases 1 to 3 set up the software, reproduce the OSCA chapter, and try one correction tool against the OSCA filters on the same data. Phase 4 is the main benchmark from Section 4. Phase 5 tests whether a new method for flagging ambient-driven genes can beat the existing OSCA filters; if it cannot, the benchmark is reported on its own, which is still a useful result. Phase 6 turns the work into a reusable pipeline and applies it to the dengue dataset.

Reaching the Phase 5 decision is expected to take two to three months of part-time work.

## 8. Conclusion

Ambient RNA correction is now routine, and studies regularly correct their data and then compare groups. Yet no study we found has tested, on data with a known answer, whether this protects group comparisons when contamination differs between groups. The proposed benchmark will measure exactly that, and will tell researchers which approach to trust when their groups may be contaminated unevenly.

## References

1. Lun A. et al. [Multi-Sample Single-Cell Analyses with Bioconductor, Chapter 5: Problems with ambient RNA](https://bioconductor.org/books/3.13/OSCA.multisample/ambient-problems.html). Bioconductor (2021).
2. Berg M. et al. [FastCAR: fast correction for ambient RNA to facilitate differential gene expression analysis in single-cell RNA-sequencing datasets](https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-023-09822-3). BMC Genomics 24, 722 (2023).
3. Arora J.K., James L.K., Charoensawan V. [Understanding and mitigating the impact of ambient mRNA contamination in single-cell RNA-sequencing analysis](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0332440). PLOS One 20, e0332440 (2025).
4. Cargnelli C.B., Nielsen J.V., Madsen J.G.S. [Benchmarking computational decontamination of ambient RNA](https://pmc.ncbi.nlm.nih.gov/articles/PMC13533975/). Frontiers in Bioinformatics 6, 1844838 (2026).
5. Schroeder L., Gerber S., Ruffini N. [Benchmarking ambient RNA removal across droplet and well-plate platforms reveals artificial count generation as a critical failure mode of scAR and CellClear](https://www.biorxiv.org/content/10.64898/2026.04.08.717130v1). bioRxiv (2026).
6. Wang W. et al. [scCDC: a computational method for gene-specific contamination detection and correction in single-cell and single-nucleus RNA-seq data](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11112958/). Genome Biology 25, 136 (2024).
7. Nie Y. et al. [Systematic benchmarking of ambient RNA decontamination tools to advance precision in single-cell transcriptomic analysis](https://www.nature.com/articles/s41467-026-77458-4). Nature Communications (2026).
8. Squair J.W. et al. [Confronting false discoveries in single-cell differential expression](https://www.nature.com/articles/s41467-021-25960-2). Nature Communications (2021).
9. Junttila S. et al. [Benchmarking methods for detecting differential states between conditions from multi-subject single-cell RNA-seq data](https://academic.oup.com/bib/article/23/5/bbac286/6649780). Briefings in Bioinformatics 23(5), bbac286 (2022).
10. Crowell H.L. et al. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. Nature Communications (2020). Not opened in this review.
11. Walth-Hummel A.A. et al. [TBL1X/TBL1XR1 govern β-cell identity through a PAX6-containing gene regulatory network](https://www.nature.com/articles/s41467-026-72077-5). Nature Communications 17, 3736 (2026).
12. Young M.D., Behjati S. SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. GigaScience 9, giaa151 (2020).
13. Yang S. et al. Decontamination of ambient RNA in single-cell RNA-seq with DecontX. Genome Biology 21, 57 (2020).
14. Fleming S.J. et al. Unsupervised removal of systematic background noise from droplet-based single-cell experiments using CellBender. Nature Methods 20, 1323–1335 (2023).
15. Wilk A.J. et al. [A single-cell atlas of the peripheral immune response in patients with severe COVID-19](https://www.nature.com/articles/s41591-020-0944-y). Nature Medicine (2020).
16. Pijuan-Sala B. et al. A single-cell molecular map of mouse gastrulation and early organogenesis. Nature 566, 490–495 (2019).
