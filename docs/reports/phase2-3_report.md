# Phases 2–3: Reproducing the OSCA Ambient RNA Analysis and a First Comparison with SoupX

*27 September 2026. Figures 1 and 2 are described in text; Figure 3 is a plot from the Phase 3 run.*

## Abstract

This report covers the second and third phases of a project testing whether ambient RNA correction protects comparisons between groups in single-cell data. Both phases use a mouse embryo dataset with a built-in false positive: hemoglobin genes appear strongly different between knockout and normal cells only because the normal samples carry more hemoglobin-rich stray RNA.

In Phase 2 we reproduced the OSCA book's ambient RNA analysis. All three key patterns matched the book, including the exact number of genes removed by its 10% filter (1,475). The number of significant genes differed, which we traced to a changed default in the edgeR software.

In Phase 3 we added SoupX, a widely used correction tool, and ran it two ways: with its automatic contamination estimate, and with an estimate guided by hemoglobin genes. Stock SoupX ran out of memory on a 20 GB home computer, so we computed one of its inputs more efficiently and verified the results were identical to the original. The two ways of running SoupX disagreed about which group was more contaminated. The automatic version made the hemoglobin false positive stronger, while the hemoglobin-guided version removed it. The same tool, run two reasonable ways, can therefore either fix or worsen a false difference, which is the core question the next phase will test with known answers.

## 1. Introduction

The [Phase 0 report](phase0_report.md) found that no study has tested, on data with a known answer, whether ambient RNA correction protects comparisons between groups when contamination differs between them. Before building that test, two groundwork phases were needed. Phase 2 checks that our software reproduces a published analysis exactly. Phase 3 adds the first independent correction tool and compares it with the published methods on the same data.

### The dataset and its built-in false positive

Both phases use the Tal1 chimera dataset from a study of early mouse development [2], as analysed in the OSCA book [1]. The researchers injected stem cells lacking the *Tal1* gene, marked with a red fluorescent label (tdTomato), into normal mouse embryos. Knockout cells (tomato-positive, KO) and normal host cells (tomato-negative, WT) were sorted and sequenced as separate samples: two KO and two WT.

*Tal1* is needed to make blood, so KO samples contain no red blood cells, while WT samples do. Red blood cells release hemoglobin RNA into the surrounding liquid, so WT samples carry much more hemoglobin as ambient RNA. When KO and WT cells of the same type are compared, hemoglobin genes look strongly different even in cells that never make hemoglobin, such as neural crest. This is a known false positive, which makes the dataset a useful check: a good method should remove the hemoglobin difference.

The limitation is that hemoglobin is the only gene whose right answer is known. For every other gene, these phases can show where methods disagree but not which one is correct. That question is left to Phase 4, which will use test data with planted answers.

## 2. Setup

All analyses ran on a 20 GB workstation, inside Linux (WSL2) and a software container (Docker), so that the exact software versions are fixed and can be rerun by anyone.

**Table 1. Computing environment**

| Item | Setting |
| --- | --- |
| Container base | Bioconductor 3.23, R 4.6.1 (`bioconductor_docker:RELEASE_3_23-R-4.6.1`) |
| Project images | `ambient-r:0.1` (Phase 2); `ambient-r:0.2`, adding SoupX 1.6.2 (Phase 3) |
| Main packages | DropletUtils, scran, scuttle, edgeR, MouseGastrulationData, muscat; SoupX from Phase 3 |
| Memory available to Linux | 11 GiB in Phase 2; raised to about 13 GiB (plus 8 GB swap) during Phase 3 |
| Container memory cap | 10 GiB in Phase 3, so an overflow stops only the analysis, cleanly |
| Data cache | 933 MB of downloaded data, kept between runs |

Group comparisons in both phases used the same method: counts were summed for each cell type within each sample (pseudobulk) and compared with edgeR's quasi-likelihood test, using the software's current default settings. Keeping this identical means the only thing that changes between approaches is how ambient RNA is handled.

## 3. Phase 2: Reproducing the OSCA analysis

### What was done

We followed the OSCA chapter on ambient RNA [1] step by step, with the same data and settings, and compared neural crest cells between KO and WT samples in three ways: no ambient handling; the 10% filter, which removes genes where more than 10% of counts could come from ambient RNA; and subtraction, which removes each sample's estimated ambient counts. We also ran a formal DE test on the subtracted counts, which the book only displays; this is our addition, not a reproduction.

### Results

**Table 2. Phase 2 results compared with the book**

| Pattern | Book | Our result | Verdict |
| --- | --- | --- | --- |
| Hemoglobins top the DE list with no handling | Yes | Hbb-bh1, Hba-x, Hbb-y ranked 1–3; five hemoglobins in the top 6 | Match |
| Genes removed by the 10% filter | 1,475 | 1,475 (with 15,306 kept and 12,672 untestable, also identical) | Exact match |
| Hemoglobins left after the filter | None | None | Match |
| Subtracted counts | As printed | Identical | Exact match |
| Hemoglobins still DE after subtraction | Implied | Hba-a1 ranked #3, Hba-a2 #4 | Our addition |
| Significant genes (down / up) | 351 / 481 | 262 / 379 | Different (see below) |

The Phase 2 checkpoint, that the hemoglobin patterns match the book, was passed.

### A software change that alters results

We found fewer significant genes and weaker p-values than the book (top results near 1e-32 rather than 0), and one gene, Erdr1, fell from rank 7 to rank 2,833 despite an identical fold change. The cause is a change in edgeR version 4: its quasi-likelihood test now uses a newer method by default (`legacy = FALSE`). Refitting with the old method (`legacy = TRUE`) reproduced the book: 351 down and 480 up, with Erdr1 back at rank 7.

Fold changes, filters and contamination estimates were identical either way; only the statistical test changed. We kept the current default for the benchmark, since that is what researchers using current software will get, and will run the old method once in Phase 4 as a sensitivity check. The finding is a reminder that the same analysis can give different significance results across software versions, which is why every version is recorded.

Phase 2 used at most 8.8 GiB of the 11 GiB available, mostly while loading the raw droplet data.

## 4. Phase 3: Adding SoupX

### Design

Phase 3 adds SoupX [3], a widely used tool that corrects each cell's counts before groups are compared. This is a different kind of method from OSCA's, which works on counts already summed per sample. SoupX needs an estimate of how contaminated each sample is (called rho, the share of counts that are ambient), and we tried two ways of getting it: its automatic estimate, and an estimate guided by hemoglobin genes, which non-blood cells should not express. All five approaches then went through the same group-comparison test (Figure 1).

> **Figure 1. Phase 3 design: five approaches, one shared test.** The Tal1 chimera data (2 KO + 2 WT samples) feeds five ways of handling ambient RNA: no correction, OSCA 10% filter, OSCA subtraction (these three reused unchanged from Phase 2), SoupX automatic and SoupX hemoglobin-guided (new in Phase 3). All five go through the same pseudobulk edgeR test, and the results are compared on hemoglobin ranks, DE gene lists and overlaps.

Only the ambient-handling step differs, so any difference in results comes from it.

### A memory problem and a verified fix

Stock SoupX ran out of memory twice on sample 1 and was stopped by the system. Investigation showed two separate causes inside SoupX itself (Table 3).

**Table 3. Memory problems and fixes**

| Problem | Cause | Fix |
| --- | --- | --- |
| All samples loaded at once | Our first script kept the full dataset in memory while loading each sample's raw droplets | Split the data into one file per sample first; each run loads one sample only |
| Building the ambient profile | SoupX keeps all 679,262 raw droplets and makes near-full copies of them | Compute the same profile ourselves in one pass, then pass it to SoupX through its own supported options (`calcSoupProfile = FALSE`, `setSoupProfile`) |
| Correcting counts | SoupX's correction step creates large temporary matrices, adding about 5 GiB per call | Save and free each result before the next; no change to the method |

Because the second fix changes how SoupX receives one of its inputs, we checked that it gives exactly the same answer as stock SoupX, on a random 100,000-droplet subset of sample 1 small enough for stock SoupX to handle.

**Table 4. Our ambient profile versus stock SoupX**

| Comparison | Result |
| --- | --- |
| Ambient profile (values and gene order) | Identical; largest difference 0 |
| Total ambient counts | 926,860 in both |
| Complete SoupX object | Identical |
| Contamination estimate | 0.046 in both |
| Corrected counts (same random seed) | Identical |

The results are bit-for-bit identical, as expected, since the profile is a sum of whole-number counts. The benchmark therefore still tests SoupX as researchers use it, only computed with less memory.

With these fixes the full run finished under the 10 GiB cap. Each sample took about 4 minutes and peaked at 8.86 to 9.35 GiB of memory, leaving only about 0.65 GiB of margin.

## 5. Phase 3 results

### 5.1 The two contamination estimates disagree

**Table 5. Contamination estimates (rho) per sample**

| Sample | Group | Automatic | Hemoglobin-guided | Hemoglobin share of ambient RNA |
| --- | --- | --- | --- | --- |
| 1 | KO | 0.049 | 0.0050 | 0.21% |
| 2 | KO | 0.047 | 0.0050 | 0.21% |
| 3 | WT | 0.036 | 0.046 | 5.63% |
| 4 | WT | 0.037 | 0.048 | 6.09% |

In the WT samples the two estimates roughly agree, at about 4%. In the KO samples they differ about tenfold. As a result, the two methods disagree about which group is more contaminated: the automatic estimate rates KO slightly higher than WT (about 1.3 times), while the hemoglobin-guided estimate rates WT about 9.4 times higher than KO.

We checked that the 0.0050 values are genuine rather than a built-in minimum. The hemoglobin-guided estimate is a simple ratio: hemoglobin counts found in cells, divided by the counts expected if the cells were entirely ambient RNA. In sample 1 that is 2,077 divided by 415,997. Neither SoupX nor our scripts contains a lower bound.

### 5.2 Why the KO estimates disagree

The hemoglobin-guided estimate is low because KO cells contain about ten times less hemoglobin than their ambient profile predicts. At the automatic estimate of 4.7%, sample 1's cells should hold about 19,600 hemoglobin counts; they hold 2,077. We tested whether a few unusual droplets were inflating the ambient profile's hemoglobin (Table 6).

**Table 6. Where the ambient hemoglobin comes from**

| Check | KO samples | WT samples |
| --- | --- | --- |
| Share of ambient hemoglobin in the top 1% of ambient droplets | 88–89% (54% if spread at random) | Matches a random spread |
| Ambient droplets carrying any hemoglobin | 7,800 (12,600 if random) | – |
| Droplets that look like red blood cells | 0 | – |
| Hemoglobin-guided rho using only droplets under 10 counts | Rises from 0.005 to 0.014 | Changes by 15–19% |

In KO samples, ambient hemoglobin is concentrated in a small set of droplets, and excluding the higher-count droplets from the ambient profile nearly triples the estimate. These droplets do not look like intact red blood cells, and this data cannot say what they are. Even so, the adjusted KO estimate (0.014) stays about 3.4 times below the automatic one, so this explains only part of the gap. Which estimate is correct cannot be settled without data where the true contamination is known.

### 5.3 Effect on the hemoglobin false positive

**Table 7. What each approach did to the hemoglobin false positive**

| Approach | Effect |
| --- | --- |
| No correction | Hbb-bh1, Hba-x and Hbb-y rank 1–3 |
| OSCA 10% filter | All hemoglobin genes removed from testing |
| OSCA subtraction | Hba-a1 and Hba-a2 remain significant (ranks 3 and 4) |
| SoupX automatic | False positive **stronger**: Hbb-bh1 log fold change from −8.1 to −13.4; 6 hemoglobin genes still significant |
| SoupX hemoglobin-guided | Hbb-bh1, Hba-x and Hbb-y removed; overall gene list very close to OSCA subtraction (overlap score 0.906 out of 1) |

The most striking result is that SoupX automatic made the false positive worse. Figure 2 shows our interpretation of why.

> **Figure 2. How uneven correction widened the hemoglobin false positive.** Left (KO): KO cells hold 10x less hemoglobin than the soup predicts → automatic SoupX subtracts about 4.8% of an ambient profile low in hemoglobin → hemoglobin counts pushed to near zero. Right (WT): WT cells carry hemoglobin from ambient RNA → automatic SoupX subtracts about 3.7% (the hemoglobin-guided estimate is about 4.7%) → some ambient hemoglobin stays behind. Both lead to: the false gap widens (Hbb-bh1 log fold change −8.1 to −13.4). This is our interpretation of the estimates in Table 5, not a separate test.

The automatic method subtracts a larger share from KO cells, using an ambient profile low in hemoglobin, so KO cells' small hemoglobin counts drop to near zero. It subtracts less from WT cells than the hemoglobin-guided estimate suggests, so some ambient hemoglobin remains. KO values pushed down while WT values stay partly in place widens the gap, and fold changes involving near-zero counts become extreme.

<p align="center"><img src="../figures/report/phase3_hemoglobin_ranks.png" alt="Figure 3: rank by p-value (log scale, 1 = top) of each hemoglobin gene in the neural crest KO versus WT comparison, for no correction, OSCA 10% filter, OSCA subtraction, SoupX automatic and SoupX hemoglobin-guided. Without correction and with SoupX automatic, hemoglobin genes rank at or near the top; the 10% filter removes them all; subtraction and hemoglobin-guided SoupX leave Hba-a1 and Hba-a2 in the top 10." width="700"></p>

***Figure 3. Where each hemoglobin gene ranks in the neural crest comparison, by approach** (rank by p-value, 1 = top; crosses at the bottom = removed or not tested). Table 7 summarises the same results.*

## 6. Discussion

### What these phases show

Phase 2 confirms the pipeline can be trusted: it reproduces the published analysis, and the one difference was traced to a documented software change. Phase 3's checkpoint, clear and explainable differences between approaches, was also passed: each approach treated the hemoglobin false positive differently, and each difference has an explanation.

The main finding is that **a correction tool's own contamination estimate can differ between groups, and that choice decides whether a false difference shrinks or grows.** Run with its automatic estimate, SoupX made the hemoglobin false positive stronger. Run with a hemoglobin-guided estimate, it removed it. This is a real-data example of one of the project's research questions, whether correction can create or worsen false differences, and fits an earlier report that some tools under-correct heavily contaminated genes [4].

### Limitations

Hemoglobin is the only gene with a known answer here, so we cannot say which approach is correct for any other gene, or which contamination estimate is true for the KO samples. The KO hemoglobin-guided estimate also rests on a small signal: 1,400 to 2,100 hemoglobin counts, from genes making up 0.2% of the ambient RNA. In sample 2, SoupX's step for excluding cells that genuinely express hemoglobin also dropped three large non-blood cell groups, probably because even small hemoglobin counts look like real expression when the ambient level is this low. Finally, this is one dataset with two samples per group.

### Implications for Phase 4

| Issue | Plan |
| --- | --- |
| Conclusions depend on which SoupX estimate is used | Report both estimates in the benchmark |
| Memory margin is only about 0.65 GiB | Run each heavy step in its own R process, and reuse the one-pass ambient profile |
| edgeR's changed default | Run the old method once as a sensitivity check |
| Which contamination estimate is right is unknown | Phase 4's simulation plants known contamination, so estimates can be checked against the truth |

The unresolved question from Phase 3, which estimate is right, is exactly what Phase 4's simulated data is designed to answer.

## 7. Reproducibility

All code and the dated decision log (`docs/decision_log.md`) are under version control; downloaded data and results files are kept out of the repository and can be regenerated.

**Table 8. Scripts and checks**

| File | Purpose |
| --- | --- |
| `analysis/00_check_environment.R` | Confirms every package loads and records versions |
| `analysis/01_osca_reproduction.R` | Phase 2: reproduces the OSCA chapter |
| `analysis/02a_split_samples.R` | Phase 3: writes one file per sample, to limit memory |
| `analysis/soupx_helpers.R` | Phase 3: the one-pass ambient profile |
| `analysis/02_soupx_comparison.R` | Phase 3: the five-approach comparison |
| `analysis/checks/02a_edger_legacy_check.R` | Confirms the edgeR default change explains the Phase 2 differences |
| `analysis/checks/03a_soupx_profile_check.R` | Confirms our ambient profile is identical to stock SoupX |
| `analysis/checks/03b_soupx_hb_rho_check.R` | Confirms the hemoglobin-guided estimates have no floor |
| `analysis/checks/03c` (soup hemoglobin check) | Tests where the ambient hemoglobin comes from |
| `scripts/poll_container_memory.sh` | Logs memory per second during runs |

Phase 2 was committed as `43b89b8` and Phase 3 as `f4a17fe`.

## References

1. Lun A. et al. [Multi-Sample Single-Cell Analyses with Bioconductor, Chapter 5: Problems with ambient RNA](https://bioconductor.org/books/3.13/OSCA.multisample/ambient-problems.html). Bioconductor (2021).
2. Pijuan-Sala B. et al. A single-cell molecular map of mouse gastrulation and early organogenesis. Nature 566, 490–495 (2019).
3. Young M.D., Behjati S. SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. GigaScience 9, giaa151 (2020).
4. Wang W. et al. [scCDC: a computational method for gene-specific contamination detection and correction in single-cell and single-nucleus RNA-seq data](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11112958/). Genome Biology 25, 136 (2024).
