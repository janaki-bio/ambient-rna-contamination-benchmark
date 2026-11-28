# Reading guide

The four reports follow the order in which the work was done, not the order of importance. This page suggests where to start. Unfamiliar terms are explained in the [glossary](../GLOSSARY.md).

## If you have 10 minutes

Start with **[Key findings in full](../FINDINGS.md)**: the seven findings with their figures, in plain language. Then, in the main report:

1. **Main benchmark, abstract** ([phase4_report.md](phase4_report.md)). The headline in one page.
2. **Main benchmark, section 9.3: "Composition mismatch breaks correction".** The most important result: where the headline stops applying. It sits in an addendum because the stress tests were run after the main report was written.
3. **Main benchmark, sections 7.6 and 9.8.** Practical advice for anyone comparing groups in single-cell data.

## If you have an hour

| Read | For |
| --- | --- |
| [Literature review](phase0_report.md), sections 1–3 | The problem, what earlier studies did and did not show, and the gap this project fills |
| [Main benchmark](phase4_report.md), section 2 | How the test data were built: samples, fake groups, planted differences, added contamination, methods |
| Main benchmark, sections 4–5 | The primary results (false positives, planted differences kept) and secondary ones (dilution, fold-change accuracy, contamination estimates) |
| Main benchmark, section 9 | The stress tests: FastCAR, equal contamination, composition mismatch, data-derived clusters |
| [Warning diagnostic](phase5_report.md), abstract and section 7 | Why a check for unrepresentative soup did not reach its bar, and what that means |

## Background: why this question was still open

| Earlier work | What it showed | What it could not show | Why that gap matters |
| --- | --- | --- | --- |
| Decontamination benchmarks (Cargnelli et al. 2026; Nie et al. 2026; Schroeder et al. 2026) | How well tools clean the counts in each cell | Whether comparisons between groups end up right | Clean-looking counts can still give wrong group comparisons: a tool can leave a little soup in every cell of one group, or remove real signal along with the soup. Users act on the comparison, not on the counts. |
| FastCAR (Berg et al. 2023) | Correction changes which genes come out significant in a real group comparison | Which version was correct | Real data has no answer key, so a reader cannot tell whether correction removed false results or real ones. |
| DE benchmarks (Squair et al. 2021; Junttila et al. 2022) | Sample-level (pseudobulk) tests give accurate results on data with planted differences | How those tests behave when ambient RNA differs between groups | These benchmarks are why pseudobulk is the recommended test, but their test data had no ambient RNA. In the studies reviewed, the recommended test had not been checked against this problem. |

Full comparison: sections 2–3 of the [literature review](phase0_report.md).

## The four reports

| Report | Question | Answer in one line |
| --- | --- | --- |
| **[Literature review and study design](phase0_report.md)** (Phase 0) | Has anyone tested whether ambient-RNA correction protects group comparisons, against a known answer? | In a targeted search, no study combined planted truth, uneven contamination, sample-level comparisons, and tools versus filters. |
| **[Reproducing the OSCA example; first SoupX test](phase2-3_report.md)** (Phases 2–3) | Can the known hemoglobin false positive be reproduced, and does SoupX remove it? | Reproduced. SoupX's two modes disagreed about which group was more contaminated: one made the false positive stronger, the other removed it. |
| **[Main benchmark and stress tests](phase4_report.md)** (Phases 4 and 4b) | What does each method do to group comparisons, against a known answer? | Corrections remove ambient false positives when the empty-droplet soup matches the soup in cells. Filters also remove genes with planted differences. Under strong mismatch, most corrections fail. |
| **[Attempted warning diagnostic](phase5_report.md)** (Phase 5) | Can a user tell from real data whether correction can be trusted? | Not reliably: the best candidate reached 66% sensitivity in development, below the 70% early-stop threshold, so the work stopped before any held-out test. |

## Supporting documents

| Document | What it contains | Read it if you want to know |
| --- | --- | --- |
| [Phase 4 design](../phase4_design.md) | The full benchmark recipe, agreed on 3 October 2026 before any results: which samples, how the fake groups were split, the test model, which cell types, how changes were planted, how soup was added (f, c), how genes were classed (r), the scenarios, and how results were scored. Section 11 holds the scoring rules, the primary results (T1, T2) and the sensitivity statements S1–S5. | Exactly how the test data were built, or what counted as a pass before the results were seen |
| [Phase 4b design](../phase4b_design.md) | The five stress tests, frozen on 11 October 2026 before any of them ran: (A) FastCAR, (B) equal contamination in both groups, (C) soup mismatch between cells and empty droplets (w_cell), (D) clusters found from the data, (E) recovery compared at equal error rates. Section F lists the statements (F1, E1–E2, M1a–M2, D1–D2) and the holds / fails / inconclusive rule. | What each stress test changed, and what result would have counted as a failure |
| [Phase 5 design](../phase5_design.md) | The diagnostic study, frozen on 23 October 2026: what counts as an unrepresentative soup, the signals computable from real data, the candidate diagnostics, and the go/no-go bar (80% sensitivity at 90% specificity, on held-out data). A note at the top records that it stopped on 24 October, under an early-stop rule added that day. | How the diagnostic was meant to work, and why it stopped |
| [Decision log](../decision_log.md) | First, the 46 decisions in force, numbered and cited elsewhere as "decision N". Then one dated entry for every step: what was decided and why, what was run, what was checked, and what failed. Long (about 2,700 lines). | The reason behind a specific choice or number; search it for the decision number or date |

Commit identifiers in the reports refer to the development repository, which is archived privately and available on request.

## Repository layout

| Path | Contents |
| --- | --- |
| `analysis/` | R scripts: simulation, methods, DE, scoring, summaries ([guide](../../analysis/README.md)) |
| `analysis/checks/` | Verification scripts behind each design decision, plus two tracked reference inputs |
| `scripts/` | Step runner, step-list generators, `reproduce_seed.sh` ([guide](../../scripts/README.md)) |
| `containers/r-env/` | Dockerfile for the analysis image |
| `docs/` | Glossary, full findings, design documents, decision log, reproduction guide |
| `docs/reports/` | The four reports and this reading guide |
| `docs/reports/numbers/` | The source numbers behind the Phase 4 and Phase 5 reports: [main benchmark](numbers/phase4_benchmark_numbers.md) (with its tables as CSV in [`phase4_tables/`](numbers/phase4_tables/)), [stress tests](numbers/phase4b_stress_test_numbers.md) and [diagnostic](numbers/phase5_diagnostic_numbers.md) |
| `docs/figures/` | Figures used in the README, the findings page and the reports, with the scripts that draw them; `report/` holds charts copied unchanged from the analysis outputs |
| `reference/seed1/` | Reference results for checking a rerun of seed 1 |
| `data/`, `results/` | Created when you run the pipeline (not tracked) |

What the scripts in `analysis/` are, by phase: [`analysis/README.md`](../../analysis/README.md). How each part of the benchmark is run: [`scripts/README.md`](../../scripts/README.md).
