# Reproducing the full benchmark

How to rerun one split as a check, or every part of the study.

## One seed or everything?

The study was run on 5 seeds. A seed is one complete repeat of the main benchmark with a different random split of the samples into groups, and different random draws for the planted differences and the added soup. The results are averaged over the 5 seeds.

**Rerunning one seed (seed 1) is a spot check, not the full study.** It answers one question: does the pipeline give exactly the same numbers on your machine? Seed 1 is the one with stored reference results (`reference/seed1/`), so a rerun can be compared value by value and file by file. One seed takes about 5 hours, against about 120 hours for everything. If seed 1 matches, the code, container and data download are working, and the other seeds use the same code with different random draws. The commands are under [Reproduce one seed](#reproduce-one-seed) below.

Running everything regenerates every results file the reports draw on. Exact reproduction has been checked under image `ambient-r:0.5` for seed 1 of the main benchmark and seed 1 of the soup-mismatch stress test; the other parts were run under earlier images and have not been rerun under 0.5.

## What each part reproduces

Section numbers refer to the [Phase 4 report](reports/phase4_report.md) (the main benchmark and stress tests) unless stated.

| Part | What it is | Results it reproduces | Time |
| --- | --- | --- | --- |
| Primary grid, seeds 1–5 | The main benchmark: every method at every contamination level, on all 5 splits. Includes the cross-seed tables and figures. | Phase 4 report, sections [3](reports/phase4_report.md#3-validation)–[5](reports/phase4_report.md#5-secondary-results), including the primary results in [section 4](reports/phase4_report.md#4-primary-results-c--6) | about 21 h |
| Null and recovery | Checks that the test behaves correctly before any soup is added: almost no calls when nothing differs (null), and planted differences found (recovery) | Phase 4 report, sections [3.3](reports/phase4_report.md#33-null-scenario) and [3.4](reports/phase4_report.md#34-recovery-without-contamination) | about 10 min |
| Sensitivity analyses | Reruns with one thing changed (older edgeR test, fewer samples, without pool 24, different soup ranges for SoupX) to see which conclusions hold | Phase 4 report, [section 6](reports/phase4_report.md#6-sensitivity-sets) | about 13 h |
| FastCAR | Stress test A: the tool designed for group comparisons, at three settings, on the main-benchmark scenarios | Phase 4 report, [section 9.5](reports/phase4_report.md#95-fastcar) | about 19 h |
| Other stress tests | Clusters found from the data; equal contamination in both groups; soup mismatch between cells and empty droplets | Phase 4 report, sections [9.3](reports/phase4_report.md#93-composition-mismatch-breaks-correction), [9.4](reports/phase4_report.md#94-equal-contamination-and-the-common-profile-control) and [9.6](reports/phase4_report.md#96-data-derived-clusters) | about 57 h |
| Stress-test scoring | Judging the stress-test statements, the common-profile control, and recovery at equal error rates | Phase 4 report, sections [9.2](reports/phase4_report.md#92-verdicts), [9.4](reports/phase4_report.md#94-equal-contamination-and-the-common-profile-control) and [9.7](reports/phase4_report.md#97-recovery-at-matched-error-exploratory) | about 10 h |
| Report data | Per-gene results and the data pack the Phase 4 report's tables come from | Every table in the [Phase 4 report](reports/phase4_report.md) | about 40 min |
| Phase 5 diagnostic (optional) | See below | The [Phase 5 diagnostic report](reports/phase5_report.md) | about 20 h |

### What the Phase 5 diagnostic is, and why it is optional

The stress tests showed that corrections fail when the soup in empty droplets does not represent the soup that reached the cells. Phase 5 asked whether a user could detect that from their own data. It computes signals available in real data, such as disagreement between different contamination estimates, for every simulated sample, then tests whether candidate combinations of those signals separate the "soup matches" cases from the "soup differs" cases. Before testing on new held-out data, the best candidate had to reach 70% sensitivity at 90% specificity in development (the final target was 80%). The best candidate reached 66%, so the study stopped there.

It is optional because the benchmark's findings do not depend on it: it is a separate question asked after the benchmark. Run it only to reproduce the [diagnostic report](reports/phase5_report.md). It needs every part above to have run first, because its signals are computed on the benchmark's simulated data.

## Requirements

- Linux or WSL2, with about 14 GB of RAM available to Docker (each step runs under a 10 GiB cap)
- Docker
- Disk: about 11 GB for one seed; about 100 GB for the full benchmark
- Internet access for the first run (Bioconductor data download, about 1.3 GB)
- Python 3, standard library only, on the host machine: six summary and check scripts in `analysis/checks/` (`*.py`) are run outside the container

Software versions are pinned in the container: R 4.6.1, Bioconductor 3.23, DropletUtils 1.32.1, scran 1.40.0, scuttle 1.22.0, edgeR 4.10.7, MouseGastrulationData 1.26.0, muscat 1.26.0, SoupX 1.6.2, celda 1.28.0 (DecontX), qlcMatrix 0.9.9, FastCAR 0.1.0, Seurat 6.0.0 and SeuratObject 5.4.0. The image build stops if any of these versions differs. The full list of installed packages in images 0.4 and 0.5 is in [`containers/r-env/packages/`](../containers/r-env/packages/).

**Image tags in script headers.** Each analysis script's header shows an example `docker run` command with the image tag that was current when the script was written (`ambient-r:0.1` to `0.4`). Each tag up to 0.4 only adds packages to the one before. Image 0.5 is a fresh build of the same Dockerfile, so it installed the versions served at build time: 24 packages changed version, including DropletUtils (1.32.0 to 1.32.1), edgeR (4.10.5 to 4.10.7) and Seurat (5.5.1 to 6.0.0); 19 dependencies of Seurat 5 are no longer installed, and 3 packages are new (compare the two lists in `containers/r-env/packages/`). `ambient-r:0.5` runs every script, and `scripts/run_steps.sh` uses it by default.

**Image used for the reported results.** All results were produced with images up to `ambient-r:0.4`, which had DropletUtils 1.32.0, edgeR 4.10.5 and Seurat 5.5.1. Bioconductor 3.23 no longer serves those versions, so a fresh build gives 0.5. Seed 1 of the main benchmark and seed 1 of the soup-mismatch stress test reproduce exactly under 0.5. The stress test with clusters found from the data uses Seurat for clustering and has not been rerun under 0.5, so its clusters may differ.

`analysis/checks/04c_splits_primary.csv` is a tracked copy of the output of check 04c, the 36 batch-balanced 5-vs-6 sample splits. It can be regenerated with checks 04a and 04c, which need about 145 MB of extra downloads.

## Reproduce one seed

```bash
git clone https://github.com/janaki-bio/ambient-rna-contamination-benchmark.git
cd ambient-rna-contamination-benchmark
docker build -t ambient-r:0.5 containers/r-env
IMAGE=ambient-r:0.5 bash scripts/reproduce_seed.sh 1
```

This runs seed 1 end to end: data download and checks, base data, plan, simulation, simulation checks, all methods, DE and scoring. It takes about 5 hours from an empty cache on a 6-core machine, with a peak of about 8 GiB per step. If it is interrupted, run the same command again: finished steps are skipped.

## Checking a seed-1 run

Logs are written to `results/reproduce/seed1/`, and the seed's summary to `results/04_methods/seed1/summary.txt`. The last step, `verify_base_checks`, confirms that the base data passed its checks against the 04e and 04c references; it should report 11 of 11 samples and 36 of 36 splits.

To check the run against the published results, compare `results/04_methods/seed1/summary.txt` with `reference/seed1/summary.txt`. Every value should match exactly, because all random draws are seeded from the recorded plan; only the date and time on the first line and the elapsed seconds on the line before the final `Done.` differ. To compare everything else: `diff <(sed '1d' results/04_methods/seed1/summary.txt | head -n -2) <(sed '1d' reference/seed1/summary.txt | head -n -2)`, which should print nothing. To check the key seed-1 output files byte for byte, run `md5sum -c reference/seed1/md5.txt` from the project root.

## Optional: the soup-mismatch test on seed 1

The soup-mismatch stress test is the test behind "often not" in the main result. After seed 1 of the main benchmark, its seed 1 can be rerun and checked the same way:

```bash
IMAGE=ambient-r:0.5 bash scripts/reproduce_mm_seed1.sh
```

This runs FastCAR on the scenarios the test is compared with, generates the six mismatch scenarios for the seed's group B samples and checks them, runs the seven atlas methods and the three FastCAR settings on them, then DE and scoring. It takes about 6.5 hours on a 6-core machine and about 4.5 GB of disk beyond the seed-1 run. Every step line is the seed-1 line of the full-benchmark step lists; the script header lists where each comes from.

Some tools fail on some samples, as in the original run: FastCAR's recommended setting stops with "range too small" on sample 28 in 8 scenarios, and SoupX with hemoglobin genes stops on samples 33 and 34 at full mismatch (estimated contamination 0.61 and 0.57). These failures are recorded in `failures.csv`, the run continues, and they are part of the reference.

To check the run, run `md5sum -c reference/mm_seed1/md5.txt` from the project root: 16 files (scores, scores by cell type, planted genes, contamination estimates and failures, for both scoring sets) should report OK. The two `summary.txt` files are not in the list, because they record the date and run time. Their line 7 counts the group A sample-scenarios that reuse the no-contamination results: a clean run reports 40, and the original run reported 35, because its project still held group A method files for 10% contamination from an earlier check that this reuse gives identical results. The scores are identical either way.

## Running the full benchmark

Every run goes through `scripts/run_steps.sh <step list> <log folder>`: one container per step under the 10 GiB cap, stopping at the first failure; steps whose output exists are skipped on a rerun. Step lists come from the generators in `scripts/`, from `scripts/chains/` (the original hand-written lists) or from `scripts/full/` (lists for steps that were run on their own, and two lists rebuilt from logs). Run from the project root, in this order. The original runs took about 120 hours of compute in total (times per part from their logs).

Only the primary grid's seed 1, the soup-mismatch test's seed 1, the null scenario and the recovery pseudobulks have been rerun from a clean clone; the other commands reproduce the original runs, but their timings come from the original logs.

```bash
R=scripts/run_steps.sh; C=scripts/chains; F=scripts/full

# Primary grid, seeds 1-5 (about 21 h; data downloaded once)
for k in 1 2 3 4 5; do bash scripts/reproduce_seed.sh $k || break; done
bash $R $F/grid_summary.txt results/04_grid/logs/summary                   # cross-seed tables and figures (1 min)
bash $R $F/null.txt results/04_null/logs                                   # null scenario, 40 DE runs (5 min; list rebuilt from the log)
bash $R $F/recovery.txt results/04_recovery/logs                           # uncontaminated recovery (5 min; list rebuilt from the log)

# Sensitivity analyses (about 13 h)
bash $R $C/04_sens/steps/sets.txt results/04_sens/logs/sets                # sample sets (1 min)
bash $R $C/04_sens/steps/sets_123.txt results/04_sens/logs/sets_123        # legacy edgeR, one per pool, no pool 24 (2 h)
bash $R $C/04_sens/steps/stage_group.txt results/04_sens/logs/stage_group  # ~ stage + group model (1 h)
bash $R $C/04_sens/steps/check_04r.txt results/04_sens/logs/check_04r      # soup windows for the SoupX ranges (1 min)
mkdir -p results/04_sens/steps
bash scripts/make_soupx_range_steps.sh > results/04_sens/steps/soupx_range.txt
bash $R results/04_sens/steps/soupx_range.txt results/04_sens/logs/soupx_range       # SoupX soup ranges: methods and DE (9 h)
bash $R $C/04_sens/steps/soupx_range_de.txt results/04_sens/logs/soupx_range_de      # repeats that DE, then summaries (1.5 h)

# FastCAR (about 19 h)
bash scripts/make_fastcar_steps.sh
for l in 3a_seed1 3b_seeds2to5 3c_oracle; do ALLOW_EXIT=137 bash $R results/04b_fastcar/steps/$l.txt results/04b_fastcar/logs/${l%%_*} || break; done

# Stress test: data-derived clusters (about 25 h)
bash scripts/make_datacl_steps.sh
for l in 4_checks 4a_seed1 4b_seeds2to5; do bash $R results/04b_datacl/steps/$l.txt results/04b_datacl/logs/${l%%_*} || break; done

# Stress test: equal contamination in both groups (about 10 h)
bash scripts/make_eq_steps.sh
bash $R $C/04b_eq/steps/6a_generate.txt results/04b_eq/logs/6a
bash $R $C/04b_eq/steps/6b_checks.txt results/04b_eq/logs/6b
bash $R results/04b_eq/steps/6c_methods.txt results/04b_eq/logs/6c
ALLOW_EXIT=137 bash $R results/04b_eq/steps/6d_fastcar.txt results/04b_eq/logs/6d

# Stress test: composition mismatch (about 22 h)
bash scripts/make_mm_steps.sh
bash $R results/04b_mm/steps/7a_generate.txt results/04b_mm/logs/7a
bash $C/04b_mm/diag/run_each.sh results/04b_mm/steps/7b_checks.txt results/04b_mm/logs/7b   # one step per call: a listed known exception fails its own step only
bash $R results/04b_mm/steps/7c_methods.txt results/04b_mm/logs/7c
ALLOW_EXIT=137 bash $R results/04b_mm/steps/7d_fastcar.txt results/04b_mm/logs/7d

# Stress-test DE, judged statements, common-profile control, matched-error analysis (about 10 h)
bash $R $C/04b_de/steps/8_1_de.txt results/04b_de/logs/8_1
bash $R $F/statements.txt results/04b_de/logs/statements                   # judged statements (1 min)
# The next two loops do what $C/04b_eqcp/run_chain.sh and $C/04b_matched/run_chain.sh did; those
# scripts find the project root from their own path and only run from results/04b_eqcp/ and results/04b_matched/.
bash scripts/make_eqcp_steps.sh
for l in cp_a_generate cp_b_checks cp_c_methods cp_d_fastcar cp_e_null; do ALLOW_EXIT=137 bash $R results/04b_eqcp/steps/$l.txt results/04b_eqcp/logs/$l || break; done
for l in e_refit e_analyse; do bash $R $C/04b_matched/steps/$l.txt results/04b_matched/logs/$l || break; done

# Phase 4 report data (40 min): per-gene DE detail, then the data pack
bash $R $C/04_report/steps/de_detail.txt results/04_report/logs
bash $R $F/report_pack.txt results/04_report/logs_pack
```

Report tables only: `analysis/04_false_calls_by_class.R` (false calls by class at chosen scenarios, from the per-gene DE detail; post hoc, not used by the data pack).

### Optional: Phase 5 diagnostic (about 20 h)

Needs everything above. What it is and why it is optional: see [above](#what-the-phase-5-diagnostic-is-and-why-it-is-optional).

```bash
bash scripts/make_05_step2_steps.sh
for l in 2_checks 2_main; do bash $R results/05_dev/steps/$l.txt results/05_dev/logs/$l || break; done   # signals and checks (16 h)
for l in 3_eq_datacl 3a_depth 3a_tables 3b_single 3c_candidates; do bash $R $C/05_dev/steps/$l.txt results/05_dev/logs/$l || break; done   # (4 h)
```

The other lists in `scripts/chains/05_dev/` (`*_resume`, `2_rerun_sets`) record resumed and repeated runs of the original; a fresh run does not need them.

## Reproducibility notes

- Every step runs in its own R process inside the container, under a 10 GiB memory cap.
- All random draws are seeded by seed, scenario and sample, so any file can be regenerated exactly.
- Outputs are written atomically; check scripts compare regenerated files byte for byte with stored ones.
- Three simulation checks failed in single files across the study. They are listed, with the policy that governs them, in `analysis/checks/*_known_exceptions.csv`, and every main result is also reported without them.
