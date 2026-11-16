# Ambient RNA and condition-level differential expression: a ground-truth benchmark

When ambient RNA differs between conditions, single-cell differential expression (DE) can report genes that did not change. This repository contains a benchmark that measures, against planted truth, what ambient-RNA correction tools and filters do to pseudobulk DE when one group carries more ambient RNA than the other.

> **Manuscript:** Janaki Balasubramanian, *Ambient RNA correction protects condition-level differential expression only when the soup is representative: a ground-truth benchmark* (in preparation). Preprint link to follow.

## Main findings

- **Uncorrected DE is not safe.** With extra ambient RNA in one group, uncorrected pseudobulk DE called up to 99% of strongly ambient genes, plus many genes the ambient pool lacks (through dilution).
- **Corrections remove the ambient false positives.** OSCA subtraction, SoupX and DecontX kept them at five genes or fewer, with calibrated false discovery.
- **Filters remove the genes instead.** OSCA-style filters reached zero ambient false positives by discarding nearly all real changes in ambient-enriched genes, and did not catch dilution.
- **Corrections differ in what they keep.** They bias fold changes in method-specific directions, and their ranking changed with the sample set.
- **Correction depends on a representative empty-droplet profile.** When the ambient RNA entering cells differed in composition from that in empty droplets, every correction failed at strong mismatch. A pre-registered diagnostic for this situation did not reach its pre-set bar.

## Design

```
11 wild-type mouse embryo samples (E8.0-E8.5, with empty droplets)
  -> 36 balanced 5 vs 6 fake-group splits, 5 seeds
  -> planted changes by binomial thinning in 4 cell types
  -> extra ambient RNA added to group B (fraction f, native capture c)
  -> ambient handling: none, 3 OSCA methods, SoupX (2 modes), DecontX, FastCAR
  -> one pseudobulk edgeR test for every method
  -> scoring against the planted truth, by gene class
```

Genes are classed by how ambient they are: **A** (real change, not ambient), **B** (no change, strongly ambient: calling it is a false positive) and **C** (real change, moderately ambient: the hardest case).

Stress tests vary the composition of the ambient RNA reaching cells (mismatch), contaminate both groups equally, and replace true cell types with data-derived clusters. Every judged statement and verdict rule was fixed before the runs it governs; the dated record is in the [decision log](docs/decision_log.md), and the phase reports are in [docs/reports](docs/reports/).

## Repository layout

| Path | Contents |
| --- | --- |
| `analysis/` | R scripts: simulation, methods, DE, scoring, summaries |
| `analysis/checks/` | Verification scripts behind every design decision, plus two tracked reference inputs (known exceptions; the 36 balanced splits) |
| `scripts/` | Step runner, memory logger, step-list generators, `reproduce_seed.sh` |
| `scripts/chains/` | The step lists and chain scripts used for the original runs, kept as a record |
| `scripts/full/` | Step lists for the full benchmark where no original list exists (single steps; null and recovery lists rebuilt from their logs) |
| `containers/r-env/` | Dockerfile for the analysis image |
| `docs/` | Design documents and the decision log |
| `docs/reports/` | Phase reports (literature review, OSCA reproduction, benchmark, diagnostic) |
| `reference/seed1/` | Reference seed-1 summary and md5 sums of its deterministic outputs, for checking a rerun |
| `data/`, `results/` | Created when you run the pipeline (not tracked) |
| `.project-root` | Marks the project root; scripts check for it before running |

`analysis/checks/04c_splits_primary.csv` is a tracked copy of the output of check 04c, the 36 batch-balanced 5-vs-6 sample splits. It can be regenerated with checks 04a and 04c, which need about 145 MB of extra downloads.

## Requirements

- Linux or WSL2, with about 14 GB of RAM available to Docker (each step runs under a 10 GiB cap)
- Docker
- Disk: about 10 GB for one seed; about 100 GB for the full benchmark
- Internet access for the first run (Bioconductor data download, about 1.3 GB)

Software versions are pinned in the container: R 4.6.1, Bioconductor 3.23, SoupX 1.6.2, celda 1.28.0 (DecontX), FastCAR 0.1.0.

## Quick start: reproduce one seed

```bash
git clone https://github.com/janaki-bio/ambient-rna-contamination-benchmark.git
cd ambient-rna-contamination-benchmark

# 1. Build the analysis image
docker build -t ambient-r:0.4 containers/r-env

# 2. Run seed 1 end to end: data download and checks, base data, plan,
#    simulation, simulation checks, all methods, DE and scoring
IMAGE=ambient-r:0.4 bash scripts/reproduce_seed.sh 1
```

Seed 1 takes about 5 hours from an empty cache on a 6-core machine, with a peak of about 8 GiB per step. If the run is interrupted, run the same command again: finished steps are skipped.

Logs are written to `results/reproduce/seed1/`, and the seed's summary to `results/04_methods/seed1/summary.txt`. The last step, `verify_base_checks`, confirms that the base data passed its checks against the 04e and 04c references; it should report 11 of 11 samples and 36 of 36 splits.

To check the run against the published results, compare `results/04_methods/seed1/summary.txt` with `reference/seed1/summary.txt`. Every value should match exactly, because all random draws are seeded from the recorded plan; only the run time on the first line and the seconds on the last differ. To check the key seed-1 output files byte for byte, run `md5sum -c reference/seed1/md5.txt` from the project root.

## Running the full benchmark

Every run goes through `scripts/run_steps.sh <step list> <log folder>`: one container per step under the 10 GiB cap, stopping at the first failure; steps whose output exists are skipped on a rerun. Step lists come from the generators in `scripts/`, from `scripts/chains/` (the original hand-written lists) or from `scripts/full/` (lists for steps that were run on their own, and two lists rebuilt from logs). Run from the project root, in this order. The original runs took about 120 hours of compute in total (times per part from their logs).

Only the primary grid's seed 1, the null scenario and the recovery pseudobulks have been rerun from a clean clone; the other commands reproduce the original runs, but their timings come from the original logs.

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

Needs everything above.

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

## Use of AI tools

Analysis code was written with the assistance of Claude Code (Anthropic), and planning, checking and drafting were assisted by Claude (Anthropic). The author designed the study, made and recorded every analytical decision, and reviewed all code and results.

## Citation

If you use this benchmark, please cite the preprint (link to follow) and the archived release: [Zenodo DOI].

## License

Code: MIT License (see `LICENSE`). Documents in `docs/`: CC BY 4.0 (see `LICENSE-docs`).

## Contact

Questions and bug reports: please open an issue on this repository.
