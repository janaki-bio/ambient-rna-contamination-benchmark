# 04b_fastcar_sample.R
# Phase 4b, step 3 (docs/phase4b_design.md section A, AGREED 2026-10-11):
# FastCAR (RUG 42b2d34, 0.1.0; image ambient-r:0.4) on one sample of one
# scenario, ONE VARIANT PER R PROCESS. The per-sample counterpart of
# 04_methods_sample.R: saves the pseudo-bulk per tested type of the corrected
# counts for the DE step.
#
# SEED, SCENARIO, SAMPLE, VARIANT:
#   primary         fixed cutoff 150, contaminationChanceCutoff 0.005
#   secondary       fixed cutoff 100, 0.05
#   recommended     recommend.empty.cutoff() on
#                   describe.ambient.RNA.sequence(full, 10, 500, 10, 0.005);
#                   determine at 0.005
#   oracle_informed cutoff sensitivity demonstration (not a best case; seed
#                   1, f0 + c = 6 only): peak window [lo, hi] (f0 / group A
#                   native; group B at f > 0 [lo + round(k lo), hi +
#                   round(k hi)]), FastCAR gets full[, total >= lo] and
#                   cutoff hi + 1, 0.005
# FastCAR is applied on the full matrix (all colData cells + all non-cell
# barcodes with > 0 UMIs); its inputs are never modified; only the
# wrapper's own copies are freed (design A).
# Guard: at f > 0 only group B samples are run (group A reuses its f0
# result); a group A sample at f > 0 stops (guard violation). Scenarios with
# groups "both" (Phase 4b B) run every sample.
# Outcome labels (design A), recorded with exit 0:
#   "recommendation unavailable" (describe / recommend errors or NA; failure)
#   "range too small" (< 10,000 barcodes or < 100,000 UMIs with 0 < total <
#     cutoff; failure)
#   "completed, 0 genes corrected" (passes uncorrected, flagged)
#   "completed"; fallback = TRUE when recommend.empty.cutoff() fell back to
#     its first row / first NA row (profile column 3 all 0 or with NA).
# Any other R error (determine, remove, missing input) is not caught: the
# process exits non-zero and scripts/run_steps.sh stops. A run killed at the
# 10 GiB cap (exit 137) writes nothing; run_steps.sh with ALLOW_EXIT=137
# records it ("tool failure (memory cap 10 GiB)") and continues.
# Outputs (save_atomic):
#   data/intermediate/04b_fastcar/<variant>/seed<k>/<scenario>/sample<N>.rds
#     list(seed, scenario, sample, group, variant, settings, ok, outcome,
#          pb = pseudo-bulk of the corrected counts (NULL on failure),
#          profile = FastCAR's per-gene background (genes > 0 only))
#   results/04b_fastcar/<variant>/seed<k>/<scenario>/sample<N>.csv (one row;
#     written last: it marks the unit as done) and, for recommended,
#     sample<N>_profile.csv (describe table).
# Null versions (source "base": null_f0, eq_null_c6_f0.05): SEED=0 (no seed,
#   no plan; outputs under seed0/), group NA, as in 04_methods_sample.R.
#   For Phase 4b scenarios with added soup, k (oracle window only) comes
#   from the scenario file's meta; Phase 4 rows keep the plan's k.
#   OUT_DIR / RES_DIR (optional, Phase 4b step 5) replace the roots
#     data/intermediate/04b_fastcar and results/04b_fastcar (regression
#     checks); defaults unchanged.

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
check_root()
suppressPackageStartupMessages({ library(Matrix); library(FastCAR) })
seed <- as.integer(Sys.getenv("SEED"))
scenario <- Sys.getenv("SCENARIO")
s <- as.integer(Sys.getenv("SAMPLE"))
variant <- Sys.getenv("VARIANT")
SETTINGS <- list(primary = list(cut = 150, cc = 0.005), secondary = list(cut = 100, cc = 0.05),
                 recommended = list(cut = NA, cc = 0.005), oracle_informed = list(cut = NA, cc = 0.005))
if (is.na(seed) || is.na(s) || !(s %in% SIM$samples) || !nzchar(scenario)) stop("Set SEED, SCENARIO and SAMPLE.")
if (!(variant %in% names(SETTINGS))) stop("VARIANT must be one of ", paste(names(SETTINGS), collapse = ", "))
set <- SETTINGS[[variant]]; CC <- set$cc
GRID <- c(start = 10, stop = 500, by = 10)
sc_row <- SIM$scenarios[SIM$scenarios$name == scenario, ]
if (nrow(sc_row) != 1) stop("Unknown scenario ", scenario)
src_base <- sc_row$source == "base"
if (src_base != (seed == 0)) stop("SEED=0 exactly for the null versions (source base); got SEED=", seed, ", ", scenario)
plan <- if (src_base) NULL else readRDS(plan_file(seed))
in_B <- s %in% plan$group_B
if (sc_row$f > 0 && !in_B && sc_row$groups == "B") stop("Guard: group A sample ", s, " at ", scenario, " (f > 0) must reuse its f0 result")
if (variant == "oracle_informed" && !(seed == 1 && sc_row$family == "primary" && (scenario == "f0" || sc_row$c %in% 6)))
  stop("Guard: the oracle demonstration is seed 1, f0 and c = 6 only")
out_rds <- file.path(Sys.getenv("OUT_DIR", "data/intermediate/04b_fastcar"), variant, sprintf("seed%d", seed), scenario, sprintf("sample%d.rds", s))
out_csv <- file.path(Sys.getenv("RES_DIR", "results/04b_fastcar"), variant, sprintf("seed%d", seed), scenario, sprintf("sample%d.csv", s))
tm <- function(t) round(as.numeric(difftime(Sys.time(), t, units = "secs")), 1)
t_all <- Sys.time()

sh <- readRDS(shared_file())
x <- load_sim_sample(if (src_base) NA else seed, scenario, s)   # stops on a missing input
meta_k <- x$scenario_meta$k
genes <- make.unique(sh$genes$symbol)
cells <- x$cells; dimnames(cells) <- list(genes, x$cell_meta$barcode)
cell_meta <- x$cell_meta
noncell <- x$noncell; dimnames(noncell) <- list(genes, paste0("nc", seq_len(ncol(noncell))))
full <- cbind(cells, noncell)
rm(x, noncell); invisible(gc())
n_full <- colSums(full); n_cells <- colSums(cells)
bw <- readRDS(base_file(s))$window
k <- if (sc_row$f == 0) 0 else if (sc_row$family == "primary") plan$k$k[plan$k$scenario == scenario & plan$k$sample == s] else meta_k
if (length(k) != 1 || is.na(k)) stop("No k for ", scenario, ", sample ", s)
win <- c(lo = bw$lo + round(k * bw$lo), hi = bw$hi + round(k * bw$hi))

row <- data.frame(seed = seed, scenario = scenario, sample = s, group = if (src_base) NA_character_ else if (in_B) "B" else "A", variant = variant,
                  cc = CC, cutoff = NA_real_, fallback = NA, range_lo = NA_real_, bc_in_range = NA, umis_in_range = NA,
                  cells_in_range = NA, genes_corrected = NA, counts_removed = NA, outcome = NA_character_, ok = FALSE,
                  error = "", describe_s = NA, determine_s = NA, remove_s = NA, total_s = NA,
                  fastcar_version = as.character(packageVersion("FastCAR")), stringsAsFactors = FALSE)
finish <- function(row, pb = NULL, profile = NULL) {
  row$total_s <- tm(t_all)
  save_atomic(list(seed = seed, scenario = scenario, sample = s, group = row$group, variant = variant,
                   settings = c(set, grid = list(GRID), commit = "42b2d34"), ok = row$ok, outcome = row$outcome,
                   pb = pb, profile = profile), out_rds)
  save_atomic(row, out_csv, write.csv, row.names = FALSE)   # written last: marks the unit done
  cat(sprintf("Seed %d, %s, sample %d, %s: %s (cutoff %s, genes %s, %s s)\nDone.\n", seed, scenario, s, variant,
              row$outcome, row$cutoff, row$genes_corrected, row$total_s))
  quit(save = "no")
}

lo <- 1
if (variant %in% c("primary", "secondary")) {
  m <- full; cut <- set$cut
} else if (variant == "recommended") {
  m <- full
  t0 <- Sys.time()
  prof <- tryCatch(describe.ambient.RNA.sequence(m, GRID[["start"]], GRID[["stop"]], GRID[["by"]], CC), error = function(e) e)
  row$describe_s <- tm(t0)
  if (inherits(prof, "error")) { row$outcome <- "recommendation unavailable"; row$error <- conditionMessage(prof); finish(row) }
  save_atomic(prof, sub("\\.csv$", "_profile.csv", out_csv), write.csv)
  cut <- tryCatch(recommend.empty.cutoff(prof), error = function(e) e)
  if (inherits(cut, "error")) { row$outcome <- "recommendation unavailable"; row$error <- conditionMessage(cut); finish(row) }
  if (!length(cut) || is.na(cut)) { row$outcome <- "recommendation unavailable"; finish(row) }
  row$fallback <- anyNA(prof[, 3]) || all(prof[, 3] == 0)
} else {
  lo <- win[["lo"]]; cut <- win[["hi"]] + 1
  m <- full[, n_full >= lo]
}
rm(full); invisible(gc())
row$cutoff <- cut; row$range_lo <- lo
inr <- n_full > 0 & n_full >= lo & n_full < cut
row$bc_in_range <- sum(inr); row$umis_in_range <- sum(n_full[inr])
row$cells_in_range <- sum(n_cells >= lo & n_cells < cut)
if (row$bc_in_range < SIM$soup_fail_bc || row$umis_in_range < SIM$soup_fail_umis) { row$outcome <- "range too small"; finish(row) }

t1 <- Sys.time()
amb <- determine.background.to.remove(m, cut, CC)       # errors are not caught (stop)
row$determine_s <- tm(t1)
rm(m); invisible(gc())
row$genes_corrected <- sum(amb > 0)
t2 <- Sys.time()
corr <- remove.background(cells, amb)                  # errors are not caught (stop)
row$remove_s <- tm(t2)
if (!identical(dim(corr), dim(cells)) || !identical(dimnames(corr), dimnames(cells))) stop("FastCAR output does not match the input cells")
row$counts_removed <- sum(cells) - sum(corr)
row$ok <- TRUE
row$outcome <- if (row$genes_corrected == 0) "completed, 0 genes corrected" else "completed"
finish(row, pb = pb_sample(corr, cell_meta), profile = amb[amb > 0])
