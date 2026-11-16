# 04u_fastcar_feasibility.R
# Phase 4b, Step 4b.1 feasibility check for A (FastCAR; docs/phase4b_design.md,
# DRAFT). NEEDS IMAGE ambient-r:0.4 (FastCAR, RUG commit 42b2d34). ONE
# VARIANT OF ONE SAMPLE PER R PROCESS (2026-10-11; run with
# scripts/run_steps.sh, IMAGE=ambient-r:0.4, for the memory log).
#
# SEED (default 1), SCENARIO (f0, c6_f0.10, ...), SAMPLE=<N>,
# VARIANT = fixed | recommended | oracle_informed, CC = contamination-chance
# cutoff (required), CUTOFF = empty-droplet cutoff (fixed only).
# Design A (decided 2026-10-11): primary = fixed 150 / 0.005; secondary =
# fixed 100 / 0.05; recommended at 0.005; oracle-informed at 0.005. The
# 0.05 runs of recommended / oracle-informed are the earlier 04u settings.
#
# FastCAR is applied as its README describes, per sample, on the "full
# matrix" = all colData cells + all non-cell barcodes with > 0 UMIs (the
# raw-matrix equivalent):
#   fixed:       determine.background.to.remove(full, CUTOFF, CC);
#   recommended: describe.ambient.RNA.sequence(full, 10, 500, 10, CC)
#                (README grid); cutoff = recommend.empty.cutoff(profile);
#   oracle-informed: the empty-droplet peak window as in the SoupX
#                peak-window set (f0 / group A native [lo, hi]; group B at
#                f > 0 [lo + round(k lo), hi + round(k hi)], true k_j, a
#                best case); FastCAR gets full[, total >= lo] and cutoff
#                hi + 1.
# then remove.background(cells, profile). FastCAR's inputs are never
# modified: a restricted input loses table(...)[2]'s FALSE level and
# changes the output (docs/decision_log.md, 2026-10-10/11). Only the wrapper's own
# copies are freed (the loaded sample and non-cell matrix once `full` is
# built; `full` once the oracle input is taken).
# Outcome labels (design A, decided 2026-10-11, following FastCAR's code):
#   "recommendation unavailable" only if describe / recommend errors or
#     returns NA (a failure); a returned cutoff is a recommendation, and
#     the fallback (profile column 3 all 0 or containing NA, where
#     recommend.empty.cutoff() returns its first row / first NA row) is
#     flagged (fallback = TRUE);
#   "range too small": < 10,000 barcodes or < 100,000 UMIs among
#     0 < total < cutoff (the Phase 4 rule; a failure);
#   "completed, 0 genes corrected": determine returns no gene (sample
#     passes uncorrected, flagged; not a failure);
#   "correction completed"; called cells below the cutoff are counted
#     (reported, not a failure).
# Memory marks (R heap now / max since the previous mark) go to stderr.
# SAVE_DIR / SAVE_TAG (optional): also save the profile and corrected matrix.
# Outputs: results/checks/04u_fastcar_feasibility/v2/seed<k>_<scenario>_sample<N>_<tag>.csv
# (tag = variant + cutoff / CC) and, for recommended, _profile.csv.
# (The combined three-variant CSVs of the earlier runs stay in the parent
# folder.)

source("analysis/sim_helpers.R")
check_root()
suppressPackageStartupMessages({ library(Matrix); library(FastCAR) })
seed <- as.integer(Sys.getenv("SEED", "1"))
scenario <- Sys.getenv("SCENARIO", "f0")
s <- as.integer(Sys.getenv("SAMPLE"))
variant <- Sys.getenv("VARIANT")
CC <- as.numeric(Sys.getenv("CC"))
FIXED_CUT <- as.numeric(Sys.getenv("CUTOFF", NA))
if (is.na(s) || !(s %in% SIM$samples)) stop("Set SAMPLE.")
if (!(variant %in% c("fixed", "recommended", "oracle_informed"))) stop("VARIANT must be fixed, recommended or oracle_informed")
if (is.na(CC)) stop("Set CC.")
if (variant == "fixed" && is.na(FIXED_CUT)) stop("Set CUTOFF for VARIANT=fixed.")
GRID <- c(start = 10, stop = 500, by = 10)    # describe() grid (README)
tag <- if (variant == "fixed") sprintf("fixed%g_cc%g", FIXED_CUT, CC) else sprintf("%s_cc%g", variant, CC)
od <- "results/checks/04u_fastcar_feasibility/v2"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
sh <- readRDS(shared_file())
plan <- readRDS(plan_file(seed))
tm <- function(t) round(as.numeric(difftime(Sys.time(), t, units = "secs")), 1)
mark <- function(label) {
  g <- gc()
  message(sprintf("[%s] %-34s used %5.2f GiB | max since last mark %5.2f GiB", format(Sys.time(), "%H:%M:%S"),
                  label, sum(g[, 2]) / 1024, sum(g[, 6]) / 1024))
  invisible(gc(reset = TRUE))
}
mark("start")
t_all <- Sys.time()

x <- load_sim_sample(seed, scenario, s)
genes <- make.unique(sh$genes$symbol)
cells <- x$cells; dimnames(cells) <- list(genes, x$cell_meta$barcode)
noncell <- x$noncell; dimnames(noncell) <- list(genes, paste0("nc", seq_len(ncol(noncell))))
full <- cbind(cells, noncell)
rm(x, noncell); invisible(gc())
n_full <- colSums(full); n_cells <- colSums(cells)
bw <- readRDS(base_file(s))$window
in_B <- s %in% plan$group_B
k <- if (scenario != "f0" && in_B) plan$k$k[plan$k$scenario == scenario & plan$k$sample == s] else 0
win <- c(lo = bw$lo + round(k * bw$lo), hi = bw$hi + round(k * bw$hi))
mark("load + assembly (sample freed)")

row <- data.frame(seed = seed, scenario = scenario, sample = s, group = if (in_B) "B" else "A", variant = variant,
                  tag = tag, cc = CC, k = k, win_lo = win[["lo"]], win_hi = win[["hi"]], cutoff = NA_real_,
                  fallback = NA, range_lo = NA_real_, bc_in_range = NA, umis_in_range = NA, cells_in_range = NA,
                  genes_corrected = NA, counts_removed = NA, outcome = NA_character_, error = "",
                  describe_s = NA, determine_s = NA, remove_s = NA, total_s = NA, stringsAsFactors = FALSE)
finish <- function(row) {
  row$total_s <- tm(t_all)
  row$fastcar_version <- as.character(packageVersion("FastCAR"))
  save_atomic(row, file.path(od, sprintf("seed%d_%s_sample%d_%s.csv", seed, scenario, s, tag)), write.csv, row.names = FALSE)
  print(row, row.names = FALSE)
  cat("Done.\n")
  quit(save = "no")
}

lo <- 1
if (variant == "fixed") {
  m <- full; cut <- FIXED_CUT
} else if (variant == "recommended") {
  m <- full
  t0 <- Sys.time()
  prof <- tryCatch(describe.ambient.RNA.sequence(m, GRID[["start"]], GRID[["stop"]], GRID[["by"]], CC), error = function(e) e)
  row$describe_s <- tm(t0)
  mark("recommended: describe")
  if (inherits(prof, "error")) { row$outcome <- "recommendation unavailable"; row$error <- conditionMessage(prof); finish(row) }
  save_atomic(prof, file.path(od, sprintf("seed%d_%s_sample%d_%s_profile.csv", seed, scenario, s, tag)), write.csv)
  cut <- tryCatch(recommend.empty.cutoff(prof), error = function(e) e)
  if (inherits(cut, "error")) { row$outcome <- "recommendation unavailable"; row$error <- conditionMessage(cut); finish(row) }
  if (!length(cut) || is.na(cut)) { row$outcome <- "recommendation unavailable"; finish(row) }
  row$fallback <- anyNA(prof[, 3]) || all(prof[, 3] == 0)
} else {
  lo <- win[["lo"]]; cut <- win[["hi"]] + 1
  m <- full[, n_full >= lo]                    # as in the first version
  rm(full); invisible(gc())
  mark("oracle: subset >= lo (full freed)")
}
row$cutoff <- cut; row$range_lo <- lo
inr <- n_full > 0 & n_full >= lo & n_full < cut
row$bc_in_range <- sum(inr); row$umis_in_range <- sum(n_full[inr])
row$cells_in_range <- sum(n_cells >= lo & n_cells < cut)
if (row$bc_in_range < SIM$soup_fail_bc || row$umis_in_range < SIM$soup_fail_umis) { row$outcome <- "range too small"; finish(row) }
t1 <- Sys.time()
amb <- tryCatch(determine.background.to.remove(m, cut, CC), error = function(e) e)
row$determine_s <- tm(t1)
mark("determine")
if (inherits(amb, "error")) { row$outcome <- "failed (determine)"; row$error <- conditionMessage(amb); finish(row) }
rm(m); if (exists("full")) rm(full); invisible(gc())   # only `cells` is needed from here
row$genes_corrected <- sum(amb > 0)
t2 <- Sys.time()
corr <- tryCatch(remove.background(cells, amb), error = function(e) e)
row$remove_s <- tm(t2)
mark("remove")
if (inherits(corr, "error")) { row$outcome <- "failed (remove)"; row$error <- conditionMessage(corr); finish(row) }
row$counts_removed <- sum(cells) - sum(corr)
if (nzchar(Sys.getenv("SAVE_DIR"))) save_atomic(list(amb = amb, corr = corr), file.path(Sys.getenv("SAVE_DIR"), sprintf("%s_%s_sample%d_%s.rds", Sys.getenv("SAVE_TAG"), scenario, s, tag)))
row$outcome <- if (row$genes_corrected == 0) "completed, 0 genes corrected" else "correction completed"
finish(row)
