# 04v_fastcar_no_recommendation.R
# Phase 4b, Step 4b.1 (docs/phase4b_design.md, DRAFT): the f0 samples where
# FastCAR's primary variant gave "recommendation unavailable" in check 04u
# (seed 1: samples 28 and 35; describe() found no gene above the 0.05
# contamination-chance threshold at any grid cutoff). For every grid cutoff
# (10, 20, ..., 500) runs determine.background.to.remove() and reports the
# number of genes it would correct (> 0 in the returned profile), with
# nEmpty and the count of genes whose occurrence share is exactly at / above
# the threshold, to show whether FastCAR has anything to remove.
# NEEDS IMAGE ambient-r:0.4. One sample per R process. FastCAR gets the
# full matrix (cells + non-cell barcodes), as in 04u.
# SEED (default 1), SAMPLE=<N>, SCENARIO (default f0).
# Output: results/checks/04v_fastcar_no_recommendation/seed<k>_<scenario>_sample<N>.csv
#
#   IMAGE=ambient-r:0.4 bash scripts/run_steps.sh <steps> <logdir>

source("analysis/sim_helpers.R")
check_root()
suppressPackageStartupMessages({ library(Matrix); library(FastCAR) })
seed <- as.integer(Sys.getenv("SEED", "1"))
scenario <- Sys.getenv("SCENARIO", "f0")
s <- as.integer(Sys.getenv("SAMPLE"))
if (is.na(s) || !(s %in% SIM$samples)) stop("Set SAMPLE.")
CC <- 0.05
GRID <- seq(10, 500, 10)
od <- "results/checks/04v_fastcar_no_recommendation"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
sh <- readRDS(shared_file())
x <- load_sim_sample(seed, scenario, s)
genes <- make.unique(sh$genes$symbol)
cells <- x$cells; dimnames(cells) <- list(genes, x$cell_meta$barcode)
noncell <- x$noncell; dimnames(noncell) <- list(genes, paste0("nc", seq_len(ncol(noncell))))
rm(x)
m <- cbind(cells, noncell)                # the full matrix, as FastCAR expects (a restricted
rm(noncell, cells); invisible(gc())       # input loses table()[2]'s FALSE level; docs/decision_log.md, 2026-10-10/11)
n <- colSums(m)
rows <- lapply(GRID, function(cut) {
  amb <- determine.background.to.remove(m, cut, CC)
  sel <- n < cut
  occ_share <- Matrix::rowSums(m[, sel, drop = FALSE] != 0) / sum(sel & n > 0)
  data.frame(seed = seed, scenario = scenario, sample = s, cutoff = cut, n_empty = sum(sel & n > 0),
             genes_corrected = sum(amb > 0), genes_occ_ge_cc = sum(occ_share >= CC),
             max_occ_share = max(occ_share), max_background = max(amb))
})
res <- do.call(rbind, rows)
write.csv(res, file.path(od, sprintf("seed%d_%s_sample%d.csv", seed, scenario, s)), row.names = FALSE)
print(res[res$cutoff %in% c(10, 50, 100, 200, 300, 400, 500) | res$genes_corrected > 0, ], row.names = FALSE)
cat(sprintf("Sample %d: genes corrected > 0 at %d of %d grid cutoffs; max over grid %d.\nDone.\n",
            s, sum(res$genes_corrected > 0), nrow(res), max(res$genes_corrected)))
