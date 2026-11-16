# 05c_unit_depth.R
# Phase 5 step 3a (docs/phase5_design.md; docs/decision_log.md, 2026-10-24): cell
# library sizes per signal unit, for S4's implied rho (peak_t / median cell
# library, the 04e definition). Development data only (seeds 1-5); reads
# the cells of each unit (load_sim_sample), nothing else.
#
# SEED=<k>: every unit of results/05_dev/signals/seed<k>/ (one process per
# seed; units loaded one at a time).
# Output: results/05_dev/depth/seed<k>.csv (seed, scenario, sample, n_cells,
#   lib_total, lib_median, lib_mean).
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp -e SEED=1 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/05c_unit_depth.R

source("analysis/sim_helpers.R")
check_root()
suppressPackageStartupMessages(library(Matrix))
seed <- as.integer(Sys.getenv("SEED"))
if (is.na(seed) || !(seed %in% 1:5)) stop("Set SEED to a development seed (1-5)")
f <- list.files(file.path("results/05_dev/signals", sprintf("seed%d", seed)), pattern = "^sample[0-9]+\\.csv$",
                recursive = TRUE, full.names = TRUE)
if (!length(f)) stop("No signal units for seed ", seed)
units <- do.call(rbind, lapply(f, function(x) read.csv(x, stringsAsFactors = FALSE)[c("seed", "scenario", "sample")]))
units <- units[order(units$scenario, units$sample), ]
rows <- vector("list", nrow(units))
for (i in seq_len(nrow(units))) {
  d <- load_sim_sample(seed, units$scenario[i], units$sample[i])
  lib <- Matrix::colSums(d$cells)
  rows[[i]] <- data.frame(units[i, ], n_cells = length(lib), lib_total = sum(lib), lib_median = stats::median(lib),
                          lib_mean = mean(lib))
  rm(d, lib); invisible(gc())
}
out <- do.call(rbind, rows)
save_atomic(out, file.path("results/05_dev/depth", sprintf("seed%d.csv", seed)), write.csv, row.names = FALSE)
cat(sprintf("Seed %d: %d units; median library %.0f-%.0f\nDone.\n", seed, nrow(out), min(out$lib_median), max(out$lib_median)))
