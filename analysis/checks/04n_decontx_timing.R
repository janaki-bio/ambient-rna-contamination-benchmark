# 04n_decontx_timing.R
# Phase 4, Step 4.3: time DecontX (celda 1.28.0, image ambient-r:0.3) on
# one simulated sample before it enters the grid (design section 10).
# Settings proposed for the benchmark: decontX(x = all colData cells,
# z = atlas cell types (NA -> "unlabelled"; doublets and stripped nuclei
# their own clusters, as for SoupX), background = all stored non-cell
# droplets (UMIs > 0; celda's "raw minus cells": DecontX takes the
# background profile as their row sums, no UMI range), seed =
# rng_seed(seed, 62, sample), other arguments default (maxIter 500)).
# SEED, SCENARIO, SAMPLE; one sample per process.
# Output: results/checks/04n_decontx_timing/seed<k>_<scenario>_sample<N>.csv
#
#   docker run --rm --name ambient-chk --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp -e SEED=1 -e SCENARIO=f0 -e SAMPLE=37 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/checks/04n_decontx_timing.R

source("analysis/sim_helpers.R")
check_root()
suppressPackageStartupMessages(library(Matrix))
seed <- as.integer(Sys.getenv("SEED"))
scenario <- Sys.getenv("SCENARIO")
s <- as.integer(Sys.getenv("SAMPLE"))
out_dir <- "results/checks/04n_decontx_timing"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
genes <- readRDS(shared_file())$genes
t0 <- Sys.time()
d <- load_sim_sample(seed, scenario, s)
rownames(d$cells) <- rownames(d$noncell) <- genes$ensembl
t_load <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
z <- ifelse(is.na(d$cell_meta$celltype), "unlabelled", d$cell_meta$celltype)
t1 <- Sys.time()
res <- celda::decontX(d$cells, z = z, background = d$noncell, seed = rng_seed(seed, 62, s), verbose = FALSE)
t_dx <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
cont <- res$contamination
dc <- res$decontXcounts
out <- data.frame(seed = seed, scenario = scenario, sample = s, cells = ncol(d$cells),
                  cell_nnz = length(d$cells@x), noncell = ncol(d$noncell), noncell_nnz = length(d$noncell@x),
                  load_s = round(t_load), decontx_s = round(t_dx),
                  contamination_mean = round(mean(cont), 4), contamination_median = round(median(cont), 4),
                  contamination_mean_clean = round(mean(cont[d$cell_meta$clean]), 4),
                  frac_counts_removed = round(1 - sum(dc) / sum(d$cells), 4),
                  values_above_input = sum((dc - d$cells)@x > 1e-8),
                  noninteger_values = sum(dc@x != round(dc@x)))
write.csv(out, file.path(out_dir, sprintf("seed%d_%s_sample%d.csv", seed, scenario, s)), row.names = FALSE)
print(out, row.names = FALSE)
cat("Done.\n")
