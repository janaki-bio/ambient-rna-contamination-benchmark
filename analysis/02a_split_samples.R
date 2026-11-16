# 02a_split_samples.R
# Phase 3, step 1 of 2: split the Tal1 chimera filtered cells by sample so
# that the SoupX run (02_soupx_comparison.R) never loads the full dataset.
# Loading all four samples peaks at ~9.3 GiB, too close to the 10 GiB
# container cap to also hold raw droplets (see docs/decision_log.md, 2026-09-27).
#
# Run from the project root:
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/02a_split_samples.R
#
# Writes data/intermediate/03_soupx/sample<N>_filtered.rds (git-ignored):
# a list with toc (filtered counts, genes named as in Phase 2, columns named
# by barcode) and meta (sample, tomato, celltype.mapped).

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}

cache_dir <- Sys.getenv("EXPERIMENT_HUB_CACHE")
if (!nzchar(cache_dir)) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache ",
       "(see the docker run command at the top of this script).")
}

int_dir <- file.path("data", "intermediate", "03_soupx")
dir.create(int_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(MouseGastrulationData)
  library(scuttle)
})

# Same per-cell data and gene naming as Phase 2. The existing cell type
# labels (celltype.mapped) are used as SoupX clusters.
sce.tal1 <- Tal1ChimeraData()
rownames(sce.tal1) <- uniquifyFeatureNames(
  rowData(sce.tal1)$ENSEMBL,
  rowData(sce.tal1)$SYMBOL
)

samples <- sort(unique(sce.tal1$sample))
for (s in samples) {
  cells <- which(sce.tal1$sample == s)
  meta <- colData(sce.tal1)[cells, c("sample", "tomato", "celltype.mapped")]
  toc <- counts(sce.tal1)[, cells]
  colnames(toc) <- sce.tal1$barcode[cells]
  rownames(meta) <- colnames(toc)
  saveRDS(list(toc = toc, meta = meta),
          file.path(int_dir, sprintf("sample%d_filtered.rds", s)))
  cat(sprintf("Sample %d: %d cells written\n", s, length(cells)))
}
