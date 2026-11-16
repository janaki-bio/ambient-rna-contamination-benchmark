# 03b_soupx_hb_rho_check.R
# Phase 3 check: what drives the hemoglobin-guided SoupX contamination
# fraction (rho) per sample. For each sample: tomato status, unrounded rho
# (auto and hemoglobin-guided, from 02_soupx_comparison.R), the hemoglobin
# counts SoupX sees in the soup and in the cells it uses, and a
# recomputation of rho from those counts.
#
# calculateContaminationFraction() fits glm(counts ~ 1, poisson, offset =
# log(nUMIs * soupFrac)) over the cells marked usable; the MLE of that model
# is rho = sum(Hb counts in used cells) / sum(nUMIs * soupFrac), which this
# script recomputes directly.
#
# Needs data/intermediate/03_soupx/sample<N>_filtered.rds and
# results/03_soupx/contamination_fraction.csv. Run from the project root:
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/checks/03b_soupx_hb_rho_check.R
#
# Output: results/checks/03b_soupx_hb_rho_check.txt and
# results/checks/03b_soupx_hb_rho_per_sample.csv

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
if (!nzchar(Sys.getenv("EXPERIMENT_HUB_CACHE"))) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache ",
       "(see the docker run command at the top of this script).")
}
int_dir <- file.path("data", "intermediate", "03_soupx")
contam_file <- file.path("results", "03_soupx", "contamination_fraction.csv")
if (!file.exists(contam_file)) {
  stop("Run analysis/02_soupx_comparison.R first.")
}

out_dir <- file.path("results", "checks")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
con <- file(file.path(out_dir, "03b_soupx_hb_rho_check.txt"), open = "wt")
sink(con, split = TRUE)
cat("Hemoglobin-guided rho check:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")

suppressPackageStartupMessages({
  library(MouseGastrulationData)
  library(scuttle)
  library(SoupX)
  library(Matrix)
})
source(file.path("analysis", "soupx_helpers.R"))
options(digits = 10, width = 200)

contam <- read.csv(contam_file)
cat("## Unrounded rho from 02_soupx_comparison.R\n")
print(contam[, c("sample", "tomato", "n_cells", "method", "rho", "hb_cells_used")],
      row.names = FALSE)

per_sample <- list()
per_gene <- list()
for (s in 1:4) {
  f <- readRDS(file.path(int_dir, sprintf("sample%d_filtered.rds", s)))
  toc <- f$toc
  meta <- f$meta
  rm(f)
  hb.genes <- grep("^Hb[ab]-", rownames(toc), value = TRUE)

  raw <- Tal1ChimeraData(type = "raw", samples = s)[[1]]
  raw_names <- uniquifyFeatureNames(rowData(raw)$ENSEMBL, rowData(raw)$SYMBOL)
  stopifnot(identical(raw_names, rownames(toc)))
  tod <- counts(raw)
  rownames(tod) <- raw_names
  rm(raw, raw_names)
  tod <- tod[, Matrix::colSums(tod) > 0]
  soup <- soup_profile(tod)
  rm(tod)
  invisible(gc())

  sc <- soupx_channel(toc, soup)
  clusters <- setNames(as.character(meta$celltype.mapped), colnames(toc))
  sc <- setClusters(sc, clusters)

  # Same calls as 02_soupx_comparison.R.
  use <- estimateNonExpressingCells(sc, nonExpressedGeneList = list(HB = hb.genes),
                                    clusters = clusters)
  sc.hb <- calculateContaminationFraction(sc, list(HB = hb.genes),
                                          useToEst = use, verbose = FALSE)
  used <- rownames(use)[use[, "HB"]]

  soup_frac <- sum(sc$soupProfile[hb.genes, "est"])
  hb_cells <- Matrix::colSums(toc[hb.genes, , drop = FALSE])
  obs_used <- sum(hb_cells[used])
  exp_used <- sum(sc$metaData[used, "nUMIs"] * soup_frac)
  excluded <- sort(unique(clusters[!use[, "HB"]]))

  per_sample[[s]] <- data.frame(
    sample = s, tomato = unique(meta$tomato), n_cells = ncol(toc),
    soup_umis = sum(soup$profile$counts),
    soup_hb_umis = sum(soup$profile[hb.genes, "counts"]),
    soup_hb_frac = soup_frac,
    cells_hb_umis_all = sum(hb_cells),
    cells_umis_all = sum(sc$metaData$nUMIs),
    cells_hb_frac_all = sum(hb_cells) / sum(sc$metaData$nUMIs),
    n_cells_used = length(used),
    used_hb_umis = obs_used,
    used_umis = sum(sc$metaData[used, "nUMIs"]),
    used_expected_hb_at_rho1 = exp_used,
    rho_recomputed = obs_used / exp_used,
    rho_soupx = unique(sc.hb$metaData$rho),
    rho_low = unique(sc.hb$metaData$rhoLow),
    rho_high = unique(sc.hb$metaData$rhoHigh),
    clusters_excluded = paste(excluded, collapse = "; "))
  per_gene[[s]] <- data.frame(sample = s, gene = hb.genes,
    soup_counts = soup$profile[hb.genes, "counts"],
    cells_all = Matrix::rowSums(toc[hb.genes, , drop = FALSE]),
    cells_used = Matrix::rowSums(toc[hb.genes, used, drop = FALSE]))

  # Hemoglobin in cells by cell type (top 8 by Hb UMIs).
  by_type <- tapply(hb_cells, clusters, sum)
  n_type <- table(clusters)[names(by_type)]
  cat(sprintf("\n## Sample %d (tomato = %s): Hb UMIs in cells by cell type (top 8)\n",
              s, unique(meta$tomato)))
  top <- head(sort(by_type, decreasing = TRUE), 8)
  print(data.frame(cell_type = names(top), n_cells = as.integer(n_type[names(top)]),
                   hb_umis = as.numeric(top),
                   used = names(top) %in% clusters[used]), row.names = FALSE)

  rm(sc, sc.hb, toc, meta, soup, use, hb_cells)
  invisible(gc())
}
per_sample <- do.call(rbind, per_sample)
per_gene <- do.call(rbind, per_gene)

cat("\n## Per sample: hemoglobin in soup and cells, and rho\n")
print(t(per_sample))
cat("\n## Per gene: Hb UMIs in soup, all cells, used cells\n")
print(per_gene, row.names = FALSE)
cat("\n## rho recomputed (sum obs / sum expected) vs SoupX glm\n")
print(data.frame(sample = per_sample$sample,
                 max_rel_diff = abs(per_sample$rho_recomputed - per_sample$rho_soupx) /
                   per_sample$rho_soupx))
cat("\n## rho from SoupX glm vs saved in contamination_fraction.csv\n")
saved <- contam[contam$method == "soupx_hb", ]
print(data.frame(sample = saved$sample, saved = saved$rho,
                 here = per_sample$rho_soupx[match(saved$sample, per_sample$sample)],
                 rel_diff = abs(saved$rho - per_sample$rho_soupx[match(saved$sample, per_sample$sample)]) /
                   saved$rho))

write.csv(per_sample, file.path(out_dir, "03b_soupx_hb_rho_per_sample.csv"), row.names = FALSE)

cat("\n")
print(sessionInfo())
sink()
close(con)
