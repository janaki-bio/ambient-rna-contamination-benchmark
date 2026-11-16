# 02_soupx_comparison.R
# Phase 3: compare SoupX count correction with the OSCA approaches from
# Phase 2 on the Tal1 chimera data. The DE setup is identical to Phase 2
# (neural crest, pseudo-bulk edgeR via pseudoBulkDGE with edgeR's default
# QL method, legacy = FALSE), so only the ambient handling changes.
#
# Needs Phase 2 outputs in results/02_osca/ and the per-sample filtered cells
# from analysis/02a_split_samples.R (run that first; this script never loads
# the full dataset). Run from the project root:
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/02_soupx_comparison.R
#
# Outputs go to results/03_soupx/; corrected matrices to
# data/intermediate/03_soupx/ (git-ignored).

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}

cache_dir <- Sys.getenv("EXPERIMENT_HUB_CACHE")
if (!nzchar(cache_dir)) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache ",
       "(see the docker run command at the top of this script).")
}

phase2_dir <- file.path("results", "02_osca")
phase2_files <- c(none = "de_before.csv",
                  osca_filter = "de_after_max_filter.csv",
                  osca_subtraction = "de_after_subtraction.csv")
missing <- !file.exists(file.path(phase2_dir, phase2_files))
if (any(missing)) {
  stop("Phase 2 results missing: ", paste(phase2_files[missing], collapse = ", "),
       ". Run analysis/01_osca_reproduction.R first.")
}

int_dir <- file.path("data", "intermediate", "03_soupx")
split_files <- list.files(int_dir, pattern = "^sample[0-9]+_filtered\\.rds$")
samples <- sort(as.integer(sub("^sample([0-9]+)_filtered\\.rds$", "\\1", split_files)))
if (!identical(samples, 1:4)) {
  stop("Expected sample1-4_filtered.rds in ", int_dir,
       ". Run analysis/02a_split_samples.R first.")
}

seed <- 20260927
set.seed(seed)

out_dir <- file.path("results", "03_soupx")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

con <- file(file.path(out_dir, "summary.txt"), open = "wt")
sink(con, split = TRUE)
cat("Phase 3 SoupX comparison:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")

suppressPackageStartupMessages({
  library(MouseGastrulationData)
  library(scuttle)
  library(scran)
  library(edgeR)
  library(SoupX)
  library(Matrix)
})
source(file.path("analysis", "soupx_helpers.R"))
cat("SoupX", as.character(packageVersion("SoupX")),
    "| edgeR", as.character(packageVersion("edgeR")), "\n\n")

# ---- Filtered cells ----------------------------------------------------------
# Per-sample filtered counts and labels from 02a_split_samples.R (same cells
# and gene naming as Phase 2; celltype.mapped is used as SoupX clusters).
gene_names <- rownames(readRDS(file.path(int_dir, "sample1_filtered.rds"))$toc)
hb.genes <- grep("^Hb[ab]-", gene_names, value = TRUE)
cat("Hemoglobin genes:", paste(hb.genes, collapse = ", "), "\n\n")

# ---- SoupX, one sample at a time --------------------------------------------
# For each sample: compute the soup profile from the raw droplets (droplets
# with 0 < UMIs < 100, SoupX's default and the same cutoff as Phase 2) in one
# pass, free the raw matrix, and build the SoupChannel from the filtered cells
# with that profile (soupx_helpers.R; the stock route needs > 10 GiB per
# sample). Everything after that is SoupX-default: estimate the contamination
# fraction two ways and correct the counts. Corrected matrices are saved to
# disk; only small per-label pseudo-bulk sums are kept in memory.
#
# Rounding: adjustCounts(roundToInt = TRUE), SoupX's stochastic rounding
# (each value is rounded up with probability equal to its fractional part),
# with a fixed seed per sample and method.
contam <- list()
count_check <- list()
summed <- list(soupx_auto = list(), soupx_hb = list())

# Sum corrected counts per sample and label, keeping sample metadata.
pseudo_bulk <- function(mat, meta) {
  x <- SingleCellExperiment(list(counts = mat), colData = meta)
  aggregateAcrossCells(x, ids = DataFrame(sample = meta$sample,
                                          label = meta$celltype.mapped))
}

# Count check: how many corrected values are above the raw value.
check_counts <- function(corrected, raw, s, method) {
  stopifnot(identical(dim(corrected), dim(raw)),
            identical(rownames(corrected), rownames(raw)),
            identical(colnames(corrected), colnames(raw)))
  d <- corrected - raw
  data.frame(sample = s, method = method,
             n_values_above_raw = sum(d@x > 0),
             n_nonzero_raw = length(raw@x),
             raw_total = sum(raw), corrected_total = sum(corrected),
             frac_counts_removed = 1 - sum(corrected) / sum(raw),
             n_noninteger = sum(corrected@x != round(corrected@x)))
}

for (s in samples) {
  cat("## Sample", s, "\n")
  filtered <- readRDS(file.path(int_dir, sprintf("sample%d_filtered.rds", s)))
  toc <- filtered$toc
  meta <- filtered$meta
  rm(filtered)

  raw <- Tal1ChimeraData(type = "raw", samples = s)[[1]]
  raw_names <- uniquifyFeatureNames(rowData(raw)$ENSEMBL, rowData(raw)$SYMBOL)
  stopifnot(identical(raw_names, rownames(toc)),
            all(colnames(toc) %in% colnames(raw)))
  tod <- counts(raw)
  rownames(tod) <- raw_names
  rm(raw, raw_names)

  # Drop zero-count droplets only; they add nothing to the soup profile.
  # Low-count droplets are kept: SoupX estimates the ambient profile from them.
  n_umi <- Matrix::colSums(tod)
  cat(sprintf("Raw droplets: %d, zero-count dropped: %d, kept: %d\n",
              length(n_umi), sum(n_umi == 0), sum(n_umi > 0)))
  tod <- tod[, n_umi > 0]
  rm(n_umi)
  stopifnot(all(colnames(toc) %in% colnames(tod)))

  soup <- soup_profile(tod)
  cat(sprintf("Soup droplets (0 < UMIs < 100): %d, soup UMIs: %.0f\n",
              sum(soup$nDropUMIs > 0 & soup$nDropUMIs < 100), sum(soup$profile$counts)))
  rm(tod)
  invisible(gc())
  sc <- soupx_channel(toc, soup)
  rm(soup)
  clusters <- setNames(as.character(meta$celltype.mapped), colnames(toc))
  sc <- setClusters(sc, clusters)

  # a) Automatic estimate from marker genes of the clusters. This run is
  # finished (saved, checked, pseudo-bulked) and freed before the hemoglobin
  # run starts, so only one corrected matrix is in memory at a time.
  cat(format(Sys.time(), "%H:%M:%S"), "soupx_auto start\n")
  sc.auto <- autoEstCont(sc, doPlot = FALSE, verbose = FALSE)
  rho.auto <- unique(sc.auto$metaData$rho)
  fit.auto <- sc.auto$fit[c("rhoEst", "rhoFWHM")]
  set.seed(seed + s)
  out.auto <- adjustCounts(sc.auto, roundToInt = TRUE, verbose = 0)
  rm(sc.auto)
  saveRDS(out.auto, file.path(int_dir, sprintf("sample%d_soupx_auto.rds", s)))
  check.auto <- check_counts(out.auto, toc, s, "soupx_auto")
  summed$soupx_auto[[length(summed$soupx_auto) + 1]] <- pseudo_bulk(out.auto, meta)
  rm(out.auto)
  invisible(gc())

  # b) Hemoglobin-guided estimate: hemoglobins are treated as genes that
  # non-blood cells should not express. SoupX excludes clusters (e.g.
  # erythroid) whose hemoglobin counts are too high to be soup alone.
  cat(format(Sys.time(), "%H:%M:%S"), "soupx_hb start\n")
  use <- estimateNonExpressingCells(sc, nonExpressedGeneList = list(HB = hb.genes),
                                    clusters = clusters)
  sc.hb <- calculateContaminationFraction(sc, list(HB = hb.genes),
                                          useToEst = use, verbose = FALSE)
  rho.hb <- unique(sc.hb$metaData$rho)
  set.seed(seed + 100 + s)
  out.hb <- adjustCounts(sc.hb, roundToInt = TRUE, verbose = 0)
  rm(sc.hb)
  saveRDS(out.hb, file.path(int_dir, sprintf("sample%d_soupx_hb.rds", s)))
  check.hb <- check_counts(out.hb, toc, s, "soupx_hb")
  summed$soupx_hb[[length(summed$soupx_hb) + 1]] <- pseudo_bulk(out.hb, meta)
  rm(out.hb)

  excluded <- sort(unique(clusters[!use[, "HB"]]))
  contam[[length(contam) + 1]] <- data.frame(
    sample = s, tomato = unique(meta$tomato), n_cells = ncol(toc),
    method = c("soupx_auto", "soupx_hb"),
    rho = c(rho.auto, rho.hb),
    auto_rhoEst = c(fit.auto$rhoEst, NA),
    auto_rhoFWHM_low = c(fit.auto$rhoFWHM[1], NA),
    auto_rhoFWHM_high = c(fit.auto$rhoFWHM[2], NA),
    hb_cells_used = c(NA, sum(use[, "HB"])),
    hb_clusters_excluded = c(NA, paste(excluded, collapse = "; ")))
  count_check[[length(count_check) + 1]] <- rbind(check.auto, check.hb)
  cat(sprintf("rho auto = %.4f, rho hemoglobin = %.4f (%d cells used)\n",
              rho.auto, rho.hb, sum(use[, "HB"])))
  cat(format(Sys.time(), "%H:%M:%S"), "sample", s, "done\n")

  # Free this sample before the next.
  rm(sc, toc, meta, use, clusters)
  invisible(gc())
}

contam <- do.call(rbind, contam)
count_check <- do.call(rbind, count_check)
write.csv(contam, file.path(out_dir, "contamination_fraction.csv"), row.names = FALSE)
write.csv(count_check, file.path(out_dir, "count_check.csv"), row.names = FALSE)
cat("\n## Contamination fraction per sample\n")
print(contam[, c("sample", "tomato", "method", "rho", "hb_cells_used")])
cat("\n## Count check (corrected values above raw)\n")
print(count_check)

# ---- Pseudo-bulk DE on SoupX-corrected counts -------------------------------
# Exactly Phase 2's model: neural crest pseudo-bulk samples, block on sample
# pair, test injected (tomato+) vs host.
run_de <- function(summed.list) {
  summed.all <- do.call(cbind, summed.list)
  summed.all$block <- summed.all$sample %% 2 == 0
  neural <- summed.all[, summed.all$label == "Neural crest"]
  neural <- neural[, order(neural$sample)]
  res <- pseudoBulkDGE(neural,
    label = neural$label,
    design = ~factor(block) + tomato,
    coef = "tomatoTRUE",
    condition = neural$tomato)
  tab <- res[[1]]
  tab[order(tab$PValue), ]
}
tabs_soupx <- lapply(summed, run_de)

write_de <- function(tab, file) {
  df <- data.frame(gene = rownames(tab), as.data.frame(tab), check.names = FALSE)
  write.csv(df, file.path(out_dir, file), row.names = FALSE)
}
write_de(tabs_soupx$soupx_auto, "de_soupx_auto.csv")
write_de(tabs_soupx$soupx_hb, "de_soupx_hb.csv")

# ---- Collect all five approaches --------------------------------------------
# The first three are read from Phase 2's saved results, not recomputed.
read_de <- function(file) {
  df <- read.csv(file.path(phase2_dir, file), check.names = FALSE)
  rownames(df) <- df$gene
  df
}
tabs <- c(lapply(phase2_files, read_de),
          lapply(tabs_soupx, function(t) {
            df <- data.frame(gene = rownames(t), as.data.frame(t), check.names = FALSE)
            rownames(df) <- df$gene
            df
          }))
approach_labels <- c(none = "None", osca_filter = "OSCA 10% filter",
                     osca_subtraction = "OSCA subtraction",
                     soupx_auto = "SoupX auto", soupx_hb = "SoupX hemoglobin")

sig_genes <- function(t) t$gene[!is.na(t$FDR) & t$FDR <= 0.05]

# ---- Up/down DE counts ------------------------------------------------------
de_counts <- do.call(rbind, lapply(names(tabs), function(a) {
  t <- tabs[[a]]
  sig <- !is.na(t$FDR) & t$FDR <= 0.05
  data.frame(approach = a, n_tested = sum(!is.na(t$PValue)),
             up = sum(sig & t$logFC > 0), down = sum(sig & t$logFC < 0))
}))
write.csv(de_counts, file.path(out_dir, "de_counts.csv"), row.names = FALSE)
cat("\n## DE genes per approach (FDR <= 0.05)\n")
print(de_counts)

# ---- Hemoglobin ranks -------------------------------------------------------
# Rank by p-value among tested genes (1 = most significant); NA means the
# gene was removed or not tested.
hb_ranks <- do.call(rbind, lapply(names(tabs), function(a) {
  t <- tabs[[a]][!is.na(tabs[[a]]$PValue), ]
  r <- setNames(rank(t$PValue, ties.method = "min"), t$gene)
  data.frame(approach = a, gene = hb.genes, rank = unname(r[hb.genes]),
             logFC = tabs[[a]][hb.genes, "logFC"],
             FDR = tabs[[a]][hb.genes, "FDR"],
             n_tested = nrow(t))
}))
write.csv(hb_ranks, file.path(out_dir, "hemoglobin_ranks.csv"), row.names = FALSE)
rank_mat <- matrix(hb_ranks$rank, nrow = length(hb.genes),
                   dimnames = list(hb.genes, names(tabs)))
cat("\n## Hemoglobin ranks (NA = removed or not tested)\n")
print(rank_mat)
cat("\n## Hemoglobins significant (FDR <= 0.05) per approach\n")
print(tapply(!is.na(hb_ranks$FDR) & hb_ranks$FDR <= 0.05, hb_ranks$approach, sum)[names(tabs)])

png(file.path(out_dir, "hemoglobin_ranks.png"), width = 2000, height = 1400, res = 200)
par(mar = c(6, 5, 3, 9), xpd = NA)
max_rank <- max(hb_ranks$n_tested)
top_y <- max_rank * 3
cols <- hcl.colors(length(hb.genes), "Dark 3")
x <- seq_along(tabs)
plot(NA, xlim = c(0.6, length(x) + 0.4), ylim = c(top_y, 1), log = "y",
     xaxt = "n", xlab = "", ylab = "Rank by p-value (log scale, 1 = top)",
     main = "Hemoglobin genes in neural crest DE, by ambient handling")
axis(1, at = x, labels = sub(" ", "\n", approach_labels[names(tabs)]),
     padj = 0.5, cex.axis = 0.8)
abline(h = 10, lty = 3, col = "grey50", xpd = FALSE)
text(0.6, 10, "top 10", pos = 3, cex = 0.7, col = "grey40")
abline(h = max_rank * 1.5, lty = 1, col = "grey80", xpd = FALSE)
text(0.6, top_y, "removed / not tested", pos = 1, cex = 0.7, col = "grey40")
for (g in seq_along(hb.genes)) {
  jx <- x + (g - (length(hb.genes) + 1) / 2) * 0.05
  y <- rank_mat[g, ]
  lines(jx, ifelse(is.na(y), top_y, y), col = cols[g])
  points(jx, ifelse(is.na(y), top_y, y), col = cols[g], pch = ifelse(is.na(y), 4, 19))
}
legend(length(x) + 0.6, 1, legend = hb.genes, col = cols, pch = 19, lwd = 1,
       bty = "n", cex = 0.8)
dev.off()

# ---- Overlap of significant genes with "none" -------------------------------
# For each approach: genes significant in "none" that are no longer
# significant ("removed"), and genes significant only after handling
# ("added"). For removed genes, "reason" says whether the gene was dropped
# from the table (filtered / not tested) or is still tested but not significant.
sig_none <- sig_genes(tabs$none)
overlap <- list()
changes <- list()
for (a in setdiff(names(tabs), "none")) {
  t <- tabs[[a]]
  sig_a <- sig_genes(t)
  removed <- setdiff(sig_none, sig_a)
  added <- setdiff(sig_a, sig_none)
  in_table <- removed %in% t$gene[!is.na(t$PValue)]
  overlap[[a]] <- data.frame(approach = a, n_sig = length(sig_a),
    shared_with_none = length(intersect(sig_a, sig_none)),
    removed_vs_none = length(removed),
    removed_not_in_table = sum(!in_table),
    removed_not_significant = sum(in_table),
    added_vs_none = length(added),
    hb_removed = sum(removed %in% hb.genes))
  if (length(removed) + length(added) > 0) {
    changes[[a]] <- data.frame(approach = a,
      gene = c(removed, added),
      change = rep(c("removed", "added"), c(length(removed), length(added))),
      reason = c(ifelse(in_table, "not significant", "not in table"),
                 rep("", length(added))),
      logFC_none = tabs$none[c(removed, added), "logFC"],
      FDR_none = tabs$none[c(removed, added), "FDR"],
      logFC_approach = t[c(removed, added), "logFC"],
      FDR_approach = t[c(removed, added), "FDR"])
  }
}
overlap <- do.call(rbind, overlap)
changes <- do.call(rbind, changes)
write.csv(overlap, file.path(out_dir, "sig_overlap_vs_none.csv"), row.names = FALSE)
write.csv(changes, file.path(out_dir, "sig_changes_vs_none.csv"), row.names = FALSE)
cat("\n## Significant genes relative to 'none' (", length(sig_none), "significant )\n")
print(overlap)

# Pairwise overlap (Jaccard index) of significant gene sets.
sets <- lapply(tabs, sig_genes)
jac <- outer(names(sets), names(sets), Vectorize(function(i, j)
  length(intersect(sets[[i]], sets[[j]])) / length(union(sets[[i]], sets[[j]]))))
dimnames(jac) <- list(names(sets), names(sets))
write.csv(round(jac, 3), file.path(out_dir, "sig_jaccard.csv"))
cat("\n## Jaccard overlap of significant gene sets\n")
print(round(jac, 3))

# ---- SoupX vs the OSCA 10% filter -------------------------------------------
# Among genes significant in "none":
#  - kept_by_soupx_removed_by_filter: still significant after SoupX, but the
#    10% filter dropped them;
#  - kept_by_filter_lost_by_soupx: kept (and significant) after the filter,
#    but no longer significant after SoupX.
filter_genes <- tabs$osca_filter$gene
sig_filter <- sig_genes(tabs$osca_filter)
vs_filter <- list()
for (a in c("soupx_auto", "soupx_hb")) {
  sig_a <- sets[[a]]
  g1 <- setdiff(intersect(sig_none, sig_a), filter_genes)
  g2 <- setdiff(sig_filter, sig_a)
  vs_filter[[a]] <- data.frame(soupx_run = a,
    gene = c(g1, g2),
    category = rep(c("kept_by_soupx_removed_by_filter",
                     "kept_by_filter_lost_by_soupx"), c(length(g1), length(g2))),
    logFC_none = tabs$none[c(g1, g2), "logFC"],
    FDR_none = tabs$none[c(g1, g2), "FDR"],
    logFC_soupx = tabs[[a]][c(g1, g2), "logFC"],
    FDR_soupx = tabs[[a]][c(g1, g2), "FDR"])
}
vs_filter <- do.call(rbind, vs_filter)
write.csv(vs_filter, file.path(out_dir, "soupx_vs_filter_genes.csv"), row.names = FALSE)
cat("\n## SoupX vs 10% filter (genes significant in 'none')\n")
print(table(vs_filter$soupx_run, vs_filter$category))
for (a in c("soupx_auto", "soupx_hb")) {
  cat("\n", a, "kept_by_soupx_removed_by_filter (top 15 by FDR in none):\n")
  v <- vs_filter[vs_filter$soupx_run == a &
                 vs_filter$category == "kept_by_soupx_removed_by_filter", ]
  print(head(v[order(v$FDR_none), c("gene", "logFC_none", "logFC_soupx", "FDR_soupx")], 15))
}

cat("\n## Top 10 DEGs per SoupX run\n")
for (a in c("soupx_auto", "soupx_hb")) {
  cat("\n", a, "\n")
  print(head(tabs[[a]][, c("logFC", "logCPM", "F", "PValue", "FDR")], 10))
}

cat("\n")
print(sessionInfo())
sink()
close(con)
message("Wrote results to ", out_dir)
