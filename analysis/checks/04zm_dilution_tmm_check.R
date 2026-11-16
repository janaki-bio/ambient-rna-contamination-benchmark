# 04zm_dilution_tmm_check.R
# Phase 4 review follow-up (2026-10-21; read-only, post hoc): dilution of
# genes the soup lacks (r < 1) after edgeR TMM normalisation, seed 1,
# c6_f0.20 vs f0, method None (uncorrected), the four tested types.
#
# The Phase 4 report (section 5.1) gives the design's unnormalised
# expectation: group B / A ratio (1 - f) + f r, -0.32 log2 for r = 0 at
# f = 0.20. Here, per type, with the steps de_pseudobulk() uses
# (DGEList on the 11 pseudo-bulks, filterByExpr, calcNormFactors (TMM) on
# the kept genes, lib sizes = all-gene column sums):
#   - TMM factors per sample at f0 and c6_f0.20; their shift in group B
#     relative to group A, d_nf = mean_B dlog2(nf) - mean_A dlog2(nf),
#     dlog2(nf) = log2 nf(c6_f0.20) - log2 nf(f0) (equal-weight means; the
#     GLM also has stage and batch terms);
#   - realised pseudo-bulk added fraction per group B sample, f_j = 1 -
#     colSum(pb f0) / colSum(pb c6_f0.20) (same planted cells, so the
#     difference is exactly the added soup);
#   - expected log2 B/A shift per gene: unnormalised, nominal f 0.20,
#     log2((1 - 0.20) + 0.20 r); unnormalised, realised, mean_B log2((1 -
#     f_j) + f_j r); after TMM, the realised value minus d_nf;
#   - observed: edgeR logFC at c6_f0.20, and logFC(c6_f0.20) - logFC(f0)
#     per gene (removes the split's native differences);
# summarised (median) over non-planted "null" genes with r < 1 tested in
# both fits, overall and by r band [0, 0.1), [0.1, 0.5), [0.5, 1).
# Check: de_pseudobulk() reproduces the stored number of calls for None
# (results/04_methods/seed1/scores_by_type.csv), else stop.
# Output: results/checks/04zm_dilution_tmm/{summary.csv, norm_factors.csv}.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/04zm_dilution_tmm_check.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
seed <- 1L; SC <- c("f0", "c6_f0.20"); f_nom <- 0.20
out_dir <- "results/checks/04zm_dilution_tmm"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sh <- readRDS(shared_file()); plan <- readRDS(plan_file(seed)); genes <- sh$genes
samples <- SIM$samples
cd <- de_coldata(samples, sh$meta, plan$group_B)
B <- as.character(plan$group_B); A <- as.character(plan$group_A)
in_dir <- file.path("data/intermediate/04_methods", sprintf("seed%d", seed))
pb <- lapply(setNames(SC, SC), function(sc) lapply(setNames(samples, samples), function(s)
  readRDS(method_file(in_dir, sc, s, plan$group_B)$path)$pb$none))
stored <- read.csv(sprintf("results/04_methods/seed%d/scores_by_type.csv", seed))

summ <- list(); nfs <- list()
for (ct in SIM$tested) {
  m <- lapply(SC, function(sc) { x <- vapply(pb[[sc]], function(y) y[, ct], numeric(nrow(genes))); colnames(x) <- as.character(samples); x })
  names(m) <- SC
  de <- lapply(m, function(x) de_pseudobulk(x, cd))
  for (sc in SC) {
    n_calls <- sum(de[[sc]]$table$tested & de[[sc]]$table$FDR <= DE$fdr, na.rm = TRUE)
    ref <- stored$calls[stored$method == "none" & stored$celltype == ct & stored$scenario == sc]
    if (!identical(as.integer(n_calls), as.integer(ref))) stop("Calls differ from stored: ", ct, " ", sc, " ", n_calls, " vs ", ref)
  }
  nf <- sapply(m, function(x) {   # the steps of de_pseudobulk()
    design <- model.matrix(DE$formula_primary, data = cd)
    y <- DGEList(x, samples = cd)
    keep <- filterByExpr(y, design = design, group = cd$group)
    calcNormFactors(y[keep, ])$samples$norm.factors
  })
  rownames(nf) <- as.character(samples)
  dl <- log2(nf[, "c6_f0.20"]) - log2(nf[, "f0"])
  d_nf <- mean(dl[B]) - mean(dl[A])
  f_j <- 1 - colSums(m$f0[, B]) / colSums(m$c6_f0.20[, B])
  nfs[[ct]] <- data.frame(celltype = ct, sample = samples, group = ifelse(as.character(samples) %in% B, "B", "A"),
                          nf_f0 = nf[, "f0"], nf_c6_f0.20 = nf[, "c6_f0.20"], dlog2_nf = dl,
                          f_realised = ifelse(as.character(samples) %in% B, f_j[as.character(samples)], NA))
  cls <- plan$classes[[ct]]
  r <- cls$r
  sel <- which(cls$class == "null" & is.finite(r) & r < 1 & de$f0$table$tested & de$c6_f0.20$table$tested)
  exp_nom <- log2((1 - f_nom) + f_nom * r)
  exp_real <- rowMeans(sapply(f_j, function(f) log2((1 - f) + f * r)))
  obs <- de$c6_f0.20$table$logFC
  obs_d <- obs - de$f0$table$logFC
  bands <- list(`r < 1` = c(0, 1), `[0, 0.1)` = c(0, 0.1), `[0.1, 0.5)` = c(0.1, 0.5), `[0.5, 1)` = c(0.5, 1))
  for (b in names(bands)) {
    i <- sel[r[sel] >= bands[[b]][1] & r[sel] < bands[[b]][2]]
    summ[[length(summ) + 1]] <- data.frame(
      celltype = ct, r_band = b, n_genes = length(i), median_r = median(r[i]),
      f_realised_mean_B = mean(f_j), d_nf_B_minus_A = d_nf,
      exp_unnorm_nominal = median(exp_nom[i]), exp_unnorm_realised = median(exp_real[i]),
      exp_after_tmm = median(exp_real[i] - d_nf),
      obs_logFC_c6 = median(obs[i]), obs_logFC_c6_minus_f0 = median(obs_d[i]),
      calls_c6_down = sum(de$c6_f0.20$table$FDR[i] <= DE$fdr & obs[i] < 0, na.rm = TRUE),
      calls_c6_up = sum(de$c6_f0.20$table$FDR[i] <= DE$fdr & obs[i] > 0, na.rm = TRUE))
  }
}
summ <- do.call(rbind, summ); nfs <- do.call(rbind, nfs)
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)
write.csv(nfs, file.path(out_dir, "norm_factors.csv"), row.names = FALSE)
options(width = 200)
print(summ, digits = 3, row.names = FALSE)
cat("\nTMM factors (group B dlog2 shift - group A):\n"); print(nfs, digits = 3, row.names = FALSE)
cat("Done.\n")
