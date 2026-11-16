# 01_osca_reproduction.R
# Phase 2: reproduce OSCA multi-sample Chapter 5, "Problems with ambient RNA"
# (Bioconductor 3.13 book):
#   https://bioconductor.org/books/3.13/OSCA.multisample/ambient-problems.html
# Same dataset (Tal1 chimera) and parameters as the book. Reproduction only.
#
# Run from the project root inside the container:
#   docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.1 Rscript analysis/01_osca_reproduction.R
#
# Outputs go to results/02_osca/.

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}

# Downloads must land in the persistent project cache, not the container's
# temporary home, or they are fetched again on every run.
cache_dir <- Sys.getenv("EXPERIMENT_HUB_CACHE")
if (!nzchar(cache_dir)) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache ",
       "(see the docker run command at the top of this script).")
}
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(20260927)

out_dir <- file.path("results", "02_osca")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Everything printed below is also written to summary.txt for comparison
# with the book.
con <- file(file.path(out_dir, "summary.txt"), open = "wt")
sink(con, split = TRUE)
cat("OSCA multi-sample Ch. 5 reproduction:",
    format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("ExperimentHub cache:", cache_dir, "\n\n")

# Writes a DataFrame of DE statistics to CSV with gene names as a column.
write_de <- function(tab, file) {
  df <- data.frame(gene = rownames(tab), as.data.frame(tab),
                   check.names = FALSE)
  write.csv(df, file.path(out_dir, file), row.names = FALSE)
}

suppressPackageStartupMessages({
  library(MouseGastrulationData)
  library(scuttle)
  library(scran)
  library(DropletUtils)
  library(edgeR)
})

# ---- 5.1 Load the data ------------------------------------------------------
# Load the Tal1-knockout chimera data (per-cell counts) and replace Ensembl
# IDs with gene symbols, keeping names unique.
sce.tal1 <- Tal1ChimeraData()
rownames(sce.tal1) <- uniquifyFeatureNames(
  rowData(sce.tal1)$ENSEMBL,
  rowData(sce.tal1)$SYMBOL
)
print(sce.tal1)

# ---- 5.1 Pseudo-bulk samples ------------------------------------------------
# Sum counts over all cells of the same sample and cell type, giving one
# "pseudo-bulk" profile per sample per label. Samples come in pairs, so an
# even/odd flag is used as a blocking factor. Then keep only neural crest.
summed.tal1 <- aggregateAcrossCells(sce.tal1,
  ids = DataFrame(sample = sce.tal1$sample,
                  label = sce.tal1$celltype.mapped)
)
summed.tal1$block <- summed.tal1$sample %% 2 == 0

summed.neural <- summed.tal1[, summed.tal1$label == "Neural crest"]
print(summed.neural)

# The per-cell object is no longer needed; free its memory.
rm(sce.tal1)
invisible(gc())

# ---- 5.1 DE before ambient handling -----------------------------------------
# Standard edgeR quasi-likelihood test of injected (tomato+, Tal1 KO) versus
# host (WT) neural crest cells, blocking on sample pair.
res.neural <- pseudoBulkDGE(summed.neural,
  label = summed.neural$label,
  design = ~factor(block) + tomato,
  coef = "tomatoTRUE",
  condition = summed.neural$tomato)
cat("\n## DE before ambient handling (book: -1 351, 0 9818, 1 481, NA 18803)\n")
print(summarizeTestsPerLabel(decideTestsPerLabel(res.neural)))

tab.neural <- res.neural[[1]]
tab.neural <- tab.neural[order(tab.neural$PValue), ]
cat("\n## Top 10 DEGs before handling\n")
print(head(tab.neural, 10))
write_de(tab.neural, "de_before.csv")

# ---- 5.2.1 Ambient profile from empty droplets ------------------------------
# For each sample, load the raw (unfiltered) droplets and sum counts over
# barcodes with fewer than 100 UMIs, which are assumed to be empty. That sum
# is the sample's ambient RNA profile. One sample at a time to limit memory.
ambient <- vector("list", ncol(summed.neural))
for (s in seq_along(ambient)) {
  raw.tal1 <- Tal1ChimeraData(type = "raw", samples = s)[[1]]
  ambient[[s]] <- ambientProfileEmpty(counts(raw.tal1),
    good.turing = FALSE, round = FALSE)
  if (s < length(ambient)) rm(raw.tal1)
  invisible(gc())
}
ambient <- do.call(cbind, ambient)
colnames(ambient) <- seq_len(ncol(ambient))
rownames(ambient) <- uniquifyFeatureNames(
  rowData(raw.tal1)$ENSEMBL,
  rowData(raw.tal1)$SYMBOL
)
rm(raw.tal1)
invisible(gc())
cat("\n## Ambient profile (head)\n")
print(head(ambient))

# ---- 5.2.1 Maximum ambient contribution -------------------------------------
# For each gene and sample, find the largest share of the pseudo-bulk count
# that could be explained by ambient RNA (an upper bound).
max.ambient <- ambientContribMaximum(counts(summed.neural),
  ambient, mode = "proportion")
cat("\n## Maximum ambient proportion (head)\n")
print(head(max.ambient))

# ---- 5.2.1 10% filter -------------------------------------------------------
# Average the upper bound across samples and drop genes where more than 10%
# of counts may be ambient.
contamination <- rowMeans(max.ambient, na.rm = TRUE)
non.ambient <- contamination <= 0.1
cat("\n## 10% filter (book: FALSE 1475, TRUE 15306, NA 12672)\n")
print(summary(non.ambient))

okay.genes <- names(non.ambient)[which(non.ambient)]
tab.neural2 <- tab.neural[rownames(tab.neural) %in% okay.genes, ]
cat("\n## Direction x significance after filter",
    "(book: F/F 4820, F/T 317, T/F 4781, T/T 452)\n")
print(table(Direction = tab.neural2$logFC > 0,
            Significant = tab.neural2$FDR <= 0.05))
cat("\n## Top 10 DEGs after 10% filter\n")
print(head(tab.neural2, 10))
write_de(tab.neural2, "de_after_max_filter.csv")

removed <- names(non.ambient)[which(!non.ambient)]
writeLines(removed, file.path(out_dir, "genes_removed_10pct_filter.txt"))

# ---- 5.2.1 Report contamination alongside DE --------------------------------
# The softer option: keep all genes but add the average maximum
# contamination as a column so readers can judge each DEG.
tab.neural3 <- tab.neural
tab.neural3$contamination <- contamination[rownames(tab.neural3)]
cat("\n## DE with contamination column (head)\n")
print(head(tab.neural3))
write_de(tab.neural3, "de_before_with_contamination.csv")

# ---- 5.2.2 Ambient contribution from control genes --------------------------
# Assume hemoglobins are not expressed in neural crest, so all their counts
# are ambient. Scale each ambient profile to match them, then estimate every
# gene's ambient share and apply the same 10% filter.
is.hbb <- grep("^Hb[ab]-", rownames(summed.neural))
hb.genes <- rownames(summed.neural)[is.hbb]
ctrl.ambient <- ambientContribNegative(counts(summed.neural), ambient,
  features = is.hbb, mode = "proportion")
cat("\n## Control-gene ambient proportion (head)\n")
print(head(ctrl.ambient))

ctrl.non.ambient <- rowMeans(ctrl.ambient, na.rm = TRUE) <= 0.1
cat("\n## Control-gene 10% filter (book: FALSE 1388, TRUE 15393, NA 12672)\n")
print(summary(ctrl.non.ambient))

okay.genes <- names(ctrl.non.ambient)[which(ctrl.non.ambient)]
tab.neural4 <- tab.neural[rownames(tab.neural) %in% okay.genes, ]
cat("\n## Top DEGs after control-gene filter\n")
print(head(tab.neural4))
write_de(tab.neural4, "de_after_control_filter.csv")

# Save both sets of ambient contribution estimates, one column per sample.
ambient_est <- data.frame(
  gene = rownames(max.ambient),
  setNames(as.data.frame(max.ambient),
           paste0("max_s", seq_len(ncol(max.ambient)))),
  max_mean = contamination,
  setNames(as.data.frame(ctrl.ambient),
           paste0("ctrl_s", seq_len(ncol(ctrl.ambient)))),
  ctrl_mean = rowMeans(ctrl.ambient, na.rm = TRUE),
  check.names = FALSE
)
write.csv(ambient_est, file.path(out_dir, "ambient_contribution.csv"),
          row.names = FALSE)

# ---- 5.2.3 Proxy ambient profile --------------------------------------------
# Without empty droplets, use the sum of all cells in each sample as a stand-in
# ambient profile and repeat both estimates.
proxy.ambient <- aggregateAcrossCells(summed.tal1,
  ids = summed.tal1$sample)

max.ambient.proxy <- ambientContribMaximum(counts(summed.neural),
  counts(proxy.ambient), mode = "proportion")
cat("\n## Proxy maximum ambient proportion (head)\n")
print(head(max.ambient.proxy))

con.ambient.proxy <- ambientContribNegative(counts(summed.neural),
  counts(proxy.ambient), features = is.hbb, mode = "proportion")
cat("\n## Proxy control-gene ambient proportion (head)\n")
print(head(con.ambient.proxy))

# Figure 5.1: MA plots of the proxy profile against the real ambient profile.
png(file.path(out_dir, "fig5.1_proxy_vs_ambient_MA.png"),
    width = 1600, height = 1600, res = 200)
par(mfrow = c(2, 2))
for (i in seq_len(ncol(proxy.ambient))) {
  true <- ambient[, i]
  proxy <- assay(proxy.ambient)[, i]
  logged <- edgeR::cpm(cbind(proxy, true), log = TRUE, prior.count = 2)
  logFC <- logged[, 1] - logged[, 2]
  abundance <- rowMeans(logged)
  plot(abundance, logFC, main = paste("Sample", i))
}
dev.off()

# ---- 5.2.3 Label-specific DEGs ----------------------------------------------
# Run the DE test in every cell type and keep only effects that are stronger
# in neural crest than in the other labels; contamination should affect all
# labels alike and drop out.
res.tal1 <- pseudoBulkSpecific(summed.tal1,
  label = summed.tal1$label,
  design = ~factor(block) + tomato,
  coef = "tomatoTRUE",
  condition = summed.tal1$tomato)

tab.neural.again <- res.tal1[["Neural crest"]]
cat("\n## Label-specific DEGs, neural crest (top 10)\n")
print(head(tab.neural.again[order(tab.neural.again$PValue), ], 10))
cat("\n## Hemoglobins in label-specific results\n")
print(tab.neural.again[hb.genes, ])
write_de(tab.neural.again[order(tab.neural.again$PValue), ],
         "de_label_specific.csv")

# ---- 5.3 Subtracting ambient counts -----------------------------------------
# Scale the ambient profile to the hemoglobin counts, subtract it from each
# pseudo-bulk sample, round and clip negatives to zero.
scaled.ambient <- controlAmbience(counts(summed.neural), ambient,
  features = is.hbb, mode = "profile")
subtracted <- counts(summed.neural) - scaled.ambient
subtracted <- round(subtracted)
subtracted[subtracted < 0] <- 0
cat("\n## Hemoglobin counts after subtraction\n")
print(subtracted[is.hbb, ])

# Added (not in the book): the book prints the subtracted counts but does
# not test them. Here we rerun the same pseudo-bulk DE on the subtracted
# counts to see whether hemoglobins remain DE.
summed.sub <- summed.neural
counts(summed.sub) <- subtracted
res.sub <- pseudoBulkDGE(summed.sub,
  label = summed.sub$label,
  design = ~factor(block) + tomato,
  coef = "tomatoTRUE",
  condition = summed.sub$tomato)
tab.sub <- res.sub[[1]]
tab.sub <- tab.sub[order(tab.sub$PValue), ]
cat("\n## DE after subtraction (added step)\n")
print(summarizeTestsPerLabel(decideTestsPerLabel(res.sub)))
print(head(tab.sub, 10))
cat("\n## Hemoglobins after subtraction\n")
print(tab.sub[hb.genes[hb.genes %in% rownames(tab.sub)], ])
write_de(tab.sub, "de_after_subtraction.csv")

# ---- 5.3 DE of the ambient profiles themselves ------------------------------
# Test the ambient profiles for WT vs KO differences, as the book does, to
# check whether hemoglobin changes are stronger in cells than in ambient RNA.
y.ambient <- DGEList(ambient, samples = colData(summed.neural))
y.ambient <- y.ambient[filterByExpr(y.ambient,
                                    group = y.ambient$samples$tomato), ]
y.ambient <- calcNormFactors(y.ambient)

design <- model.matrix(~factor(block) + tomato, y.ambient$samples)
y.ambient <- estimateDisp(y.ambient, design)
fit.ambient <- glmQLFit(y.ambient, design, robust = TRUE)
res.ambient <- glmQLFTest(fit.ambient, coef = ncol(design))
cat("\n## DE of ambient profiles (book: Down 1910, NotSig 7683, Up 1645)\n")
print(summary(decideTests(res.ambient)))
print(topTags(res.ambient, n = 10))

# ---- Hemoglobin ranks before and after each approach ------------------------
# Rank of each hemoglobin gene by p-value (1 = most significant) in each
# table. Genes that were filtered out or not tested get no rank and are
# drawn at the top as "removed / not tested".
hb_rank <- function(tab) {
  tab <- tab[!is.na(tab$PValue), ]
  r <- rank(tab$PValue, ties.method = "min")
  names(r) <- rownames(tab)
  r[hb.genes]
}
approaches <- list(
  "Before"                 = tab.neural,
  "Max-ambient\n10% filter" = tab.neural2,
  "Control-gene\n10% filter" = tab.neural4,
  "Label-specific"         = tab.neural.again,
  "Subtraction"            = tab.sub
)
ranks <- sapply(approaches, hb_rank)
rownames(ranks) <- hb.genes
n_tested <- sapply(approaches, function(t) sum(!is.na(t$PValue)))

rank_df <- data.frame(gene = rep(hb.genes, ncol(ranks)),
  approach = rep(gsub("\n", " ", colnames(ranks)), each = nrow(ranks)),
  rank = as.vector(ranks),
  n_tested = rep(n_tested, each = nrow(ranks)))
write.csv(rank_df, file.path(out_dir, "hemoglobin_ranks.csv"),
          row.names = FALSE)
cat("\n## Hemoglobin ranks by p-value (NA = removed or not tested)\n")
print(ranks)

png(file.path(out_dir, "hemoglobin_ranks.png"),
    width = 2000, height = 1400, res = 200)
par(mar = c(6, 5, 3, 9), xpd = NA)
max_rank <- max(n_tested)
top_y <- max_rank * 3
cols <- hcl.colors(length(hb.genes), "Dark 3")
x <- seq_along(approaches)
plot(NA, xlim = c(0.6, length(x) + 0.4), ylim = c(top_y, 1), log = "y",
     xaxt = "n", xlab = "", ylab = "Rank by p-value (log scale, 1 = top)",
     main = "Hemoglobin genes in neural crest DE, by ambient handling")
axis(1, at = x, labels = names(approaches), padj = 0.5, cex.axis = 0.8)
abline(h = 10, lty = 3, col = "grey50", xpd = FALSE)
text(0.6, 10, "top 10", pos = 3, cex = 0.7, col = "grey40")
abline(h = max_rank * 1.5, lty = 1, col = "grey80", xpd = FALSE)
text(0.6, top_y, "removed / not tested", pos = 1, cex = 0.7, col = "grey40")
for (g in seq_along(hb.genes)) {
  jitter_x <- x + (g - (length(hb.genes) + 1) / 2) * 0.05
  y <- ranks[g, ]
  y_plot <- ifelse(is.na(y), top_y, y)
  lines(jitter_x, y_plot, col = cols[g], lwd = 1)
  points(jitter_x, y_plot, col = cols[g], pch = ifelse(is.na(y), 4, 19))
}
legend(length(x) + 0.6, 1, legend = hb.genes, col = cols, pch = 19,
       lwd = 1, bty = "n", cex = 0.8)
dev.off()

cat("\n")
print(sessionInfo())
sink()
close(con)
message("Wrote results to ", out_dir)
