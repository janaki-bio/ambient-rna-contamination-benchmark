# 02a_edger_legacy_check.R
# Phase 2 check: why our DE counts differ from the OSCA book. Refits the
# neural crest pseudo-bulk DE ("before ambient handling") with plain edgeR,
# mirroring scran::pseudoBulkDGE() step by step (filterByExpr,
# calcNormFactors, estimateDisp, glmQLFit(robust = TRUE), glmQLFTest), once
# with edgeR's current default (legacy = FALSE) and once with the old QL
# method (legacy = TRUE) that the book's edgeR 3.34.0 used.
# Evidence for the Phase 2 decision to keep legacy = FALSE (docs/decision_log.md, 2026-09-27).
# (Restored in Phase 3; the original Phase 2 diagnostic was not kept.)
#
# pseudoBulkDGE() does not pass legacy through, hence the plain edgeR refit.
# To avoid loading the full dataset (~9.3 GiB), the pseudo-bulk is rebuilt
# from the per-sample files written by analysis/02a_split_samples.R; the
# script checks that this reproduces Phase 2's results/02_osca/de_before.csv.
#
# Run from the project root:
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/checks/02a_edger_legacy_check.R
#
# Output: results/checks/02a_edger_legacy_check.txt

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
int_dir <- file.path("data", "intermediate", "03_soupx")
split_files <- file.path(int_dir, sprintf("sample%d_filtered.rds", 1:4))
phase2_file <- file.path("results", "02_osca", "de_before.csv")
if (!all(file.exists(split_files))) {
  stop("Run analysis/02a_split_samples.R first.")
}
if (!file.exists(phase2_file)) {
  stop("Run analysis/01_osca_reproduction.R first.")
}

out_dir <- file.path("results", "checks")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
con <- file(file.path(out_dir, "02a_edger_legacy_check.txt"), open = "wt")
sink(con, split = TRUE)
cat("edgeR legacy QL check:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")

suppressPackageStartupMessages({
  library(scuttle)
  library(scran)
  library(edgeR)
})
cat("edgeR", as.character(packageVersion("edgeR")),
    "| scran", as.character(packageVersion("scran")), "\n\n")

# ---- Neural crest pseudo-bulk, as in Phase 2 --------------------------------
summed <- do.call(cbind, lapply(split_files, function(f) {
  x <- readRDS(f)
  sce <- SingleCellExperiment(list(counts = x$toc), colData = x$meta)
  aggregateAcrossCells(sce, ids = DataFrame(sample = sce$sample,
                                            label = sce$celltype.mapped))
}))
summed$block <- summed$sample %% 2 == 0
neural <- summed[, summed$label == "Neural crest"]
neural <- neural[, order(neural$sample)]
rm(summed)

# pseudoBulkDGE, exactly as Phase 2.
res <- pseudoBulkDGE(neural, label = neural$label,
                     design = ~factor(block) + tomato,
                     coef = "tomatoTRUE", condition = neural$tomato)[[1]]

phase2 <- read.csv(phase2_file, check.names = FALSE)
rownames(phase2) <- phase2$gene
p2 <- phase2[rownames(res), ]
cat("## Rebuilt pseudo-bulk vs Phase 2 de_before.csv\n")
cat("  same genes tested:  ", identical(is.na(res$PValue), is.na(p2$PValue)), "\n")
cat("  max |diff| logFC:   ", max(abs(res$logFC - p2$logFC), na.rm = TRUE), "\n")
cat("  max |diff| PValue:  ", max(abs(res$PValue - p2$PValue), na.rm = TRUE), "\n\n")

# ---- Plain edgeR refit, legacy = FALSE vs TRUE ------------------------------
# Same steps as scran:::.pseudo_bulk_edgeR (scran 1.40.0).
refit <- function(legacy) {
  design <- model.matrix(~factor(block) + tomato, data = as.data.frame(colData(neural)))
  y <- DGEList(counts(neural), samples = as.data.frame(colData(neural)))
  keep <- filterByExpr(y, design = design, group = neural$tomato)
  y <- calcNormFactors(y[keep, ])
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design, robust = TRUE, legacy = legacy)
  tab <- topTags(glmQLFTest(fit, coef = "tomatoTRUE"), n = Inf)$table
  tab
}
summarise <- function(tab, label) {
  r <- match("Erdr1", rownames(tab))
  data.frame(method = label,
             down = sum(tab$FDR <= 0.05 & tab$logFC < 0),
             up = sum(tab$FDR <= 0.05 & tab$logFC > 0),
             n_tested = nrow(tab),
             Erdr1_rank = r, Erdr1_logFC = tab$logFC[r], Erdr1_PValue = tab$PValue[r],
             top_PValue = min(tab$PValue))
}
new <- refit(legacy = FALSE)
old <- refit(legacy = TRUE)

cat("## Plain edgeR legacy = FALSE reproduces pseudoBulkDGE\n")
cat("  max |diff| PValue:  ",
    max(abs(new$PValue - res[rownames(new), "PValue"])), "\n\n")

cat("## DE counts (FDR <= 0.05). Book (edgeR 3.34.0): 351 down / 481 up, Erdr1 #7 p = 2e-289\n")
print(rbind(summarise(new, "legacy = FALSE (current default)"),
            summarise(old, "legacy = TRUE (book's method)")), row.names = FALSE)

cat("\n## Top 10, legacy = TRUE\n")
print(head(old[, c("logFC", "logCPM", "F", "PValue", "FDR")], 10))

cat("\n")
print(sessionInfo())
sink()
close(con)
