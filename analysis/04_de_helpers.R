# 04_de_helpers.R
# Phase 4, Step 4.4 (docs/phase4_design.md v4, sections 4 and 11): the one
# DE path used by every method and scenario. Sourced by analysis/04_null.R
# and later method scripts; needs analysis/sim_helpers.R sourced first.
#
# Two steps, so that no process holds more than one sample's counts:
#   1. pb_sample(): one sample's pseudo-bulk per tested type (sum of the
#      sample's clean cells of that type), from whatever cell matrix the
#      method produced. Run once per sample per process; saved to disk.
#   2. de_pseudobulk(): one tested type, all 11 samples' pseudo-bulks, one
#      split. The steps are those of scran::pseudoBulkDGE() with edgeR
#      (scran 1.40.0, scran:::.pseudo_bulk_edgeR), written out so that
#      edgeR's `legacy` can be set (pseudoBulkDGE() does not pass it
#      through; Phase 2, check 02a). With legacy = FALSE the result equals
#      pseudoBulkDGE(); analysis/04_null.R checks this on every run.
#
# Model (section 4): primary ~ stage + batch + group, coefficient groupB,
# group levels A (reference) and B; FDR <= 0.05. Sensitivity sets pass
# their own formula (~ stage + group).

suppressPackageStartupMessages({
  library(Matrix)
  library(edgeR)
})

DE <- list(
  formula_primary = ~ stage + batch + group,
  fdr = 0.05,
  robust = TRUE,          # as pseudoBulkDGE()
  legacy = FALSE          # edgeR's current default (Phase 2 decision)
)

# Pseudo-bulk of one sample: genes x tested types, summing clean cells of
# each type. `cells`: genes x cells (any method's output, same columns as
# the base cells); `cell_meta`: celltype and clean per column, in order.
pb_sample <- function(cells, cell_meta, types = SIM$tested) {
  if (ncol(cells) != nrow(cell_meta)) stop("pb_sample: cells and cell_meta differ in length")
  sel <- vapply(types, function(ct) as.numeric(cell_meta$clean & cell_meta$celltype == ct), numeric(nrow(cell_meta)))
  if (any(colSums(sel) == 0)) stop("pb_sample: no clean cells for ", paste(types[colSums(sel) == 0], collapse = ", "))
  out <- as.matrix(cells %*% sel)
  colnames(out) <- types
  out
}

# Sample table for the design: one row per sample, in the order of `pb`'s
# columns. `meta` needs sample, stage, seq_batch; `group_B` the group B
# samples of this split.
de_coldata <- function(samples, meta, group_B) {
  m <- meta[match(samples, meta$sample), ]
  if (anyNA(m$sample)) stop("de_coldata: samples missing from meta")
  data.frame(sample = m$sample,
             stage = factor(m$stage),
             batch = factor(m$seq_batch),
             group = factor(ifelse(m$sample %in% group_B, "B", "A"), levels = c("A", "B")),
             row.names = as.character(m$sample))
}

# DE for one tested type and one split.
#   pb:      genes x samples count matrix (column names = sample ids)
#   coldata: de_coldata() for those samples
# Returns list(table = data.frame for ALL genes, in input order: gene index,
# tested, logFC, logCPM, F, PValue, FDR (NA where filtered); filtered =
# indices of genes removed by filterByExpr; df_residual; df_prior (range);
# n_samples; design). FDR is BH over tested genes, as topTags.
de_pseudobulk <- function(pb, coldata, formula = DE$formula_primary,
                          legacy = DE$legacy, robust = DE$robust, coef = "groupB") {
  if (!identical(colnames(pb), rownames(coldata))) stop("de_pseudobulk: pb columns and coldata rows differ")
  design <- model.matrix(formula, data = coldata)
  y <- DGEList(pb, samples = coldata)
  keep <- filterByExpr(y, design = design, group = coldata$group)
  y <- calcNormFactors(y[keep, ])
  rank <- qr(design)$rank
  if (rank == nrow(design) || rank < ncol(design)) stop("de_pseudobulk: design not usable (rank ", rank, ")")
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design, robust = robust, legacy = legacy)
  tt <- topTags(glmQLFTest(fit, coef = coef), n = Inf, sort.by = "none")$table
  tab <- data.frame(gene_index = seq_len(nrow(pb)), tested = keep,
                    logFC = NA_real_, logCPM = NA_real_, F = NA_real_, PValue = NA_real_, FDR = NA_real_)
  tab[keep, c("logFC", "logCPM", "F", "PValue", "FDR")] <- tt[, c("logFC", "logCPM", "F", "PValue", "FDR")]
  list(table = tab, filtered = which(!keep), df_residual = unique(fit$df.residual),
       df_prior = range(fit$df.prior), n_samples = ncol(pb), design = design)
}
