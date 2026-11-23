# 04zh_step8_null_rownames_diag.R
# Phase 4b step 8.0 (docs/decision_log.md, 2026-10-16): read-only diagnosis of the
# reg_null stop ("Regression: null_f0 none, split 1, Paraxial mesoderm
# differs from the stored 04_null.R table"). Rebuilds all 40 null_f0 "none"
# DE tables with 04b_null_de.R's own setup code (from its sim_helpers
# source() line to rband: inputs, pb_mat), compares each with data/intermediate/04_null/de_tables.rds, and
# tests the proposed check-only regression rule with negative controls:
#   new table row names exactly genes$ensembl, stored row names exactly
#   "1".."n"; with the new row names set to "1".."n", identical() to stored.
# Writes nothing to the project (run with the project mounted :ro); prints
# to stdout.
#   docker run --rm --memory=10g --memory-swap=10g --user "$(id -u):$(id -g)" \
#     -e HOME=/tmp -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -v "$PWD":/home/rstudio/project:ro -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/04zh_step8_null_rownames_diag.R
if (!file.exists(".project-root")) stop("Run this script from the project root.")
src <- readLines("analysis/04b_null_de.R")
i0 <- which(src == "source(\"analysis/sim_helpers.R\")")
i1 <- which(startsWith(src, "rband <- "))
if (length(i0) != 1 || length(i1) != 1 || i1 <= i0) stop("04b_null_de.R setup block not found; update this check")
Sys.setenv(SCENARIO = "null_f0", METHODS = "none", RES_DIR = tempfile())
eval(parse(text = src[i0:i1]))   # setup + per-sample inputs + pb_mat (no writes except RES_DIR tempdir)

# Proposed check: the new table's row names must be exactly genes$ensembl;
# stored row names must be exactly "1".."n"; with the stored row names put
# in, the new table must be identical() to the stored one.
same_as_stored <- function(tab, ref) {
  if (!identical(rownames(tab), genes$ensembl)) return(FALSE)
  if (!identical(rownames(ref), as.character(seq_len(nrow(ref))))) return(FALSE)
  rownames(tab) <- rownames(ref)   # as in 04b_null_de.R's regression block
  identical(tab, ref)
}

out <- list()
first <- TRUE
for (sp in splits) {
  cd <- de_coldata(SIM$samples, meta, sp$group_B)
  for (ct in SIM$tested) {
    tab <- de_pseudobulk(pb_mat("none", ct), cd)$table
    ref <- stored$tables[[sprintf("split%d|%s", sp$split, ct)]]
    ae <- all.equal(tab, ref)
    cols_identical <- all(vapply(names(ref), function(n) identical(tab[[n]], ref[[n]]), TRUE))
    row <- data.frame(split = sp$split, celltype = ct,
                      raw_identical = identical(tab, ref),
                      names_identical = identical(names(tab), names(ref)),
                      cols_identical = cols_identical,
                      ref_rownames_1n = identical(rownames(ref), as.character(seq_len(nrow(ref)))),
                      tab_rownames_ensembl = identical(rownames(tab), genes$ensembl),
                      all_equal = paste(if (isTRUE(ae)) "TRUE" else ae, collapse = " ; "),
                      proposed_check = same_as_stored(tab, ref), stringsAsFactors = FALSE)
    if (first) {
      first <- FALSE
      g <- which(tab$tested)[1]
      t1 <- tab; t1$logFC[g] <- t1$logFC[g] + 1e-12
      t2 <- tab; t2$tested[which(!tab$tested)[1]] <- TRUE
      t3 <- tab; rownames(t3) <- c(genes$ensembl[-1], genes$ensembl[1])
      t4 <- tab; t4$FDR[g] <- NA_real_
      t5 <- tab; attr(t5, "extra") <- "x"
      t6 <- ref; rownames(t6) <- genes$ensembl
      t7 <- tab; rownames(t7) <- NULL
      ctrl <- data.frame(control = c("logFC + 1e-12 (one tested gene)", "tested flag flipped (one gene)",
                                     "row names rotated by one", "FDR set NA (one gene)",
                                     "extra attribute", "POSITIVE: stored table + Ensembl row names", "new table, row names NULL (not Ensembl)"),
                         expected = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE),
                         proposed_check = c(same_as_stored(t1, ref), same_as_stored(t2, ref),
                                            same_as_stored(t3, ref), same_as_stored(t4, ref),
                                            same_as_stored(t5, ref), same_as_stored(t6, ref), same_as_stored(t7, ref)))
    }
    out[[length(out) + 1]] <- row
  }
}
out <- do.call(rbind, out)
cat("Rebuilt", nrow(out), "tables\n")
print(table(raw_identical = out$raw_identical, proposed_check = out$proposed_check))
cat("all names_identical:", all(out$names_identical), " all cols_identical:", all(out$cols_identical),
    " all ref row names \"1\"..\"n\":", all(out$ref_rownames_1n), " all tab Ensembl row names:", all(out$tab_rownames_ensembl), "\n")
cat("distinct all.equal messages:\n"); print(table(out$all_equal))
cat("\nNegative / positive controls (split 1,", SIM$tested[1], "):\n"); print(ctrl, row.names = FALSE)
cat("controls all as expected:", identical(ctrl$expected, ctrl$proposed_check), "\n\n")
print(out[, c("split", "celltype", "raw_identical", "cols_identical", "proposed_check")], row.names = FALSE)
