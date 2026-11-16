# 04b_pooled_stages_check.R
# Phase 4, Step 4.1: no single stage in WTChimeraData or EmbryoAtlasData has
# 8 comparable samples (04a). Can adjacent stages be pooled, with stage as a
# covariate in the DE model (~ stage + group)?
#   a) EmbryoAtlasData E8.0 + E8.25 + E8.5 (primary)
#   b) WTChimeraData E7.5 + E8.5 (secondary)
#   Sensitivity: single-stage 3-vs-3, atlas E7.0 and WT chimera E8.5.
# For each set: samples (stage, pool, sequencing batch, tomato, cells,
# flag < 2,000 clean cells), droplets and raw non-zeros per sample (from
# 04a Part B), cell types present in every sample at >= 50 and >= 100 cells
# (counts per sample), and fake-group splits: all partitions into two groups
# (sizes differ by <= 2, each >= the minimum), counted under stage balance
# (per stage the groups differ by <= 1 sample) plus each way of handling
# pools with more than one sample (kept in one group / split across groups /
# ignored, i.e. left to a blocking factor), and balance on sequencing batch
# (atlas) or tomato (chimera); "ALL" rows combine stage, covariate and pool
# rules. Also a stage x batch (or stage x tomato) table. One seeded example
# split per option.
#
# Reads results/checks/04a_dataset_candidates/{samples,celltype_counts,raw_dims}.csv
# (run 04a first). No data download. Run from the project root:
#   docker run --rm --name ambient-04b --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/checks/04b_pooled_stages_check.R
#
# Output: results/checks/04b_pooled_stages/ (summary.txt, samples.csv,
# celltypes.csv, splits.csv)

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
in_dir <- "results/checks/04a_dataset_candidates"
for (f in c("samples.csv", "celltype_counts.csv", "raw_dims.csv")) {
  if (!file.exists(file.path(in_dir, f))) stop("Missing ", file.path(in_dir, f), "; run 04a first.")
}
out_dir <- "results/checks/04b_pooled_stages"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
summary_file <- file.path(out_dir, "summary.txt")
cat("", file = summary_file)
say <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n", sep = "")
  cat(txt, "\n", sep = "", file = summary_file, append = TRUE)
}
say_table <- function(x) {
  txt <- capture.output(print(x, row.names = FALSE))
  cat(txt, sep = "\n")
  cat(txt, sep = "\n", file = summary_file, append = TRUE)
}

samples <- read.csv(file.path(in_dir, "samples.csv"), stringsAsFactors = FALSE)
ct_counts <- read.csv(file.path(in_dir, "celltype_counts.csv"), stringsAsFactors = FALSE)
dims <- read.csv(file.path(in_dir, "raw_dims.csv"), stringsAsFactors = FALSE)
samples <- merge(samples, dims[, c("dataset", "sample", "ncol", "nnz")],
                 by = c("dataset", "sample"), all.x = TRUE)
names(samples)[names(samples) == "ncol"] <- "droplets"
names(samples)[names(samples) == "nnz"] <- "raw_nonzeros"

tal1_ref <- samples[samples$dataset == "tal1-chimera", ]
low_cells <- 2000

sets <- list(
  list(name = "a_atlas_E8.0-E8.5", dataset = "atlas", stages = c("E8.0", "E8.25", "E8.5"),
       min_group = 4, balance = "seq_batch"),
  list(name = "b_wtchimera_E7.5-E8.5", dataset = "wt-chimera", stages = c("E7.5", "E8.5"),
       min_group = 4, balance = "tomato"),
  list(name = "sens_atlas_E7.0_3v3", dataset = "atlas", stages = "E7.0",
       min_group = 3, balance = "seq_batch"),
  list(name = "sens_wtchimera_E8.5_3v3", dataset = "wt-chimera", stages = "E8.5",
       min_group = 3, balance = "tomato"))

# Groups differ by at most `tol` samples in every level of v.
balanced <- function(v, in_a, tol = 1) {
  lv <- unique(v)
  all(abs(table(factor(v[in_a], lv)) - table(factor(v[!in_a], lv))) <= tol)
}

say("# 04b pooled stages check (", format(Sys.time(), tz = "UTC"), " UTC)")
say("Tal1 reference (Phase 3 peak 8.86-9.35 GiB per sample): droplets ",
    paste(format(tal1_ref$droplets, big.mark = ","), collapse = ", "),
    "; cells ", paste(format(tal1_ref$cells, big.mark = ","), collapse = ", "),
    "; raw non-zeros ", paste(format(tal1_ref$raw_nonzeros, big.mark = ","), collapse = ", "))

set.seed(20260928)
split_rows <- list()
ct_out <- list()
sample_out <- list()
for (st in sets) {
  s <- samples[samples$dataset == st$dataset & samples$stage %in% st$stages, ]
  s <- s[order(match(s$stage, st$stages), s$sample), ]
  n <- nrow(s)
  s$low_cells_flag <- ifelse(s$cells_clean < low_cells, "LOW", "")
  say("\n## ", st$name, ": ", n, " samples")
  cols <- intersect(c("sample", "stage", "pool", "seq_batch", "tomato", "cells",
                      "cells_clean", "low_cells_flag", "droplets", "raw_nonzeros",
                      "raw_MB"), names(s))
  say_table(s[, cols])
  sample_out[[st$name]] <- cbind(set = st$name, s[, cols])
  say("Flag: LOW = fewer than ", low_cells, " clean cells (doublets/stripped removed).")
  say("\nStage x ", st$balance, " (samples):")
  xt <- table(stage = s$stage, s[[st$balance]])
  say_table(cbind(stage = rownames(xt), as.data.frame.matrix(xt)))

  # Cell types in every sample, per threshold, with counts per sample.
  cs <- ct_counts[ct_counts$dataset == st$dataset & ct_counts$sample %in% s$sample, ]
  mat <- tapply(cs$cells, list(cs$celltype, cs$sample), sum)
  mat[is.na(mat)] <- 0
  mat <- mat[, as.character(s$sample), drop = FALSE]
  for (thr in c(50, 100)) {
    keep <- rownames(mat)[apply(mat, 1, min) >= thr]
    keep <- keep[order(-apply(mat[keep, , drop = FALSE], 1, min))]
    say("\nCell types with >= ", thr, " cells in every sample: ", length(keep))
    if (length(keep)) {
      tab <- data.frame(celltype = keep, min = apply(mat[keep, , drop = FALSE], 1, min),
                        mat[keep, , drop = FALSE], check.names = FALSE)
      say_table(tab)
      ct_out[[paste(st$name, thr)]] <- data.frame(
        set = st$name, threshold = thr, celltype = rep(keep, ncol(mat)),
        sample = rep(colnames(mat), each = length(keep)),
        cells = as.vector(mat[keep, , drop = FALSE]))
    }
  }

  # Pools with more than one sample.
  pool_n <- table(s$pool)
  multi <- names(pool_n)[pool_n > 1]
  say("\nPools: ", length(pool_n), "; pools with > 1 sample: ", length(multi),
      if (length(multi)) paste0(" (", paste0("pool ", multi, ": samples ",
        vapply(multi, function(p) paste(s$sample[s$pool == p], collapse = ","), ""),
        collapse = "; "), ")") else "")

  # All partitions: sample 1 of the set always in group A (each partition once).
  parts <- list()
  for (m in 0:(2^(n - 1) - 1)) {
    in_a <- c(TRUE, as.logical(bitwAnd(m, 2^(0:(n - 2))) > 0))
    na <- sum(in_a)
    if (min(na, n - na) < st$min_group || abs(na - (n - na)) > 2) next
    parts[[length(parts) + 1]] <- in_a
  }
  in_multi <- s$pool %in% multi
  checks <- lapply(parts, function(in_a) {
    c(stage = balanced(s$stage, in_a),
      pools_together = all(vapply(multi, function(p) length(unique(in_a[s$pool == p])) == 1, TRUE)),
      pools_split = all(vapply(multi, function(p) balanced(rep(p, sum(s$pool == p)),
                                                           in_a[s$pool == p]), TRUE)),
      covariate = if (st$balance %in% names(s) && !all(is.na(s[[st$balance]])))
        balanced(as.character(s[[st$balance]]), in_a) else TRUE,
      sizes_equalish = abs(sum(in_a) - sum(!in_a)) <= 1)
  })
  ck <- do.call(rbind, checks)
  options_def <- list(
    "stage only" = ck[, "stage"] & ck[, "sizes_equalish"],
    "stage + pools split across groups" = ck[, "stage"] & ck[, "pools_split"] & ck[, "sizes_equalish"],
    "stage + pools kept in one group" = ck[, "stage"] & ck[, "pools_together"],
    "stage + covariate" = ck[, "stage"] & ck[, "covariate"] & ck[, "sizes_equalish"],
    "ALL: stage + covariate + pools split" = ck[, "stage"] & ck[, "pools_split"] & ck[, "covariate"] & ck[, "sizes_equalish"],
    "ALL: stage + covariate + pools kept" = ck[, "stage"] & ck[, "pools_together"] & ck[, "covariate"])
  say("\nSplits (group sizes differ by <= 1, except 'pools kept' which allows <= 2; min group ",
      st$min_group, "; covariate = ", st$balance, "): ", length(parts), " candidate partitions")
  for (opt in names(options_def)) {
    idx <- which(options_def[[opt]])
    ex <- if (length(idx)) parts[[idx[sample.int(length(idx), 1)]]] else NULL
    fmt <- function(sel) paste0(s$sample[sel], "(", s$stage[sel], ")", collapse = " ")
    ex_txt <- if (is.null(ex)) "-" else paste0("A: ", fmt(ex), " | B: ", fmt(!ex))
    split_rows[[length(split_rows) + 1]] <- data.frame(
      set = st$name, option = opt, n_splits = length(idx),
      sizes = if (is.null(ex)) "-" else paste0(sum(ex), " vs ", sum(!ex)),
      example = ex_txt, stringsAsFactors = FALSE)
    say(sprintf("  %-38s %4d splits; example %s", opt, length(idx), ex_txt))
  }
}

write.csv(do.call(rbind, sample_out), file.path(out_dir, "samples.csv"), row.names = FALSE)
write.csv(do.call(rbind, ct_out), file.path(out_dir, "celltypes.csv"), row.names = FALSE)
write.csv(do.call(rbind, split_rows), file.path(out_dir, "splits.csv"), row.names = FALSE)
say("\nDone.")
