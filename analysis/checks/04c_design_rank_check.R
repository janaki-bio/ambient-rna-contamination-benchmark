# 04c_design_rank_check.R
# Phase 4, Step 4.1: design checks for the chosen base dataset, EmbryoAtlasData
# E8.0 + E8.25 + E8.5 (11 samples, 04b set a). Metadata only.
#   1. Primary: all 5-vs-6 fake-group splits balanced on stage (per stage the
#      groups differ by <= 1 sample) with multi-sample pools (19, 24) split
#      across groups (per pool the groups differ by <= 1 sample), with and
#      without sequencing-batch balance. For each split: rank and residual df
#      of ~ stage + group and ~ stage + batch + group.
#   3. Sensitivity: without pool 24 (8 samples, 4 vs 4), same rules.
#   2. Sensitivity: one sample per pool (8 samples: one of 33/34/35 and one of
#      24/25), all 4-vs-4 splits balanced on stage, with and without batch
#      balance, and the same rank / residual df for both models.
# Full rank = rank equals the number of columns; residual df = samples - rank.
#
# Reads results/checks/04a_dataset_candidates/samples.csv (run 04a first).
# Run from the project root:
#   docker run --rm --name ambient-04c --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/checks/04c_design_rank_check.R
#
# Output: results/checks/04c_design_rank/ (summary.txt, splits_primary.csv,
# splits_one_per_pool.csv, splits_no_pool24.csv)

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
in_file <- "results/checks/04a_dataset_candidates/samples.csv"
if (!file.exists(in_file)) stop("Missing ", in_file, "; run 04a first.")
out_dir <- "results/checks/04c_design_rank"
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

stages <- c("E8.0", "E8.25", "E8.5")
samples <- read.csv(in_file, stringsAsFactors = FALSE)
s_all <- samples[samples$dataset == "atlas" & samples$stage %in% stages, ]
s_all <- s_all[order(match(s_all$stage, stages), s_all$sample),
               c("sample", "stage", "pool", "seq_batch")]
if (nrow(s_all) != 11) stop("Expected 11 atlas E8.0-E8.5 samples, found ", nrow(s_all))

say("# 04c design rank check (", format(Sys.time(), tz = "UTC"), " UTC)")
say("Base dataset: atlas E8.0 + E8.25 + E8.5")
say_table(s_all)

# Groups differ by at most one sample in every level of v.
balanced <- function(v, in_b) {
  lv <- unique(v)
  all(abs(table(factor(v[in_b], lv)) - table(factor(v[!in_b], lv))) <= 1)
}
fit_info <- function(s, in_b, formula) {
  d <- data.frame(stage = factor(s$stage), batch = factor(s$seq_batch),
                  group = factor(ifelse(in_b, "B", "A"), c("A", "B")))
  X <- model.matrix(formula, d)
  r <- qr(X)$rank
  c(cols = ncol(X), rank = r, full_rank = r == ncol(X), resid_df = nrow(X) - r)
}

# All two-group partitions of s with group sizes in `sizes`; the first sample
# is always in group A so each unordered partition appears once.
enumerate <- function(s, sizes) {
  n <- nrow(s)
  multi <- names(which(table(s$pool) > 1))
  rows <- list()
  for (m in 0:(2^(n - 1) - 1)) {
    in_b <- c(FALSE, as.logical(bitwAnd(m, 2^(0:(n - 2))) > 0))
    if (!(sum(in_b) %in% sizes && sum(!in_b) %in% sizes)) next
    if (!balanced(s$stage, in_b)) next
    if (!all(vapply(multi, function(p) balanced(rep(p, sum(s$pool == p)),
                                                in_b[s$pool == p]), TRUE))) next
    f1 <- fit_info(s, in_b, ~ stage + group)
    f2 <- fit_info(s, in_b, ~ stage + batch + group)
    rows[[length(rows) + 1]] <- data.frame(
      group_A = paste(s$sample[!in_b], collapse = ","),
      group_B = paste(s$sample[in_b], collapse = ","),
      batch_balanced = balanced(as.character(s$seq_batch), in_b),
      # batch 2 samples in A / B
      batch2_A_B = paste0(sum(s$seq_batch[!in_b] == 2), "/", sum(s$seq_batch[in_b] == 2)),
      m1_rank = f1[["rank"]], m1_cols = f1[["cols"]], m1_resid_df = f1[["resid_df"]],
      m2_rank = f2[["rank"]], m2_cols = f2[["cols"]], m2_full_rank = as.logical(f2[["full_rank"]]),
      m2_resid_df = f2[["resid_df"]])
  }
  do.call(rbind, rows)
}

report <- function(sp, label) {
  say("\n", label, ": ", nrow(sp), " stage-balanced splits with pools split; ",
      sum(sp$batch_balanced), " also batch-balanced")
  for (bb in c(FALSE, TRUE)) {
    x <- if (bb) sp[sp$batch_balanced, ] else sp
    if (!nrow(x)) next
    say(sprintf("  %s: ~ stage + group rank %s of %s, residual df %s | ~ stage + batch + group full rank in %d of %d, residual df %s",
                if (bb) "batch-balanced" else "all",
                paste(unique(x$m1_rank), collapse = "/"), unique(x$m1_cols),
                paste(sort(unique(x$m1_resid_df)), collapse = "/"),
                sum(x$m2_full_rank), nrow(x),
                paste(sort(unique(x$m2_resid_df[x$m2_full_rank])), collapse = "/")))
  }
  say("  Batch-2 samples in A/B across splits: ",
      paste(names(table(sp$batch2_A_B)), table(sp$batch2_A_B), sep = " x", collapse = "; "))
}

# ---- 1. Primary: 11 samples, 5 vs 6 -----------------------------------------
primary <- enumerate(s_all, c(5, 6))
write.csv(primary, file.path(out_dir, "splits_primary.csv"), row.names = FALSE)
report(primary, "Primary (11 samples, 5 vs 6)")

# ---- 2. Sensitivity: one sample per pool, 4 vs 4 ----------------------------
pools <- split(s_all$sample, s_all$pool)
choices <- expand.grid(lapply(pools, identity), KEEP.OUT.ATTRS = FALSE)
opp <- list()
for (k in seq_len(nrow(choices))) {
  keep <- unlist(choices[k, ])
  s8 <- s_all[s_all$sample %in% keep, ]
  sp <- enumerate(s8, 4)
  if (is.null(sp)) next
  opp[[length(opp) + 1]] <- cbind(subset = paste(sort(keep), collapse = ","), sp)
}
opp <- do.call(rbind, opp)
say("\nOne sample per pool: ", nrow(choices), " subsets of 8 samples (pool 24: 33/34/35; pool 19: 24/25)")
if (is.null(opp)) {
  say("  No 4-vs-4 split balanced on stage exists.")
} else {
  write.csv(opp, file.path(out_dir, "splits_one_per_pool.csv"), row.names = FALSE)
  report(opp, "One per pool (8 samples, 4 vs 4, all subsets)")
  say("  Splits per subset (all / batch-balanced):")
  per <- aggregate(batch_balanced ~ subset, opp, function(v) c(all = length(v), bb = sum(v)))
  say_table(data.frame(subset = per$subset, all = per$batch_balanced[, "all"],
                       batch_balanced = per$batch_balanced[, "bb"]))
}
# ---- 3. Sensitivity: without pool 24 (8 samples, 4 vs 4) --------------------
# Pool 24 (33, 34, 35) has 10-40x more ambient RNA per droplet than the other
# samples (04e, 04h). Same stage / pool / batch rules on the remaining 8.
s8 <- s_all[s_all$pool != 24, ]
no24 <- enumerate(s8, 4)
say("\nWithout pool 24: ", nrow(s8), " samples (", paste(s8$sample, collapse = ","), ")")
if (is.null(no24)) {
  say("  No 4-vs-4 split balanced on stage exists.")
} else {
  write.csv(no24, file.path(out_dir, "splits_no_pool24.csv"), row.names = FALSE)
  report(no24, "Without pool 24 (8 samples, 4 vs 4)")
}
say("\nDone.")
