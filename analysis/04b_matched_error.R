# 04b_matched_error.R
# Phase 4b step 8.4, E: matched-error recovery (exploratory, post hoc;
# docs/phase4b_design.md E as fixed by docs/decision_log.md, 2026-10-17, "E
# (matched-error recovery) fixed before any refit"). Descriptive only: no
# statement, no verdict.
#
# MODE=refit SET=<phase4 | fastcar | datacl | eq | mm> SEED=<k>
#   Sources the unchanged analysis/04_methods_de.R with the set's original
#   settings (8.0 reg_s<k> for phase4; 8.1 de_fastcar / de_datacl / de_eq /
#   de_mma for the others; mm with anchor classes) and RES_DIR =
#   results/04b_matched/refit/<set>/seed<k>. Verification (stop otherwise):
#   - its scores_by_type.csv is byte-identical (md5) to the stored one
#     (phase4: results/04_methods/seed<k>; others: results/04b_de/<set>/
#     seed<k>, mm -> mm_anchor);
#   - mm: from the same fit, with scenario_truth_classes(), the columns
#     calls, B_FP, B_FP_noHb, A_recovered, C_recovered, wrong_direction,
#     false_calls, P_other_recovered equal the stored mm_truth rows;
#   - OSCA filter / control keep masks recomputed with the same functions
#     reproduce the calls at FDR 0.05 of 04_methods_de.R (called_store).
#   Stores per cell (scenario x method x type; failed methods absent) the
#   ranked genes (tested and kept): gene_index, PValue, logFC, FDR ->
#   data/intermediate/04b_matched/<set>_seed<k>.rds (with the failures).
# MODE=analyse [SETS=...] [SEEDS=...] [OUT=results/04b_matched]
#   Per cell and class set (plan classes; mm also scenario truth): genes
#   ranked by PValue, tied p-values one block, prefixes end at block
#   boundaries; realised FDP = (non-planted + wrong-sign planted) / prefix
#   size (planted status fixed: correct-sign planted genes of any band are
#   true; logFC sign 0 is neither, as in 04_methods_de.R). For targets
#   0.01 / 0.05 / 0.10: the largest non-empty prefix with FDP <= target,
#   else unattainable (never interpolated); recovery A / C = correct-sign
#   planted in the prefix / full class size; prefix size and BH FDR at the
#   prefix end. Pooled over the 4 types (sum recovered / sum class size)
#   only when all 4 attain the target, else "unattainable (k of 4 types)".
#   Paired within-seed differences method - None (same set, scenario, seed,
#   class set, target), mean [min, max] over contributing seeds with n;
#   all pairwise differences per seed in a CSV. Robust version without
#   seed 4 x mm_w0.25_c6_f0.10.
#   Outputs: cells.csv, pooled.csv, diff_vs_none.csv (primary and robust),
#   pairwise.csv, summary.txt.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e MODE=refit -e SET=mm -e SEED=1 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/04b_matched_error.R

ME <- list(mode = Sys.getenv("MODE"), set = Sys.getenv("SET"), seed = as.integer(Sys.getenv("SEED")),
           vec_dir = "data/intermediate/04b_matched", out = Sys.getenv("OUT", "results/04b_matched"),
           targets = c(0.01, 0.05, 0.10))
ALL7 <- "none,osca_filter,osca_control,osca_subtract,soupx_auto,soupx_hb,decontx"
FC3 <- "fastcar_primary,fastcar_secondary,fastcar_recommended"
GRID <- "f0,c1_f0.02,c1_f0.05,c1_f0.10,c6_f0.02,c6_f0.05,c6_f0.10,c6_f0.20"
MM <- "f0,c6_f0.05,c6_f0.10,mm_w0.00_c6_f0.10,mm_w0.25_c6_f0.10,mm_w0.75_c6_f0.10,mm_w1.00_c6_f0.10,mm_w0.25_c6_f0.05,mm_w0.75_c6_f0.05"
SETS <- list(   # the original runs' settings (results/04b_de/steps/8_0_regression.txt, 8_1_de.txt)
  phase4 = list(env = c(SCENARIOS = GRID), stored = "results/04_methods/seed%d"),
  fastcar = list(env = c(SCENARIOS = GRID, METHODS = paste0("none,", FC3)), stored = "results/04b_de/fastcar/seed%d"),
  datacl = list(env = c(SCENARIOS = GRID, METHODS = "none,soupx_auto,soupx_hb,decontx", CLUSTERS = "data"),
                stored = "results/04b_de/datacl/seed%d"),
  eq = list(env = c(SCENARIOS = "f0,eq_c6_f0.05", METHODS = paste(ALL7, FC3, sep = ","), LOGFC_SHIFT = "1"),
            stored = "results/04b_de/eq/seed%d"),
  mm = list(env = c(SCENARIOS = MM, METHODS = paste(ALL7, FC3, sep = ",")), stored = "results/04b_de/mm_anchor/seed%d"))

if (ME$mode == "refit") {
  if (!(ME$set %in% names(SETS)) || is.na(ME$seed)) stop("Set SET (", paste(names(SETS), collapse = ", "), ") and SEED.")
  S <- SETS[[ME$set]]
  ME$res_dir <- file.path(ME$out, "refit", ME$set, sprintf("seed%d", ME$seed))
  do.call(Sys.setenv, as.list(c(SEED = ME$seed, S$env, RES_DIR = ME$res_dir, CLASSES = "anchor")))
  source("analysis/04_methods_de.R")      # defines dat, de_cache, called_store, plan, sh, genes, ...
  stored_f <- file.path(sprintf(S$stored, ME$seed), "scores_by_type.csv")
  if (!identical(unname(tools::md5sum(file.path(ME$res_dir, "scores_by_type.csv"))), unname(tools::md5sum(stored_f))))
    stop("Refit scores_by_type.csv differs from the stored ", stored_f)
  cells <- list()
  for (key in names(called_store)) {
    p <- strsplit(key, " ")[[1]]; sc <- p[1]; m <- p[2]; ct <- paste(p[-(1:2)], collapse = " ")
    tab <- de_cache[[paste(sc, if (m %in% POST_DE) "none" else m, ct)]]$table
    keep <- rep(TRUE, nrow(genes))
    if (m %in% POST_DE) {
      pb <- pb_mat(sc, "none", ct); amb <- amb_mat(sc)
      keep <- if (m == "osca_filter") osca_filter_keep(pb, amb)$keep else osca_control_keep(pb, amb, hb_idx)$keep
    }
    if (!identical(tab$tested & tab$FDR <= DE$fdr & keep, called_store[[key]]))
      stop("Recomputed calls differ from 04_methods_de.R's: ", key)
    r <- which(tab$tested & keep)
    cells[[key]] <- data.frame(gene_index = r, PValue = tab$PValue[r], logFC = tab$logFC[r], FDR = tab$FDR[r])
  }
  # mm: scenario-truth scoring from the same fit vs the stored mm_truth rows.
  if (ME$set == "mm") {
    st <- read.csv(sprintf("results/04b_de/mm_truth/seed%d/scores_by_type.csv", ME$seed), stringsAsFactors = FALSE)
    for (key in names(called_store)) {
      p <- strsplit(key, " ")[[1]]; sc <- p[1]; m <- p[2]; ct <- paste(p[-(1:2)], collapse = " ")
      if (SIM$scenarios$family[scenario_index(sc)] != "mm") next
      cx <- scenario_truth_classes(plan, sh, SIM$scenarios$w_cell[scenario_index(sc)])[[ct]]
      called <- called_store[[key]]; logfc <- de_cache[[paste(sc, if (m %in% POST_DE) "none" else m, ct)]]$table$logFC
      sgn <- ifelse(cx$pl$direction == "up", 1, -1)
      rec <- called[cx$pl$gene_index] & sign(logfc[cx$pl$gene_index]) == sgn
      wrong <- called[cx$pl$gene_index] & sign(logfc[cx$pl$gene_index]) == -sgn
      isB <- cx$cl$class == "B"
      got <- c(calls = sum(called), B_FP = sum(called & isB), B_FP_noHb = sum(called & isB & !cx$cl$hb),
               A_recovered = sum(rec[cx$pl$class == "A"]), C_recovered = sum(rec[cx$pl$class == "C"]),
               wrong_direction = sum(wrong), false_calls = length(setdiff(which(called), cx$pl$gene_index)) + sum(wrong),
               P_other_recovered = sum(rec[cx$pl$class == "planted_other"]))
      ref <- st[st$scenario == sc & st$method == m & st$celltype == ct, names(got)]
      if (nrow(ref) != 1 || !all(unlist(ref) == got)) stop("Truth-set scoring differs from the stored mm_truth row: ", key)
    }
  }
  save_atomic(list(set = ME$set, seed = ME$seed, cells = cells, failures = fails, settings = S$env),
              file.path(ME$vec_dir, sprintf("%s_seed%d.rds", ME$set, ME$seed)))
  cat(sprintf("Refit %s seed %d: scores_by_type.csv md5-identical to %s; %d cells stored%s.\n", ME$set, ME$seed, stored_f,
              length(cells), if (ME$set == "mm") "; truth-set scoring equals stored mm_truth" else ""))
  quit(save = "no")
}

if (ME$mode != "analyse") stop("MODE must be refit or analyse.")
source("analysis/sim_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
sets <- strsplit(Sys.getenv("SETS", paste(names(SETS), collapse = ",")), ",")[[1]]
seeds <- as.integer(strsplit(Sys.getenv("SEEDS", "1,2,3,4,5"), ",")[[1]])
sh <- readRDS(shared_file())
EXCLUDE <- data.frame(seed = 4L, scenario = "mm_w0.25_c6_f0.10")

# One cell: ranked genes -> per target prefix and recovery.
score_cell <- function(g, pl) {
  g <- g[order(g$PValue), ]
  sgn <- ifelse(pl$direction == "up", 1, -1)[match(g$gene_index, pl$gene_index)]   # NA = not planted
  false <- is.na(sgn) | (!is.na(sgn) & sign(g$logFC) == -sgn)
  ok_A <- !is.na(sgn) & sign(g$logFC) == sgn & pl$class[match(g$gene_index, pl$gene_index)] %in% "A"
  ok_C <- !is.na(sgn) & sign(g$logFC) == sgn & pl$class[match(g$gene_index, pl$gene_index)] %in% "C"
  ends <- which(c(diff(g$PValue) != 0, TRUE))                       # block ends (ties = one block)
  n <- ends; fdp <- cumsum(false)[ends] / n
  do.call(rbind, lapply(ME$targets, function(t) {
    i <- if (any(fdp <= t)) max(which(fdp <= t)) else NA
    if (is.na(i)) return(data.frame(target = t, attainable = FALSE, prefix_n = NA, bh_fdr_end = NA,
                                    A_rec = NA, C_rec = NA))
    k <- n[i]
    data.frame(target = t, attainable = TRUE, prefix_n = k, bh_fdr_end = max(g$FDR[seq_len(k)]),
               A_rec = sum(ok_A[seq_len(k)]), C_rec = sum(ok_C[seq_len(k)]))
  }))
}

rows <- list(); fails_all <- list()
for (st in sets) for (k in seeds) {
  f <- file.path(ME$vec_dir, sprintf("%s_seed%d.rds", st, k))
  if (!file.exists(f)) stop("Missing ", f, "; run MODE=refit SET=", st, " SEED=", k, " first.")
  v <- readRDS(f)
  plan <- readRDS(plan_file(k))
  if (nrow(v$failures)) fails_all[[length(fails_all) + 1]] <- cbind(set = st, v$failures)
  truth_cache <- list()
  for (key in names(v$cells)) {
    p <- strsplit(key, " ")[[1]]; sc <- p[1]; m <- p[2]; ct <- paste(p[-(1:2)], collapse = " ")
    is_mm <- SIM$scenarios$family[scenario_index(sc)] == "mm"
    for (cs in c("plan", if (st == "mm" && is_mm) "truth")) {
      pl <- if (cs == "plan") plan$planted[plan$planted$celltype == ct, ] else {
        if (is.null(truth_cache[[sc]])) truth_cache[[sc]] <- scenario_truth_classes(plan, sh, SIM$scenarios$w_cell[scenario_index(sc)])
        truth_cache[[sc]][[ct]]$pl
      }
      r <- score_cell(v$cells[[key]], pl)
      rows[[length(rows) + 1]] <- cbind(data.frame(set = st, seed = k, scenario = sc, method = m, celltype = ct, class_set = cs,
                                                   A_size = sum(pl$class == "A"), C_size = sum(pl$class == "C")), r)
    }
  }
}
cells <- do.call(rbind, rows)
dir.create(ME$out, recursive = TRUE, showWarnings = FALSE)
save_atomic(cells, file.path(ME$out, "cells.csv"), write.csv, row.names = FALSE)

# Pooled over the 4 types, only when all 4 attain.
key_cols <- c("set", "seed", "scenario", "method", "class_set", "target")
pooled <- do.call(rbind, lapply(split(cells, cells[key_cols], drop = TRUE), function(x) {
  k_att <- sum(x$attainable)
  all4 <- nrow(x) == 4 && k_att == 4
  cbind(x[1, key_cols], types = nrow(x), types_attained = k_att,
        status = if (all4) "attained" else sprintf("unattainable (%d of 4 types)", k_att),
        A_recovery = if (all4) sum(x$A_rec) / sum(x$A_size) else NA, C_recovery = if (all4) sum(x$C_rec) / sum(x$C_size) else NA,
        prefix_n = if (all4) sum(x$prefix_n) else NA)
}))
save_atomic(pooled, file.path(ME$out, "pooled.csv"), write.csv, row.names = FALSE)

# Paired within-seed differences (pooled recovery), all pairs per seed; summary vs None.
pair_cols <- setdiff(key_cols, "method")
pw <- do.call(rbind, lapply(split(pooled, pooled[pair_cols], drop = TRUE), function(x) {
  x <- x[x$status == "attained", ]
  if (nrow(x) < 2) return(NULL)
  ij <- t(combn(nrow(x), 2))
  cbind(x[ij[, 1], pair_cols], method = x$method[ij[, 1]], vs = x$method[ij[, 2]],
        dA = x$A_recovery[ij[, 1]] - x$A_recovery[ij[, 2]], dC = x$C_recovery[ij[, 1]] - x$C_recovery[ij[, 2]])
}))
pw <- rbind(pw, transform(pw, method = vs, vs = method, dA = -dA, dC = -dC))
save_atomic(pw, file.path(ME$out, "pairwise.csv"), write.csv, row.names = FALSE)
summ <- function(d) {
  d <- d[d$vs == "none", ]
  if (!nrow(d)) return(data.frame())
  do.call(rbind, lapply(split(d, d[c("set", "scenario", "method", "class_set", "target")], drop = TRUE), function(x)
    cbind(x[1, c("set", "scenario", "method", "class_set", "target")], n = nrow(x),
          dA_mean = mean(x$dA), dA_min = min(x$dA), dA_max = max(x$dA),
          dC_mean = mean(x$dC), dC_min = min(x$dC), dC_max = max(x$dC))))
}
robust <- !(pw$seed %in% EXCLUDE$seed & pw$scenario %in% EXCLUDE$scenario)
dvn <- rbind(cbind(version = "primary", summ(pw)), cbind(version = "robust", summ(pw[robust, ])))
save_atomic(dvn, file.path(ME$out, "diff_vs_none.csv"), write.csv, row.names = FALSE)
un <- aggregate(data.frame(cells = 1L, unattainable = as.integer(!cells$attainable)), cells[c("set", "target")], sum)
txt <- c(sprintf("# E matched-error recovery (exploratory, post hoc; %s UTC)", format(Sys.time(), tz = "UTC")),
         sprintf("Sets %s; seeds %s; %d cell x class-set x target rows", paste(sets, collapse = ", "), paste(seeds, collapse = ","), nrow(cells)),
         "", "## Unattainable cells (per type) by set and target", capture.output(print(un, row.names = FALSE)),
         "", "## Failed method x scenario x seed (no value)",
         if (length(fails_all)) capture.output(print(do.call(rbind, fails_all)[, c("set", "seed", "scenario", "method")], row.names = FALSE)) else "  none",
         "", "Done.")
save_atomic(txt, file.path(ME$out, "summary.txt"), writeLines)
cat(txt, sep = "\n")
