# 04_recovery.R
# Phase 4, Step 4.4, uncontaminated recovery (docs/phase4_design.md v4,
# section 9, order of work step 3): f = 0 with planted DE, method "none",
# 5 seeds x 4 tested types = 20 DE runs, primary model ~ stage + batch +
# group, each seed with its own split and group B side (plan).
#
# Two modes, one R process each:
#   SEED=<k> SAMPLE=<N>: load seed k's f = 0 data for sample N with
#     load_sim_sample(k, "f0", N) (planted cells; no added soup), build
#     the pseudo-bulk per tested type with pb_sample(), and require it to
#     differ from the native pseudo-bulk (shared.rds) only in the genes
#     thinned in this sample (seed k's planted genes of the thinned
#     direction for the sample's group, in that type), never upwards.
#     Writes data/intermediate/04_recovery/seed<k>/pb_sample<N>.rds.
#   SAMPLE=de (all 5 seeds; needs the 55 pseudo-bulk files): DE and
#     scoring. Writes results/04_recovery/ (runs.csv, recovery.csv,
#     bias.csv, nonplanted_calls.csv, summary.txt) and
#     data/intermediate/04_recovery/de_tables.rds.
#
# Scoring (section 11). Per run (seed x type), genes at FDR <= 0.05:
#   - planted gene recovered: called with the planted sign (up in B:
#     logFC > 0); called with the opposite sign: "wrong direction";
#     filtered by filterByExpr: not found (all planted genes stay in the
#     denominator);
#   - false discoveries = calls among non-planted genes + wrong-direction
#     calls; observed FDP = false discoveries / all calls (0 if none);
#   - logFC bias along the planted direction = sign(planted) x (measured
#     logFC - planted signed log2FC), planted signed log2FC = +|log2FC| up
#     in B, -|log2FC| down; shrinkage toward zero is negative for both
#     directions instead of cancelling. Over all TESTED planted genes
#     (called or not, so it is not inflated by selecting the significant
#     ones), pooled and per direction; also over recovered genes only;
#   - non-planted calls by class (B, C-pool not planted, other null) and
#     Hb (wide flag).
#
# Pass criteria (agreed 2026-10-04; design section 9). 1, 2, 4 and 5 are
# correctness checks; 3 is power.
#   1. FDP: mean observed FDP over the 20 runs <= 0.05 (PASS); 0.05-0.08
#      REVIEW; > 0.08 FAIL. Per-run FDPs and the pooled FDP (total false /
#      total calls over the 20 runs) are reported; the mean is the
#      criterion.
#   2. Recovery rises with |log2FC|: per type, pooled over seeds, classes
#      and directions, recovery at 0.5 < 1 < 2 (PASS if strictly
#      increasing in every type). Low recovery at 0.5 is expected.
#   3. Recovery at |log2FC| = 2 (power, not correctness): per type, pooled
#      over seeds, >= 0.80 PASS; otherwise REVIEW, with the note "power,
#      not correctness: the benchmark may be underpowered; revisit the
#      fold-change levels". Never FAIL.
#   4. logFC close to planted: per type x |log2FC| level (pooled over
#      seeds, classes, directions), |median directional bias| over tested
#      planted genes <= 0.10 log2 units PASS; 0.10-0.20 REVIEW; > 0.20
#      FAIL. Per direction reported; spread (SD, IQR) reported, no
#      threshold.
#   5. Wrong-direction calls: reported; any is REVIEW.
#   Overall: FAIL if any FAIL, else REVIEW if any REVIEW, else PASS.
#
#   docker run --rm --name ambient-rec --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -e SEED=2 -e SAMPLE=16 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/04_recovery.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
check_root()
int_dir <- "data/intermediate/04_recovery"
res_dir <- "results/04_recovery"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
pb_file <- function(k, s) file.path(int_dir, sprintf("seed%d", k), sprintf("pb_sample%d.rds", s))
sh <- readRDS(shared_file())
arg <- Sys.getenv("SAMPLE")
t0 <- Sys.time()
secs <- function() round(as.numeric(difftime(Sys.time(), t0, units = "secs")))

# ---- Per-sample pseudo-bulk ------------------------------------------------------
if (arg != "de") {
  k <- as.integer(Sys.getenv("SEED"))
  s <- as.integer(arg)
  if (is.na(k) || is.na(s) || !(s %in% SIM$samples)) stop("Set SEED and SAMPLE (a sample id), or SAMPLE=de.")
  plan <- readRDS(plan_file(k))
  d <- load_sim_sample(k, "f0", s)
  pb <- pb_sample(d$cells, d$cell_meta)
  thin_dir <- if (s %in% plan$group_B) "down" else "up"
  for (ct in SIM$tested) {
    native <- sh$types[[ct]]$pb[, as.character(s)]
    diff <- pb[, ct] - native
    thinned <- plan$planted$gene_index[plan$planted$celltype == ct & plan$planted$direction == thin_dir]
    if (any(diff > 0)) stop("Pseudo-bulk above native, sample ", s, ", ", ct)
    if (any(diff[-thinned] != 0)) stop("Pseudo-bulk changed outside the thinned genes, sample ", s, ", ", ct)
  }
  dir.create(dirname(pb_file(k, s)), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(seed = k, sample = s, pb = pb), pb_file(k, s))
  cat(sprintf("Seed %d, sample %d (thinned %s): pseudo-bulk differs from native only in thinned genes, never up; %d s\nDone.\n",
              k, s, thin_dir, secs()))
  quit(save = "no")
}

# ---- DE and scoring -------------------------------------------------------------
seeds <- seq_len(SIM$n_seeds)
missing <- unlist(lapply(seeds, function(k) {
  f <- vapply(SIM$samples, function(s) pb_file(k, s), "")
  f[!file.exists(f)]
}))
if (length(missing)) stop("Missing pseudo-bulk files: ", paste(missing, collapse = ", "))
genes <- sh$genes
lvl <- sort(unique(SIM$lfc))

runs <- list(); pl_rows <- list(); np_calls <- list(); tables <- list()
for (k in seeds) {
  plan <- readRDS(plan_file(k))
  pbs <- lapply(SIM$samples, function(s) readRDS(pb_file(k, s))$pb)
  cd <- de_coldata(SIM$samples, sh$meta, plan$group_B)
  for (ct in SIM$tested) {
    pb <- vapply(pbs, function(x) x[, ct], numeric(nrow(genes)))
    colnames(pb) <- as.character(SIM$samples)
    r <- de_pseudobulk(pb, cd)
    tab <- r$table
    tables[[sprintf("seed%d|%s", k, ct)]] <- tab
    cl <- plan$classes[[ct]]
    pl <- plan$planted[plan$planted$celltype == ct, ]
    planted_signed <- ifelse(pl$direction == "up", 1, -1) * pl$abs_log2fc
    t_pl <- tab[pl$gene_index, ]
    called <- t_pl$tested & t_pl$FDR <= DE$fdr
    right_sign <- sign(t_pl$logFC) == sign(planted_signed)
    pl_rows[[length(pl_rows) + 1]] <- data.frame(
      seed = k, celltype = ct, gene_index = pl$gene_index, symbol = pl$symbol, class = pl$class,
      direction = pl$direction, abs_log2fc = pl$abs_log2fc, planted_log2fc = planted_signed,
      tested = t_pl$tested, logFC = t_pl$logFC, FDR = t_pl$FDR,
      recovered = called & right_sign %in% TRUE, wrong_direction = called & right_sign %in% FALSE,
      bias = sign(planted_signed) * (t_pl$logFC - planted_signed), stringsAsFactors = FALSE)
    all_called <- which(tab$tested & tab$FDR <= DE$fdr)
    np <- setdiff(all_called, pl$gene_index)
    n_wrong <- sum(called & right_sign %in% FALSE)
    n_false <- length(np) + n_wrong
    if (length(np)) np_calls[[length(np_calls) + 1]] <- data.frame(
      seed = k, celltype = ct, gene_index = np, symbol = genes$symbol[np], class = cl$class[np],
      hb = cl$hb[np], r = cl$r[np], logFC = tab$logFC[np], FDR = tab$FDR[np], stringsAsFactors = FALSE)
    runs[[length(runs) + 1]] <- data.frame(
      seed = k, celltype = ct, group_B = paste(sort(plan$group_B), collapse = ","),
      n_tested = sum(tab$tested), df_residual = paste(r$df_residual, collapse = ","),
      planted = nrow(pl), planted_filtered = sum(!t_pl$tested), calls = length(all_called),
      recovered = sum(called & right_sign %in% TRUE), wrong_direction = n_wrong,
      nonplanted_calls = length(np), nonplanted_B = sum(cl$class[np] == "B"),
      nonplanted_Cpool = sum(cl$class[np] == "Cpool_unplanted"), nonplanted_null = sum(cl$class[np] == "null"),
      FDP = if (length(all_called)) n_false / length(all_called) else 0, stringsAsFactors = FALSE)
  }
}
runs <- do.call(rbind, runs)
pl_all <- do.call(rbind, pl_rows)
np_all <- if (length(np_calls)) do.call(rbind, np_calls) else
  data.frame(seed = integer(), celltype = character(), gene_index = integer(), symbol = character(),
             class = character(), hb = logical(), r = numeric(), logFC = numeric(), FDR = numeric())
saveRDS(list(tables = tables, planted = pl_all), file.path(int_dir, "de_tables.rds"))

# Recovery and bias tables.
agg_rec <- function(by) {
  d <- pl_all[, by, drop = FALSE]
  d$n <- 1
  d$recovered <- as.numeric(pl_all$recovered)
  d$wrong <- as.numeric(pl_all$wrong_direction)
  d$filtered <- as.numeric(!pl_all$tested)
  a <- aggregate(cbind(n, recovered, wrong, filtered) ~ ., data = d, FUN = sum)
  a$recovery <- round(a$recovered / a$n, 3)
  a
}
rec_detail <- agg_rec(c("celltype", "class", "direction", "abs_log2fc"))
rec_type_lfc <- agg_rec(c("celltype", "abs_log2fc"))
rec_class_lfc <- agg_rec(c("class", "abs_log2fc"))
rec_dir_lfc <- agg_rec(c("direction", "abs_log2fc"))
write.csv(rec_detail, file.path(res_dir, "recovery.csv"), row.names = FALSE)

bias_stats <- function(x) c(n = length(x), median = median(x), mean = mean(x), sd = sd(x),
                            q25 = unname(quantile(x, 0.25)), q75 = unname(quantile(x, 0.75)))
bias_tab <- function(d, by) {
  sp <- split(d$bias, d[, by, drop = FALSE], drop = TRUE)
  out <- do.call(rbind, lapply(names(sp), function(n) data.frame(group = n, t(round(bias_stats(sp[[n]]), 3)))))
  out
}
tested_pl <- pl_all[pl_all$tested, ]
bias_type_lfc <- bias_tab(tested_pl, c("celltype", "abs_log2fc"))
bias_type_dir_lfc <- bias_tab(tested_pl, c("celltype", "direction", "abs_log2fc"))
bias_dir_lfc <- bias_tab(tested_pl, c("direction", "abs_log2fc"))
bias_detail <- bias_tab(tested_pl, c("celltype", "class", "direction", "abs_log2fc"))
bias_recovered <- bias_tab(pl_all[pl_all$recovered, ], c("abs_log2fc"))
write.csv(bias_detail, file.path(res_dir, "bias.csv"), row.names = FALSE)
write.csv(runs, file.path(res_dir, "runs.csv"), row.names = FALSE)
write.csv(np_all, file.path(res_dir, "nonplanted_calls.csv"), row.names = FALSE)

# Criteria.
grade <- function(x, pass, review) if (x <= pass) "PASS" else if (x <= review) "REVIEW" else "FAIL"
mean_fdp <- mean(runs$FDP)
pooled_fdp <- (sum(runs$nonplanted_calls) + sum(runs$wrong_direction)) / max(sum(runs$calls), 1)
c1 <- grade(mean_fdp, 0.05, 0.08)
mono <- vapply(SIM$tested, function(ct) {
  x <- rec_type_lfc[rec_type_lfc$celltype == ct, ]
  x <- x[order(x$abs_log2fc), ]
  all(diff(x$recovery) > 0)
}, TRUE)
c2 <- if (all(mono)) "PASS" else "FAIL"
rec2 <- setNames(rec_type_lfc$recovery[rec_type_lfc$abs_log2fc == max(lvl)],
                 rec_type_lfc$celltype[rec_type_lfc$abs_log2fc == max(lvl)])
c3 <- if (all(rec2 >= 0.80)) "PASS" else "REVIEW"
max_abs_med <- max(abs(bias_type_lfc$median))
c4 <- grade(max_abs_med, 0.10, 0.20)
n_wrong <- sum(pl_all$wrong_direction)
c5 <- if (n_wrong == 0) "PASS" else "REVIEW"
verdicts <- c(c1, c2, c3, c4, c5)
overall <- if (any(verdicts == "FAIL")) "FAIL" else if (any(verdicts == "REVIEW")) "REVIEW" else "PASS"

pr <- function(x) capture.output(print(x, row.names = FALSE))
txt <- c(sprintf("# Uncontaminated recovery (f = 0, planted DE, method none), %s UTC", format(Sys.time(), tz = "UTC")),
         sprintf("Model %s; edgeR QL, legacy = %s, robust = %s; FDR <= %.2f; 5 seeds x 4 types",
                 deparse(DE$formula_primary), DE$legacy, DE$robust, DE$fdr), "",
         "## Runs", pr(runs), "",
         "## Recovery by type and |log2FC| (pooled over seeds, classes, directions)", pr(rec_type_lfc), "",
         "## Recovery by class and |log2FC|", pr(rec_class_lfc), "",
         "## Recovery by direction and |log2FC|", pr(rec_dir_lfc), "",
         "## Recovery by type, class, direction, |log2FC| (also recovery.csv)", pr(rec_detail), "",
         "## Directional logFC bias, sign(planted) x (measured - planted); negative = shrinkage toward 0",
         "## over tested planted genes, by type and |log2FC| (pooled over directions; criterion 4)", pr(bias_type_lfc), "",
         "## Directional bias by type, direction, |log2FC|", pr(bias_type_dir_lfc), "",
         "## Directional bias by direction and |log2FC| (all types)", pr(bias_dir_lfc), "",
         "## Directional bias by type, class, direction, |log2FC| (also bias.csv)", pr(bias_detail), "",
         "## Directional bias over recovered genes only (selection inflates |logFC|), by |log2FC|", pr(bias_recovered), "",
         "## Calls among non-planted genes",
         sprintf("  total %d: class B %d, C-pool not planted %d, other null %d; Hb %d",
                 nrow(np_all), sum(np_all$class == "B"), sum(np_all$class == "Cpool_unplanted"),
                 sum(np_all$class == "null"), sum(np_all$hb)),
         if (nrow(np_all)) pr(np_all[order(np_all$seed, np_all$celltype, np_all$FDR), ]) else "  none", "",
         "## Criteria",
         sprintf("  1. mean observed FDP over %d runs: %.4f (per run %.3f-%.3f; pooled %.4f = %d false / %d calls) -> %s (<= 0.05 pass, <= 0.08 review)",
                 nrow(runs), mean_fdp, min(runs$FDP), max(runs$FDP), pooled_fdp,
                 sum(runs$nonplanted_calls) + sum(runs$wrong_direction), sum(runs$calls), c1),
         sprintf("  2. recovery strictly increasing 0.5 < 1 < 2 in every type: %s -> %s",
                 paste(names(mono), mono, sep = " ", collapse = "; "), c2),
         sprintf("  3. recovery at |log2FC| = 2 per type: %s -> %s (>= 0.80 pass, else review)%s",
                 paste(names(rec2), rec2, collapse = "; "), c3,
                 if (c3 == "REVIEW") "; power, not correctness: the benchmark may be underpowered; revisit the fold-change levels" else ""),
         sprintf("  4. max |median directional bias| over type x |log2FC|: %.3f -> %s (<= 0.10 pass, <= 0.20 review)", max_abs_med, c4),
         sprintf("  5. wrong-direction calls: %d -> %s", n_wrong, c5), "",
         sprintf("Correctness (1, 2, 4, 5): %s; power (3): %s", 
                 if (any(verdicts[-3] == "FAIL")) "FAIL" else if (any(verdicts[-3] == "REVIEW")) "REVIEW" else "PASS", c3),
         sprintf("Overall: %s. %d s", overall, secs()), "Done.")
writeLines(txt, file.path(res_dir, "summary.txt"))
cat(txt, sep = "\n")
