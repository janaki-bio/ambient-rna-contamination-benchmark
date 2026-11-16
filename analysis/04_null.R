# 04_null.R
# Phase 4, Step 4.4, the null scenario (docs/phase4_design.md v4, section 9,
# order of work step 2): native data (no planting, no added soup), method
# "none", 10 splits x 4 tested types = 40 DE runs, primary model
# ~ stage + batch + group.
#
# Two modes, one R process each:
#   SAMPLE=<N> (each of the 11 samples): load the native (base) data with
#     load_sim_sample(scenario = "null"), build the sample's pseudo-bulk per
#     tested type with pb_sample(), and require it to equal the pseudo-bulk
#     stored by 04_sim_prepare.R (shared.rds), which was built separately.
#     Writes data/intermediate/04_null/pb_sample<N>.rds.
#   SAMPLE=de: the 40 DE runs from the 11 pseudo-bulks, the pass rule and
#     the p-value histograms.
#
# The 10 null splits: the first 10 of the seeded permutation of the 36
# batch-balanced splits that 04_sim_plan.R uses (set.seed(SIM$base_seed);
# sample(36)), so null splits 1-5 are seeds 1-5's splits (checked against
# the stored plans). Group B side: splits 1-5 as in the seed plans (B on
# the 6-sample side in 1, 2, 5); splits 6-10 put B on the 6-sample side in
# 2 of 5, drawn with RNG seed SIM$base_seed + 11 (recorded), so 5 of 10
# overall. Under the null the side only flips the sign of logFC: p-values
# and calls do not depend on it.
#
# Pool 24 (33, 34, 35) always splits 2 : 1. Per run the "pool-24-heavy"
# group (the one with two of them) is recorded, with whether it is group
# B. Because the test is symmetric in the labels, the meaningful check is
# the direction of any call relative to the pool-24-heavy group (native
# ambient RNA is ~10-40x higher in pool 24), and whether called genes are
# ambient-enriched: r_native = pooled native soup / p_T (soup = all 11
# samples' empty-droplet peak profiles, summed).
#
# Pass rule (section 9): runs with any call at FDR <= 0.05, out of 40:
#   <= 2 PASS; 3-4 REVIEW (not a failure); >= 5 FAIL.
# Also p-value histograms per cell type, pooled over the 10 splits (runs
# within a type share data, so pooled histograms are descriptive).
# Every run is also checked against scran::pseudoBulkDGE() (same tested
# genes, max |PValue difference| < 1e-12) and must have 6 residual df.
# The 40 runs share samples and are not independent: summary.txt also
# reports how often each called gene recurs across runs and, for genes
# called in >= 2 runs, samples always on the gene's higher (or lower) side
# and the most deviant sample per type (descriptive; pass rule unchanged).
#
# Outputs: results/04_null/runs.csv, calls.csv, pvalue_hist.png,
# summary.txt; data/intermediate/04_null/de_tables.rds (all 40 full tables).
#
# Run from the project root (bash scripts/run_steps.sh with one line per
# sample, then one for SAMPLE=de), or per step:
#   docker run --rm --name ambient-null --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache -e SAMPLE=16 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/04_null.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
check_root()
int_dir <- "data/intermediate/04_null"
res_dir <- "results/04_null"
dir.create(int_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
pb_file <- function(s) file.path(int_dir, sprintf("pb_sample%d.rds", s))
sh <- readRDS(shared_file())
arg <- Sys.getenv("SAMPLE")
t0 <- Sys.time()
secs <- function() round(as.numeric(difftime(Sys.time(), t0, units = "secs")))

# ---- Per-sample pseudo-bulk ------------------------------------------------------
if (arg != "de") {
  s <- as.integer(arg)
  if (is.na(s) || !(s %in% SIM$samples)) stop("Set SAMPLE to a sample id or 'de'.")
  d <- load_sim_sample(NA, "null", s)
  pb <- pb_sample(d$cells, d$cell_meta)
  stored <- vapply(SIM$tested, function(ct) as.numeric(sh$types[[ct]]$pb[, as.character(s)]), numeric(nrow(pb)))
  if (!isTRUE(all(pb == stored))) stop("Pseudo-bulk differs from shared.rds for sample ", s)
  n_cells <- vapply(SIM$tested, function(ct) sum(d$cell_meta$clean & d$cell_meta$celltype == ct), 0)
  saveRDS(list(sample = s, pb = pb, n_cells = n_cells), pb_file(s))
  cat(sprintf("Sample %d: pseudo-bulk for %d types (clean cells %s) equals shared.rds; %d s\nDone.\n",
              s, ncol(pb), paste(n_cells, collapse = " / "), secs()))
  quit(save = "no")
}

# ---- DE: 10 splits x 4 tested types -------------------------------------------------
suppressPackageStartupMessages(library(scran))
missing <- SIM$samples[!file.exists(vapply(SIM$samples, pb_file, ""))]
if (length(missing)) stop("Missing pseudo-bulk for samples ", paste(missing, collapse = ", "))
pbs <- setNames(lapply(SIM$samples, function(s) readRDS(pb_file(s))), SIM$samples)
meta <- sh$meta
genes <- sh$genes
hb_wide <- grepl("^Hb[ab]-", genes$symbol) | grepl("^Hbq1[ab]$", genes$symbol)
soup_all <- Reduce(`+`, sh$soup_peak)
soup_all <- soup_all / sum(soup_all)
pool24 <- meta$sample[meta$pool == 24]

# Splits and sides.
set.seed(SIM$base_seed)
split_order <- sample(length(sh$splits))
null_side_seed <- SIM$base_seed + 11L
set.seed(null_side_seed)
six_null <- sort(sample(6:10, 2))
splits <- lapply(1:10, function(i) {
  side_y <- sh$splits[[split_order[i]]]
  side_6 <- if (length(side_y) == 6) side_y else setdiff(SIM$samples, side_y)
  if (i <= 5) {
    pl <- readRDS(plan_file(i))
    if (pl$split_index != split_order[i]) stop("Null split ", i, " differs from seed ", i, "'s plan")
    B <- pl$group_B
  } else {
    B <- if (i %in% six_null) side_6 else setdiff(SIM$samples, side_6)
  }
  heavy_is_B <- sum(pool24 %in% B) == 2
  list(split = i, split_index = split_order[i], group_B = sort(B), B_on_6 = length(B) == 6,
       heavy_is_B = heavy_is_B, heavy_size = if (heavy_is_B) length(B) else 11 - length(B))
})

runs <- list()
calls <- list()
tables <- list()
for (sp in splits) {
  cd <- de_coldata(SIM$samples, meta, sp$group_B)
  for (ct in SIM$tested) {
    pb <- vapply(pbs, function(x) x$pb[, ct], numeric(nrow(genes)))
    colnames(pb) <- as.character(SIM$samples)
    r <- de_pseudobulk(pb, cd)
    tab <- r$table
    # Same result as scran::pseudoBulkDGE() (legacy = FALSE default).
    pb_named <- pb
    rownames(pb_named) <- as.character(seq_len(nrow(pb)))
    ref <- pseudoBulkDGE(pb_named, col.data = cd, label = rep(ct, ncol(pb)), design = DE$formula_primary,
                         coef = "groupB", condition = cd$group, sorted = FALSE)[[1]]
    ref_p <- ref[as.character(seq_len(nrow(pb))), "PValue"]
    same_tested <- identical(!is.na(ref_p), tab$tested)
    max_dp <- max(abs(ref_p - tab$PValue), na.rm = TRUE)
    called <- which(tab$tested & tab$FDR <= DE$fdr)
    p_T <- sh$types[[ct]]$p_T
    r_nat <- ifelse(p_T > 0, soup_all / p_T, Inf)
    up_in_heavy <- if (sp$heavy_is_B) tab$logFC > 0 else tab$logFC < 0
    runs[[length(runs) + 1]] <- data.frame(
      split = sp$split, split_index = sp$split_index, celltype = ct,
      group_B = paste(sp$group_B, collapse = ","), B_on_6 = sp$B_on_6,
      pool24_heavy_is_B = sp$heavy_is_B, pool24_heavy_size = sp$heavy_size,
      n_tested = sum(tab$tested), n_filtered = length(r$filtered), df_residual = paste(r$df_residual, collapse = ","),
      n_calls = length(called), calls_up_in_pool24_heavy = sum(up_in_heavy[called]),
      calls_r_native_ge10 = sum(r_nat[called] >= 10), calls_hb = sum(hb_wide[called]),
      min_FDR = min(tab$FDR, na.rm = TRUE), min_PValue = min(tab$PValue, na.rm = TRUE),
      frac_p_lt_0.05 = mean(tab$PValue[tab$tested] < 0.05),
      pbdge_same_tested = same_tested, pbdge_max_abs_dp = signif(max_dp, 3),
      stringsAsFactors = FALSE)
    if (length(called)) {
      calls[[length(calls) + 1]] <- data.frame(
        split = sp$split, celltype = ct, gene_index = called, ensembl = genes$ensembl[called],
        symbol = genes$symbol[called], logFC = tab$logFC[called], PValue = tab$PValue[called],
        FDR = tab$FDR[called], up_in_pool24_heavy = up_in_heavy[called],
        pool24_heavy_is_B = sp$heavy_is_B, r_native = r_nat[called], hb = hb_wide[called])
    }
    tables[[sprintf("split%d|%s", sp$split, ct)]] <- tab
  }
}
runs <- do.call(rbind, runs)
calls <- if (length(calls)) do.call(rbind, calls) else
  data.frame(split = integer(), celltype = character(), gene_index = integer(), ensembl = character(),
             symbol = character(), logFC = numeric(), PValue = numeric(), FDR = numeric(),
             up_in_pool24_heavy = logical(), pool24_heavy_is_B = logical(), r_native = numeric(), hb = logical())
write.csv(runs, file.path(res_dir, "runs.csv"), row.names = FALSE)
write.csv(calls, file.path(res_dir, "calls.csv"), row.names = FALSE)
saveRDS(list(splits = splits, null_side_seed = null_side_seed, tables = tables, genes = genes),
        file.path(int_dir, "de_tables.rds"))

# Integrity: every run matches pseudoBulkDGE and has 6 residual df.
integrity_ok <- all(runs$pbdge_same_tested) && all(runs$pbdge_max_abs_dp < 1e-12) && all(runs$df_residual == "6")

# Pass rule.
n_any <- sum(runs$n_calls > 0)
verdict <- if (n_any <= 2) "PASS" else if (n_any <= 4) "REVIEW" else "FAIL"

# P-value histograms per cell type, pooled over the 10 splits.
png(file.path(res_dir, "pvalue_hist.png"), width = 1600, height = 1200, res = 150)
op <- par(mfrow = c(2, 2))
hist_txt <- c()
for (ct in SIM$tested) {
  p <- unlist(lapply(tables[grepl(paste0("\\|", ct, "$"), names(tables))], function(t) t$PValue[t$tested]))
  h <- hist(p, breaks = seq(0, 1, 0.05), main = sprintf("%s (10 splits, %d p-values)", ct, length(p)),
            xlab = "p-value", col = "grey80", border = "white")
  abline(h = length(p) / 20, lty = 2)
  hist_txt <- c(hist_txt, sprintf("  %-20s n = %6d; first bin (p < 0.05) %.3f of p-values (uniform 0.050); bins min/max relative to uniform %.2f / %.2f",
                                  ct, length(p), h$counts[1] / length(p),
                                  min(h$counts) / (length(p) / 20), max(h$counts) / (length(p) / 20)))
}
par(op)
dev.off()

sp_tab <- do.call(rbind, lapply(splits, function(x) data.frame(split = x$split, split_index = x$split_index,
  group_B = paste(x$group_B, collapse = ","), B_on_6 = x$B_on_6, pool24_heavy_is_B = x$heavy_is_B)))
txt <- c(sprintf("# Null scenario (native data, method none), %s UTC", format(Sys.time(), tz = "UTC")),
         sprintf("Model %s; edgeR QL, legacy = %s, robust = %s; FDR <= %.2f", deparse(DE$formula_primary),
                 DE$legacy, DE$robust, DE$fdr),
         sprintf("Splits: first 10 of the seeded permutation; 1-5 = seeds 1-5; sides for 6-10 from RNG seed %d (B on the 6-sample side in splits %s)",
                 null_side_seed, paste(six_null, collapse = ", ")),
         capture.output(print(sp_tab, row.names = FALSE)), "",
         "## Runs", capture.output(print(runs[, c("split", "celltype", "pool24_heavy_is_B", "n_tested", "n_filtered",
                                                 "df_residual", "n_calls", "calls_up_in_pool24_heavy",
                                                 "calls_r_native_ge10", "min_FDR", "frac_p_lt_0.05",
                                                 "pbdge_max_abs_dp")], row.names = FALSE)), "",
         "## Integrity",
         sprintf("  same tested genes as pseudoBulkDGE in all runs: %s; max |PValue diff| %.3g; residual df all 6: %s -> %s",
                 all(runs$pbdge_same_tested), max(runs$pbdge_max_abs_dp), all(runs$df_residual == "6"),
                 if (integrity_ok) "OK" else "FAIL"), "",
         "## Pass rule (any call at FDR <= 0.05; <= 2 of 40 pass, 3-4 review, >= 5 fail)",
         sprintf("  runs with any call: %d of %d -> %s", n_any, nrow(runs), verdict),
         sprintf("  by pool 24 allocation: heavy group is B in %d runs (%d with calls), A in %d runs (%d with calls)",
                 sum(runs$pool24_heavy_is_B), sum(runs$pool24_heavy_is_B & runs$n_calls > 0),
                 sum(!runs$pool24_heavy_is_B), sum(!runs$pool24_heavy_is_B & runs$n_calls > 0)),
         sprintf("  calls: %d in total; up in the pool-24-heavy group %d; r_native >= 10: %d; Hb: %d",
                 nrow(calls), sum(calls$up_in_pool24_heavy), sum(calls$r_native >= 10), sum(calls$hb)), "",
         "## P-value histograms (results/04_null/pvalue_hist.png), pooled over splits",
         hist_txt, "")
if (nrow(calls)) txt <- c(txt, "## Calls", capture.output(print(calls, row.names = FALSE)), "")

# Recurrence. The 40 runs share samples, so they are not independent: a
# gene called in several runs may reflect one sample rather than the
# split. Per called gene: the number of runs (split x type) calling it;
# for genes called in >= 2 runs, the samples that are on the gene's
# higher side in every one of its calls ("always up") or on the lower side
# in every call ("always down"), and, per cell type, the sample whose
# log2 CPM deviates most from the other samples' median (deviation in
# log2 units and in MADs of the others). Descriptive; the pass rule is
# unchanged.
rec_txt <- "  no calls"
if (nrow(calls)) {
  sp_B <- setNames(lapply(splits, `[[`, "group_B"), vapply(splits, `[[`, 0, "split"))
  n_runs <- table(calls$gene_index)
  rec_txt <- c(sprintf("  called genes: %d; called in 1 run: %d; in >= 2 runs: %d (max %d runs)",
                       length(n_runs), sum(n_runs == 1), sum(n_runs >= 2), max(n_runs)))
  for (g in as.integer(names(n_runs)[n_runs >= 2])) {
    cg <- calls[calls$gene_index == g, ]
    up_sets <- lapply(seq_len(nrow(cg)), function(i) {
      B <- sp_B[[as.character(cg$split[i])]]
      if (cg$logFC[i] > 0) B else setdiff(SIM$samples, B)
    })
    always_up <- Reduce(intersect, up_sets)
    always_down <- Reduce(intersect, lapply(up_sets, function(u) setdiff(SIM$samples, u)))
    outl <- vapply(unique(cg$celltype), function(ct) {
      pb <- vapply(pbs, function(x) x$pb[, ct], numeric(nrow(genes)))
      lc <- log2((pb[g, ] + 0.5) / (colSums(pb) + 1) * 1e6)
      dev <- vapply(seq_along(lc), function(j) {
        o <- lc[-j]
        c((lc[j] - median(o)), (lc[j] - median(o)) / max(mad(o), 1e-8))
      }, numeric(2))
      j <- which.max(abs(dev[1, ]))
      sprintf("%s: sample %s %+.2f log2 (%+.1f MAD)", ct, SIM$samples[j], dev[1, j], dev[2, j])
    }, "")
    rec_txt <- c(rec_txt,
      sprintf("  %s (%s): %d runs [%s]; always up: %s; always down: %s; r_native %s; Hb %s",
              genes$symbol[g], genes$ensembl[g], nrow(cg),
              paste(sprintf("s%d/%s %s", cg$split, substr(cg$celltype, 1, 4), ifelse(cg$logFC > 0, "B+", "B-")), collapse = ", "),
              if (length(always_up)) paste(always_up, collapse = ",") else "none",
              if (length(always_down)) paste(always_down, collapse = ",") else "none",
              paste(sprintf("%.1f", tapply(cg$r_native, cg$celltype, `[`, 1)), collapse = "/"), hb_wide[g]),
      paste0("      most deviant sample per type: ", paste(outl, collapse = "; ")))
  }
}
txt <- c(txt, "## Recurrence of called genes across runs (runs share samples)", rec_txt, "")
txt <- c(txt, sprintf("Verdict: %s%s. %d s", verdict, if (integrity_ok) "" else " (INTEGRITY FAILED)", secs()), "Done.")
writeLines(txt, file.path(res_dir, "summary.txt"))
cat(txt, sep = "\n")
if (!integrity_ok) quit(save = "no", status = 1)
