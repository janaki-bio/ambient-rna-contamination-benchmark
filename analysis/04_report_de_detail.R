# 04_report_de_detail.R
# Phase 4, Step 4.7 (report data pack, 2026-10-07): per-gene DE detail for
# report sections 5b (OSCA filters' false calls by class) and 5h (Hb logFC
# per method). The grid saved only scores and planted genes, so this
# re-fits the SAME DE as analysis/04_methods_de.R on the SAME saved
# per-sample pseudo-bulks (data/intermediate/04_methods); no simulation or
# method is re-run. Post hoc, descriptive.
#
# SEED=<k>; scenarios f0 and the four c = 6 scenarios; DE methods none,
# osca_subtract, soupx_auto, soupx_hb, decontx (osca_filter / osca_control
# are the "none" DE with genes removed: their keep masks are stored).
# Kept rows per seed x scenario x method x type: genes tested with FDR <=
# 0.10, all Hb-flagged genes (10, wide flag) and all planted genes.
# Verification (stops if violated): per type, calls / B_FP / Cpool_FP /
# null_FP / false_calls at FDR 0.05 equal scores_by_type.csv for all seven
# methods, and logFC of every planted gene equals planted_genes.csv.
# Output: data/intermediate/04_report/de_detail_seed<k>.rds (not tracked).
#
#   docker run --rm --memory=10g --memory-swap=10g --user "$(id -u):$(id -g)" \
#     -e HOME=/tmp -e SEED=1 -v "$PWD":/home/rstudio/project \
#     -w /home/rstudio/project ambient-r:0.3 Rscript analysis/04_report_de_detail.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()

seed <- as.integer(Sys.getenv("SEED", "1"))
scenarios <- c("f0", "c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20")
DE_METHODS <- c("none", "osca_subtract", "soupx_auto", "soupx_hb", "decontx")
t0 <- Sys.time()
in_dir <- file.path("data/intermediate/04_methods", sprintf("seed%d", seed))
out_dir <- "data/intermediate/04_report"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sh <- readRDS(shared_file())
plan <- readRDS(plan_file(seed))
genes <- sh$genes
hb_idx <- hb_marker_index(genes$symbol)
samples <- SIM$samples
cd <- de_coldata(samples, sh$meta, plan$group_B)
ref_bt <- read.csv(file.path("results/04_methods", sprintf("seed%d", seed), "scores_by_type.csv"))
ref_pg <- read.csv(file.path("results/04_methods", sprintf("seed%d", seed), "planted_genes.csv"))

rows <- list()
for (sc in scenarios) {
  dat <- lapply(samples, function(s) readRDS(method_file(in_dir, sc, s, plan$group_B)$path))
  names(dat) <- as.character(samples)
  for (ct in SIM$tested) {
    pbm <- function(key) { x <- vapply(dat, function(y) y$pb[[key]][, ct], numeric(nrow(genes))); colnames(x) <- as.character(samples); x }
    amb <- vapply(dat, function(y) y$ambient_osca, numeric(nrow(genes)))
    pb_none <- pbm("none")
    keep_f <- osca_filter_keep(pb_none, amb)$keep
    keep_c <- osca_control_keep(pb_none, amb, hb_idx)$keep
    cl <- plan$classes[[ct]]
    pl <- plan$planted[plan$planted$celltype == ct, ]
    sgn <- ifelse(pl$direction == "up", 1, -1)
    for (m in DE_METHODS) {
      pb <- if (m == "osca_subtract") osca_subtract(pb_none, amb, hb_idx) else if (m == "none") pb_none else pbm(m)
      colnames(pb) <- as.character(samples)
      tab <- de_pseudobulk(pb, cd, formula = DE$formula_primary, legacy = FALSE)$table
      # Verification against the saved scores (this method, plus the two
      # post-DE filters from the "none" fit).
      for (mm in if (m == "none") c("none", "osca_filter", "osca_control") else m) {
        keep_m <- switch(mm, osca_filter = keep_f, osca_control = keep_c, rep(TRUE, nrow(genes)))
        called <- tab$tested & tab$FDR <= DE$fdr & keep_m
        wrong <- called[pl$gene_index] & sign(tab$logFC[pl$gene_index]) == -sgn
        np <- setdiff(which(called), pl$gene_index)
        got <- c(calls = sum(called), B_FP = sum(called & cl$class == "B"),
                 Cpool_FP = sum(called & cl$class == "Cpool_unplanted"),
                 null_FP = sum(called[np] & cl$class[np] == "null"),
                 false_calls = length(np) + sum(wrong, na.rm = TRUE))
        r <- ref_bt[ref_bt$scenario == sc & ref_bt$method == mm & ref_bt$celltype == ct, ]
        if (nrow(r) != 1 || !all(got == unlist(r[names(got)])))
          stop("Mismatch with scores_by_type.csv: ", sc, " / ", mm, " / ", ct, ": ",
               paste(names(got), got, collapse = " "), " vs ", paste(names(got), unlist(r[names(got)]), collapse = " "))
        rp <- ref_pg[ref_pg$scenario == sc & ref_pg$method == mm & ref_pg$celltype == ct, ]
        if (!isTRUE(all.equal(rp$logFC, tab$logFC[rp$gene_index], tolerance = 1e-12)))
          stop("Planted-gene logFC mismatch: ", sc, " / ", mm, " / ", ct)
      }
      idx <- sort(unique(c(which(tab$tested & tab$FDR <= 0.10), which(cl$hb), pl$gene_index)))
      rows[[length(rows) + 1]] <- data.frame(
        seed = seed, scenario = sc, method = m, celltype = ct, gene_index = idx,
        symbol = genes$symbol[idx], class = cl$class[idx], r_native = cl$r[idx], hb = cl$hb[idx],
        tested = tab$tested[idx], logFC = tab$logFC[idx], PValue = tab$PValue[idx], FDR = tab$FDR[idx],
        keep_osca_filter = keep_f[idx], keep_osca_control = keep_c[idx], stringsAsFactors = FALSE)
    }
  }
  cat(sc, "done", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")
}
res <- do.call(rbind, rows)
saveRDS(res, file.path(out_dir, sprintf("de_detail_seed%d.rds", seed)))
cat("Verified against scores_by_type.csv and planted_genes.csv (all 7 methods,", length(scenarios), "scenarios).\n")
cat(nrow(res), "rows;", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\nDone.\n")
