# 04zc_mm_comp_diag.R
# Phase 4b step 7b diagnosis (2026-10-15): 04zb stopped at
# mmchk_s4_mm_w0.25_c6_f0.10_24 (composition of the cells' additions vs own
# q_cell: max |z| 5.30 vs threshold 5.29). Read-only on the data and on
# 04zb's outputs; writes only to results/checks/04zc_mm_comp_diag/. Changes
# nothing in 04zb or the generator, and decides nothing (the author decides).
#
# The z statistic is 04zb's z_comp() exactly (same q from 04zb's own
# q_parts.rds, genes with expected >= 50, threshold qnorm(1 - 0.001 / (2m))),
# so the scan's max |z| must equal 04zb's comp_max_z on every row 04zb wrote
# (checked in LAYER=summary). Added per gene: the exact binomial
# (Binomial(N, q)) one-sided tail in the observed direction, and the exact
# probability that the gene alone would fail 04zb's normal-approximation
# rule (|z| > threshold), from which the row's true false-failure rate under
# the null is 1 - prod(1 - p_fail_gene) (genes treated as independent; the
# multinomial's negative dependence makes this very slightly conservative).
#
# LAYER=scan SEED=k: every mm file of seed k (6 scenarios x group B). Per
#   row: genes tested, max |z| (unrounded and as 04zb rounds it), threshold,
#   gene at the max with added / expected / q / N, normal and exact one-sided
#   p of that gene, smallest exact two-sided p over tested genes, number of
#   |z| > 4 and > 3, mean / SD of z, true per-row failure rate (exact). The
#   per-gene z vectors are kept for LAYER=summary. Writes scan_seed<k>.rds.
# LAYER=anchor SEED=k SAMPLE=N: the c6_f0.10 and c6_f0.05 anchors' cell
#   additions (cells - planted) vs q_j, z per gene (for the focal gene).
# LAYER=summary FOCAL_SEED=k FOCAL_SCENARIO=<mm> FOCAL_SAMPLE=N: the failing
#   row's top genes; the focal gene's z in every other mm file (same sample
#   other scenarios / seeds, same scenario other samples); scan max |z|
#   vs 04zb's comp_max_z on all rows present; tests of this check and
#   chance probabilities (nominal and exact). Writes summary.txt and
#   rows.csv.
#
#   docker run ... -e LAYER=scan -e SEED=4 ambient-r:0.4 Rscript analysis/checks/04zc_mm_comp_diag.R

if (!file.exists(".project-root")) stop("Run this script from the project root.")
suppressPackageStartupMessages(library(Matrix))
H <- new.env()
sys.source("analysis/sim_helpers.R", envir = H)

MM <- c("mm_w0.00_c6_f0.10", "mm_w0.25_c6_f0.10", "mm_w0.75_c6_f0.10", "mm_w1.00_c6_f0.10",
        "mm_w0.25_c6_f0.05", "mm_w0.75_c6_f0.05")
W_CELL <- c(0, 0.25, 0.75, 1, 0.25, 0.75)
W <- 0.5
zb_dir <- "results/checks/04zb_mm_checks"
out_dir <- "results/checks/04zc_mm_comp_diag"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
layer <- Sys.getenv("LAYER")
t0 <- Sys.time()
qp <- readRDS(file.path(zb_dir, "q_parts.rds"))
q_own <- function(s, w) (1 - w) * qp$s_norm[[as.character(s)]] + w * qp$e
z_thr <- function(m) qnorm(1 - 0.001 / (2 * m))
# Base matrices carry no rownames (04_sim_prepare.R); rows are in rowdata order = shared$genes.
gene_tab <- readRDS(H$shared_file())$genes
symbols <- setNames(gene_tab$symbol, gene_tab$ensembl)
row_ids <- function(M) { if (nrow(M) != nrow(gene_tab)) stop("row count differs from shared$genes"); gene_tab$ensembl }

# Per-gene statistics, as 04zb's z_comp() plus exact binomial tails.
gene_stats <- function(x, q, genes) {
  N <- sum(x); ex <- N * q; k <- ex >= 50
  x <- x[k]; q <- q[k]; ex <- ex[k]; sd <- sqrt(ex * (1 - q))
  z <- (x - ex) / sd
  thr <- z_thr(sum(k))
  up <- pbinom(x - 1, N, q, lower.tail = FALSE)          # P(X >= x)
  lo <- pbinom(x, N, q)                                 # P(X <= x)
  p_exact1 <- ifelse(z >= 0, up, lo)
  # Exact P(|z| > thr) for each gene under Binomial(N, q).
  p_fail <- pbinom(floor(ex + thr * sd), N, q, lower.tail = FALSE) + pbinom(ceiling(ex - thr * sd) - 1, N, q)
  list(N = N, idx = which(k), gene = genes[k], x = x, ex = ex, q = q, z = z, thr = thr,
       p_norm1 = pnorm(-abs(z)), p_exact1 = p_exact1, p_exact2 = pmin(1, 2 * p_exact1), p_fail = p_fail)
}

if (layer == "scan") {
  seed <- as.integer(Sys.getenv("SEED"))
  gB <- readRDS(H$plan_file(seed))$group_B
  rows <- list(); zs <- list()
  for (i in seq_along(MM)) for (s in gB) {
    f <- H$layer_file(seed, MM[i], s)
    sim <- readRDS(f)
    x <- rowSums(sim$cells_added); genes <- row_ids(sim$cells_added)
    rm(sim); invisible(gc())
    g <- gene_stats(x, q_own(s, W_CELL[i]), genes)
    a <- which.max(abs(g$z))
    rows[[length(rows) + 1]] <- data.frame(
      scenario = MM[i], w_cell = W_CELL[i], seed = seed, sample = s, N = g$N, genes = length(g$z),
      max_abs_z = max(abs(g$z)), max_abs_z_r2 = round(max(abs(g$z)), 2), thr = g$thr, thr_r2 = round(g$thr, 2),
      fail_unrounded = max(abs(g$z)) > g$thr, fail_04zb_rule = round(max(abs(g$z)), 2) > round(g$thr, 2),
      max_gene = g$gene[a], max_symbol = unname(symbols[g$gene[a]]), max_added = g$x[a], max_expected = g$ex[a], max_q = g$q[a],
      max_z = g$z[a], max_p_norm1 = g$p_norm1[a], max_p_exact1 = g$p_exact1[a],
      min_p_exact2 = min(g$p_exact2), exact_bonf_fail = min(g$p_exact2) < 0.001 / length(g$z),
      n_abs_z_gt4 = sum(abs(g$z) > 4), n_abs_z_gt3 = sum(abs(g$z) > 3), exp_abs_z_gt3 = length(g$z) * 2 * pnorm(-3),
      mean_z = mean(g$z), sd_z = sd(g$z), row_fail_rate_exact = 1 - prod(1 - g$p_fail),
      stringsAsFactors = FALSE)
    zs[[sprintf("%s|%d|%d", MM[i], seed, s)]] <- setNames(g$z, g$gene)
    cat(sprintf("%s seed %d sample %d: max |z| %.4f (thr %.4f) at %s; %.0f s\n", MM[i], seed, s,
                max(abs(g$z)), g$thr, unname(symbols[g$gene[a]]), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  H$save_atomic(list(rows = do.call(rbind, rows), z = zs), file.path(out_dir, sprintf("scan_seed%d.rds", seed)))
  cat("Done.\n")
  quit(save = "no")
}

if (layer == "anchor") {
  seed <- as.integer(Sys.getenv("SEED")); s <- as.integer(Sys.getenv("SAMPLE"))
  cells0 <- readRDS(H$layer_file(seed, "planted", s))$cells
  x0 <- rowSums(cells0); genes <- row_ids(cells0); rm(cells0); invisible(gc())
  res <- list()
  for (an in c("c6_f0.10", "c6_f0.05")) {
    a <- readRDS(H$layer_file(seed, an, s)); x <- rowSums(a$cells) - x0; rm(a); invisible(gc())
    g <- gene_stats(x, q_own(s, W), genes)
    res[[an]] <- setNames(g$z, g$gene)
    cat(sprintf("anchor %s seed %d sample %d: genes %d, max |z| %.4f (thr %.4f)\n", an, seed, s, length(g$z),
                max(abs(g$z)), g$thr))
  }
  H$save_atomic(res, file.path(out_dir, sprintf("anchor_seed%d_sample%d.rds", seed, s)))
  cat("Done.\n")
  quit(save = "no")
}

if (layer == "summary") {
  options(width = 200)
  fs <- as.integer(Sys.getenv("FOCAL_SEED")); fsc <- Sys.getenv("FOCAL_SCENARIO"); fsm <- as.integer(Sys.getenv("FOCAL_SAMPLE"))
  sc <- lapply(1:5, function(k) readRDS(file.path(out_dir, sprintf("scan_seed%d.rds", k))))
  rows <- do.call(rbind, lapply(sc, `[[`, "rows")); zs <- do.call(c, lapply(sc, `[[`, "z"))
  # Agreement with 04zb's own rows.
  zf <- file.path(zb_dir, sprintf("%s_seed%d_sample%d.csv", rows$scenario, rows$seed, rows$sample))
  have <- file.exists(zf)
  zb <- do.call(rbind, lapply(zf[have], read.csv))
  agree <- all(zb$comp_max_z == rows$max_abs_z_r2[have]) && all(zb$comp_thr == rows$thr_r2[have]) &&
    all(zb$comp_genes == rows$genes[have]) && all((zb$comp_max_z <= zb$comp_thr) == !rows$fail_04zb_rule[have])
  foc <- rows[rows$seed == fs & rows$scenario == fsc & rows$sample == fsm, ]
  fz <- zs[[sprintf("%s|%d|%d", fsc, fs, fsm)]]
  fg <- foc$max_gene
  # Top genes of the failing row.
  sim <- readRDS(H$layer_file(fs, fsc, fsm)); x <- rowSums(sim$cells_added); genes <- row_ids(sim$cells_added); rm(sim)
  g <- gene_stats(x, q_own(fsm, W_CELL[MM == fsc]), genes)
  o <- order(-abs(g$z))[1:10]
  top <- data.frame(gene = g$gene[o], symbol = unname(symbols[g$gene[o]]), added = g$x[o], expected = round(g$ex[o], 1),
                    q = signif(g$q[o], 4), z = round(g$z[o], 3), p_normal_1sided = signif(g$p_norm1[o], 3),
                    p_exact_1sided = signif(g$p_exact1[o], 3), p_fail_alone_exact = signif(g$p_fail[o], 3))
  # q of the focal gene: sample soup vs erythroid part.
  fi <- match(fg, genes)
  qparts <- c(s_norm = qp$s_norm[[as.character(fsm)]][fi], e = qp$e[fi])
  # Focal gene elsewhere.
  zfoc <- data.frame(key = names(zs), z = vapply(zs, function(v) if (fg %in% names(v)) unname(v[fg]) else NA_real_, 0))
  zfoc <- cbind(do.call(rbind, lapply(strsplit(zfoc$key, "|", fixed = TRUE), function(p)
    data.frame(scenario = p[1], seed = as.integer(p[2]), sample = as.integer(p[3])))), z = zfoc$z)
  same_sample <- zfoc[zfoc$sample == fsm, ]
  same_scen <- zfoc[zfoc$scenario == fsc & zfoc$sample != fsm, ]
  anc_f <- file.path(out_dir, sprintf("anchor_seed%d_sample%d.rds", fs, fsm))
  anc <- if (file.exists(anc_f)) readRDS(anc_f) else NULL
  anc_z <- if (!is.null(anc)) vapply(anc, function(v) if (fg %in% names(v)) unname(v[fg]) else NA_real_, 0) else NULL
  # All z pooled.
  allz <- unlist(zs, use.names = FALSE)
  # Chance probabilities.
  n <- nrow(rows); nfail <- sum(rows$fail_04zb_rule)
  p_nom <- 1 - (1 - 0.001)^n
  rate <- rows$row_fail_rate_exact
  # P(>= 1 failure) with row-specific exact rates (rows independent).
  p_ex <- 1 - prod(1 - rate)
  pr <- function(x) capture.output(print(x, row.names = FALSE, digits = 4))
  fmt_rows <- function(d) { d$z <- round(d$z, 2); d }
  txt <- c(sprintf("# 04zc composition diagnosis (%s UTC)", format(Sys.time(), tz = "UTC")),
    sprintf("Rows scanned %d (all mm files, 5 seeds x 6 scenarios x group B); 04zb rows present %d; scan agrees with 04zb (max |z| and threshold to 2 dp, genes, pass/fail): %s",
            n, sum(have), if (agree) "yes" else "NO"),
    sprintf("Rows failing 04zb's rule: %d (%s); failing unrounded: %d; failing an exact two-sided binomial Bonferroni test at the same 0.001 family-wise level: %d",
            nfail, paste(sprintf("s%d %s %d", rows$seed, rows$scenario, rows$sample)[rows$fail_04zb_rule], collapse = ", "),
            sum(rows$fail_unrounded), sum(rows$exact_bonf_fail)), "",
    sprintf("## Failing row: seed %d, %s, sample %d (N = %.0f added counts, %d genes tested)", fs, fsc, fsm, foc$N, foc$genes),
    sprintf("  max |z| %.4f, threshold %.4f (04zb compares %.2f > %.2f)", foc$max_abs_z, foc$thr, foc$max_abs_z_r2, foc$thr_r2),
    sprintf("  focal gene %s (%s): q_cell = 0.75 s_j + 0.25 e; s_j part %.3g, e part %.3g", fg, foc$max_symbol, qparts[["s_norm"]], qparts[["e"]]),
    pr(top),
    sprintf("  all tested genes: mean z %.4f, SD %.4f; |z| > 3: %d (expected %.1f); |z| > 4: %d (expected %.2f)",
            mean(fz), sd(fz), sum(abs(fz) > 3), length(fz) * 2 * pnorm(-3), sum(abs(fz) > 4), length(fz) * 2 * pnorm(-4)),
    sprintf("  exact per-row false-failure rate of this row under the null: %.5f (nominal 0.001)", foc$row_fail_rate_exact), "",
    sprintf("## Focal gene %s in sample %d's other mm files (all seeds where %d is in group B)", foc$max_symbol, fsm, fsm),
    pr(fmt_rows(same_sample)), "",
    sprintf("## Focal gene %s in %s, other group B samples (all seeds)", foc$max_symbol, fsc), pr(fmt_rows(same_scen)),
    if (!is.null(anc_z)) c("", sprintf("## Focal gene in the anchors' cell additions vs q_j (seed %d, sample %d): %s", fs, fsm,
                                       paste(sprintf("%s z %.2f", names(anc_z), anc_z), collapse = "; "))),
    "", "## All rows (pooled z over every tested gene in every file)",
    sprintf("  %d z values: mean %.4f, SD %.4f; |z| > 4: %d (expected %.1f); |z| > 5: %d (expected %.3f)",
            length(allz), mean(allz), sd(allz), sum(abs(allz) > 4), length(allz) * 2 * pnorm(-4), sum(abs(allz) > 5),
            length(allz) * 2 * pnorm(-5)),
    sprintf("  max |z| / threshold per row: %.3f-%.3f (median %.3f); next highest after the failing row: %s",
            min(rows$max_abs_z / rows$thr), max(rows$max_abs_z / rows$thr), median(rows$max_abs_z / rows$thr),
            with(rows[order(-rows$max_abs_z / rows$thr), ][2, ], sprintf("s%d %s %d, %.2f vs %.2f (%s)", seed, scenario, sample, max_abs_z, thr, max_symbol))),
    pr(aggregate(cbind(max_abs_z, thr, sd_z, row_fail_rate_exact) ~ scenario, rows, function(v) round(max(v), 4))), "",
    "## Tests of this check and chance probability",
    sprintf("  04zb composition tests (cells' additions vs q_cell): %d rows, family-wise 0.001 each", n),
    sprintf("  nominal (normal approximation taken at face value): P(>= 1 failing row) = 1 - 0.999^%d = %.3f; expected failing rows %.3f", n, p_nom, n * 0.001),
    sprintf("  exact (binomial tails per gene, the check's real per-row rate): per-row rate %.5f-%.5f (median %.5f); P(>= 1 failing row) = %.3f; expected %.3f",
            min(rate), max(rate), median(rate), p_ex, sum(rate)),
    sprintf("  the failing row alone: exact one-sided P of its top gene %.3g vs normal %.3g (ratio %.1f); Bonferroni-adjusted exact two-sided P over its %d genes %.3g",
            foc$max_p_exact1, foc$max_p_norm1, foc$max_p_exact1 / foc$max_p_norm1, foc$genes, min(1, foc$min_p_exact2 * foc$genes)),
    "Done.")
  H$save_atomic(rows, file.path(out_dir, "rows.csv"), write.csv, row.names = FALSE)
  H$save_atomic(txt, file.path(out_dir, "summary.txt"), writeLines)
  cat(txt, sep = "\n")
  quit(save = "no")
}
stop("Set LAYER to scan, anchor or summary.")
