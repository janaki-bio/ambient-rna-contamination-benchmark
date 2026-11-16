# 04_grid_summary.R
# Phase 4, Step 4.5: summary of the full primary grid across seeds (design
# section 11, "Primary results and how methods are compared", 2026-10-05).
# Reads the per-seed outputs of analysis/04_methods_de.R (seeds 1-5, all 8
# scenarios, all 7 methods) and writes tables and figures. One R process;
# light (CSV inputs only).
#
# Seed summaries: mean [min-max] and n (seeds contributing); with n <= 2 the
# per-seed values are shown. SE is in the CSVs only (the 5 seeds share the
# same 11 samples, so an SE across seeds overstates precision). Method
# comparisons are descriptive; no tests between methods.
# Primary results: T1 class B FP excess over own f0 without Hb and T2 class
# C recovery, across f at c = 6. Everything else is secondary.
# Tool failures (method x scenario x seed) are never averaged in; each cell
# lists its failed seeds.
# Two versions (known-exceptions policy (c), design section 11):
#   primary: all seeds;
#   robust:  without seed 3 at c1_f0.02 and seed 5 at c1_f0.10 (scenario x
#            seed cells with a known 04k exception).
# Tables (per method x scenario):
#   T1 class B FPs: excess over own f0 without / with Hb, totals, and FP
#      rates for class B, C-pool unplanted and other nulls (gradient);
#   T2 recovery: class C and A overall and by |log2FC|; wrong sign;
#   T3 FDP: mean of per-type FDP, FDP pooled over types (per seed) and over
#      types and seeds, at FDR 0.01 / 0.05 / 0.10 (calibration);
#   T4 fold-change accuracy: median (estimated - planted log2FC) and RMSE
#      for kept A and C genes; class B (truth 0) median logFC without Hb;
#   T5 rho gap: D - D(f0) vs planted gap (all samples; and without pool 24,
#      the headline for SoupX marker-guided); pool 24 per-sample changes;
#   T6 genes removed by filters (class B, planted, C-pool, other nulls);
#   T7 count check (values above input, per-sample CSVs) and tool failures;
#   T8 rho at f0 vs implied native rho (report only).
# Outputs: results/04_grid/summary/<version>/stats.csv (long: metric,
# scenario, method, n, mean, min, max, se, seeds, values, failed_seeds,
# excluded_seeds), per-seed.csv, summary.txt; results/04_grid/summary/
# failures.csv, count_check.csv, rho_f0_vs_implied.csv;
# results/04_grid/figures/<version>/F1-F6 (.png and .pdf).
#
# Sensitivity sets (Step 4.6, added 2026-10-06; defaults = primary grid):
#   SET        read results/04_sens/<SET>/seed<k>/, write
#              results/04_sens/<SET>/summary/ and figures/;
#   SCENARIOS  comma-separated (default all 8; must include f0);
#   CC_DIR     per-sample method CSVs for the count check (default
#              results/04_methods; a SoupX variant passes its own folder);
#   SAMPLES    restrict the count check to these samples (subset sets).
#
#   docker run --rm --name ambient-grid --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/04_grid_summary.R

source("analysis/sim_helpers.R")
check_root()
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
t0 <- Sys.time()
options(width = 250)   # wide tables in summary.txt are not wrapped
SEEDS <- 1:5
SCEN <- c("f0", "c1_f0.02", "c1_f0.05", "c1_f0.10", "c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20")
if (nzchar(Sys.getenv("SCENARIOS"))) {
  SCEN <- intersect(SCEN, strsplit(Sys.getenv("SCENARIOS"), ",")[[1]])
  if (!("f0" %in% SCEN)) stop("SCENARIOS must include f0")
}
SET <- Sys.getenv("SET")
in_root <- if (nzchar(SET)) file.path("results/04_sens", SET) else "results/04_methods"
cc_dir <- Sys.getenv("CC_DIR", "results/04_methods")
cc_samples <- if (nzchar(Sys.getenv("SAMPLES"))) as.integer(strsplit(Sys.getenv("SAMPLES"), ",")[[1]]) else NULL
METHODS <- c("none", "osca_filter", "osca_control", "osca_subtract", "soupx_auto", "soupx_hb", "decontx")
LABEL <- c(none = "None", osca_filter = "OSCA 10% filter", osca_control = "OSCA control genes",
           osca_subtract = "OSCA subtraction", soupx_auto = "SoupX automatic", soupx_hb = "SoupX marker-guided",
           decontx = "DecontX")
EXCLUDE <- data.frame(seed = c(3L, 5L), scenario = c("c1_f0.02", "c1_f0.10"))   # policy (c)
out_root <- if (nzchar(SET)) file.path(in_root, "summary") else "results/04_grid/summary"
fig_root <- if (nzchar(SET)) file.path(in_root, "figures") else "results/04_grid/figures"

# ---- Inputs ------------------------------------------------------------------
rd <- function(f) do.call(rbind, lapply(SEEDS, function(k) {
  p <- file.path(in_root, sprintf("seed%d", k), f)
  if (!file.exists(p)) stop("Missing ", p)
  x <- read.csv(p, stringsAsFactors = FALSE)
  if (!"seed" %in% names(x)) x <- cbind(seed = k, x)
  x
}))
bt <- rd("scores_by_type.csv")
fl <- rd("failures.csv")
rho <- rd("rho.csv")
rnp <- rd("rho_no_pool24.csv")
rps <- rd("rho_per_sample.csv")
pg <- rd("planted_genes.csv")
rf0 <- rd("rho_f0_vs_implied.csv")

# Completeness: every seed x scenario x method has either 4 type rows or a
# failure row, never both.
for (k in SEEDS) for (sc in SCEN) for (m in METHODS) {
  nt <- sum(bt$seed == k & bt$scenario == sc & bt$method == m)
  nf <- sum(fl$seed == k & fl$scenario == sc & fl$method == m)
  if (!((nt == 4 && nf == 0) || (nt == 0 && nf == 1)))
    stop(sprintf("Seed %d, %s, %s: %d type rows and %d failure rows", k, sc, m, nt, nf))
}

# Count check from the per-sample CSVs of 04_methods_sample.R.
cc <- do.call(rbind, lapply(SEEDS, function(k) do.call(rbind, lapply(SCEN, function(sc) {
  f <- list.files(file.path(cc_dir, sprintf("seed%d", k), sc), pattern = "^sample[0-9]+\\.csv$", full.names = TRUE)
  do.call(rbind, lapply(f, function(x) { r <- read.csv(x, stringsAsFactors = FALSE)
    data.frame(seed = k, scenario = sc, sample = r$sample, group = r$group,
               soupx_auto_values_above_input = r$values_above_input,
               decontx_values_above_input = r$decontx_values_above_input) }))
}))))
if (!is.null(cc_samples)) cc <- cc[cc$sample %in% cc_samples, ]
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
save_atomic(cc, file.path(out_root, "count_check.csv"), write.csv, row.names = FALSE)
save_atomic(fl, file.path(out_root, "failures.csv"), write.csv, row.names = FALSE)
save_atomic(rf0, file.path(out_root, "rho_f0_vs_implied.csv"), write.csv, row.names = FALSE)

# ---- Per-seed values -------------------------------------------------------
sumc <- c("n_B", "n_B_noHb", "n_Cpool", "n_null", "B_FP", "B_FP_noHb", "B_FP_excess", "B_FP_noHb_excess",
          "Cpool_FP", "null_FP", "A_recovered", "A_planted", "C_recovered", "C_planted", "wrong_direction",
          "calls", "false_calls", "calls_01", "false_01", "calls_10", "false_10",
          "filt_expr_B", "filt_osca_B", "filt_planted", "filt_Cpool", "filt_null")
key <- c("seed", "scenario", "method")
tot <- aggregate(bt[sumc], bt[key], sum)
mean_by <- function(col) { a <- aggregate(bt[col], bt[key], mean, na.rm = TRUE); a[[col]][match(do.call(paste, tot[key]), do.call(paste, a[key]))] }
ratio <- function(a, b) ifelse(b > 0, a / b, 0)
tot <- within(tot, {
  A_recovery <- A_recovered / A_planted
  C_recovery <- C_recovered / C_planted
  B_FP_rate <- B_FP / n_B
  Cpool_FP_rate <- Cpool_FP / n_Cpool
  null_FP_rate <- null_FP / n_null
  FDP_pooled_05 <- ratio(false_calls, calls)
  FDP_pooled_01 <- ratio(false_01, calls_01)
  FDP_pooled_10 <- ratio(false_10, calls_10)
})
tot$FDP_mean <- mean_by("FDP")
tot$B_logFC_median_noHb <- mean_by("B_logFC_median_noHb")
tot$B_abslogFC_median_noHb <- mean_by("B_abslogFC_median_noHb")
# Planted genes: recovery by |log2FC| (and direction, CSV only); fold-change
# accuracy over kept genes.
pgk <- split(pg, interaction(pg[key], drop = TRUE))
pgs <- do.call(rbind, lapply(pgk, function(x) {
  o <- x[1, key]
  for (cl in c("A", "C")) {
    y <- x[x$class == cl, ]
    for (l in c(0.5, 1, 2)) o[[sprintf("%s_recovery_%s", cl, l)]] <- mean(y$recovered[y$abs_log2fc == l])
    for (d in c("up", "down")) for (l in c(0.5, 1, 2))
      o[[sprintf("%s_recovery_%s_%s", cl, d, l)]] <- mean(y$recovered[y$abs_log2fc == l & y$direction == d])
    e <- (y$logFC - y$planted_log2fc)[y$kept]
    o[[paste0(cl, "_lfc_bias")]] <- if (length(e)) median(e) else NA
    o[[paste0(cl, "_lfc_rmse")]] <- if (length(e)) sqrt(mean(e^2)) else NA
    o[[paste0(cl, "_kept")]] <- mean(y$kept)
  }
  o
}))
seedv <- merge(tot, pgs, by = key)
rho$D0_err <- rho$D_minus_D0 - rho$planted_gap
rnp$D0_err_no_pool24 <- rnp$D_minus_D0_no_pool24 - rnp$planted_gap_no_pool24

# ---- Summaries ----------------------------------------------------------------
excl <- function(x) !(paste(x$seed, x$scenario) %in% paste(EXCLUDE$seed, EXCLUDE$scenario))
failed_seeds <- function(sc, m) sort(fl$seed[fl$scenario == sc & fl$method == m])
summarise <- function(x, cols, version) {
  if (version == "robust") x <- x[excl(x), ]
  do.call(rbind, lapply(cols, function(col) do.call(rbind, lapply(SCEN, function(sc) do.call(rbind, lapply(METHODS, function(m) {
    y <- x[x$scenario == sc & x$method == m & !is.na(x[[col]]), ]
    y <- y[order(y$seed), ]
    v <- y[[col]]
    ex <- if (version == "robust") EXCLUDE$seed[EXCLUDE$scenario == sc] else integer()
    if (!length(v) && !length(failed_seeds(sc, m))) return(NULL)
    data.frame(metric = col, scenario = sc, method = m, n = length(v),
               mean = if (length(v)) mean(v) else NA, min = if (length(v)) min(v) else NA,
               max = if (length(v)) max(v) else NA, se = if (length(v) > 1) sd(v) / sqrt(length(v)) else NA,
               seeds = paste(y$seed, collapse = ","), values = paste(signif(v, 4), collapse = ","),
               failed_seeds = paste(failed_seeds(sc, m), collapse = ","), excluded_seeds = paste(ex, collapse = ","),
               stringsAsFactors = FALSE)
  }))))))
}
# Pooled over types and seeds (one value per scenario x method).
pooled <- function(version) {
  x <- if (version == "robust") tot[excl(tot), ] else tot
  a <- aggregate(x[c("calls", "false_calls", "calls_01", "false_01", "calls_10", "false_10")], x[c("scenario", "method")], sum)
  ns <- aggregate(seed ~ scenario + method, x, function(v) paste(sort(v), collapse = ","))
  sd_of <- ns$seed[match(paste(a$scenario, a$method), paste(ns$scenario, ns$method))]
  fs <- mapply(function(sc, m) paste(failed_seeds(sc, m), collapse = ","), a$scenario, a$method)
  ex <- vapply(a$scenario, function(sc) if (version == "robust") paste(EXCLUDE$seed[EXCLUDE$scenario == sc], collapse = ",") else "", "")
  do.call(rbind, lapply(c("01", "05", "10"), function(l) {
    cn <- if (l == "05") c("calls", "false_calls") else paste0(c("calls_", "false_"), l)
    data.frame(metric = paste0("FDP_pooled_seeds_", l), scenario = a$scenario, method = a$method,
               n = lengths(strsplit(sd_of, ",")), mean = ratio(a[[cn[2]]], a[[cn[1]]]), min = NA, max = NA, se = NA,
               seeds = sd_of, values = "", failed_seeds = unname(fs), excluded_seeds = unname(ex), stringsAsFactors = FALSE)
  }))
}

fmt_cell <- function(r, digits) {
  if (is.null(r) || !nrow(r)) return("")
  f <- function(v) formatC(v, format = "f", digits = digits)
  s <- if (r$n == 0) "failed" else if (is.na(r$min)) f(r$mean) else if (r$n <= 2)
    paste0(paste(f(as.numeric(strsplit(r$values, ",")[[1]])), collapse = ", "), " (s", gsub(",", ",", r$seeds), ")")
  else sprintf("%s [%s, %s] %d", f(r$mean), f(r$min), f(r$max), r$n)
  if (nzchar(r$failed_seeds) && r$n > 0) s <- paste0(s, " F:", r$failed_seeds)
  s
}
block <- function(st, metric, digits, title) {
  out <- c(paste0("### ", title, " (", metric, ")"))
  for (cset in list(c("f0", grep("^c6", SCEN, value = TRUE)), c("f0", grep("^c1", SCEN, value = TRUE)))) {
    w <- data.frame(method = LABEL[METHODS], check.names = FALSE)
    for (sc in cset) w[[sc]] <- vapply(METHODS, function(m) fmt_cell(st[st$metric == metric & st$scenario == sc & st$method == m, ], digits), "")
    out <- c(out, capture.output(print(w, row.names = FALSE, right = FALSE)), "")
  }
  out
}

TABLES <- list(
  T1 = list(title = "T1 Class B false positives (PRIMARY: excess without Hb at c = 6)",
            m = list(c("B_FP_noHb_excess", 1, "excess over own f0, without Hb"), c("B_FP_excess", 1, "excess over own f0, with Hb"),
                     c("B_FP_noHb", 1, "total, without Hb"), c("B_FP", 1, "total, with Hb"),
                     c("B_FP_rate", 3, "rate, class B"), c("Cpool_FP_rate", 3, "rate, C-pool unplanted"),
                     c("null_FP_rate", 5, "rate, other nulls"))),
  T2 = list(title = "T2 Recovery of planted genes (PRIMARY: class C at c = 6)",
            m = list(c("C_recovery", 3, "class C"), c("A_recovery", 3, "class A"),
                     c("C_recovery_0.5", 3, "class C, |log2FC| 0.5"), c("C_recovery_1", 3, "class C, |log2FC| 1"),
                     c("C_recovery_2", 3, "class C, |log2FC| 2"), c("A_recovery_0.5", 3, "class A, |log2FC| 0.5"),
                     c("A_recovery_1", 3, "class A, |log2FC| 1"), c("A_recovery_2", 3, "class A, |log2FC| 2"),
                     c("wrong_direction", 1, "planted genes called with the wrong sign"))),
  T3 = list(title = "T3 False discovery proportion and calibration",
            m = list(c("FDP_mean", 3, "mean of per-type FDP, FDR 0.05"), c("FDP_pooled_05", 3, "pooled over types, FDR 0.05"),
                     c("FDP_pooled_01", 3, "pooled over types, FDR 0.01"), c("FDP_pooled_10", 3, "pooled over types, FDR 0.10"),
                     c("FDP_pooled_seeds_01", 3, "pooled over types and seeds, FDR 0.01"),
                     c("FDP_pooled_seeds_05", 3, "pooled over types and seeds, FDR 0.05"),
                     c("FDP_pooled_seeds_10", 3, "pooled over types and seeds, FDR 0.10"))),
  T4 = list(title = "T4 Fold-change accuracy (kept genes)",
            m = list(c("C_lfc_bias", 3, "class C, median (estimated - planted log2FC)"), c("C_lfc_rmse", 3, "class C, RMSE"),
                     c("A_lfc_bias", 3, "class A, median (estimated - planted)"), c("A_lfc_rmse", 3, "class A, RMSE"),
                     c("B_logFC_median_noHb", 3, "class B without Hb (truth 0), median signed logFC"),
                     c("B_abslogFC_median_noHb", 3, "class B without Hb, median |logFC|"))),
  T6 = list(title = "T6 Genes removed by filters (filterByExpr or OSCA; counted as not called)",
            m = list(c("filt_expr_B", 1, "class B, filterByExpr"), c("filt_osca_B", 1, "class B, OSCA filter"),
                     c("filt_planted", 1, "planted A + C"), c("filt_Cpool", 1, "C-pool unplanted"), c("filt_null", 0, "other nulls"))))

rho_stats <- function(version) {
  r <- if (version == "robust") rho[excl(rho), ] else rho
  n <- if (version == "robust") rnp[excl(rnp), ] else rnp
  s1 <- summarise(r[r$scenario != "f0", ], c("D_minus_D0", "planted_gap", "D0_err"), "primary")
  s2 <- summarise(n, c("D_minus_D0_no_pool24", "planted_gap_no_pool24", "D0_err_no_pool24"), "primary")
  rbind(s1, s2)
}

# ---- Figures ---------------------------------------------------------------
# Categorical palette: validated (dataviz validator, light surface #fcfcfb:
# all checks pass; 3 slots below 3:1 contrast, so every method also has its
# own shape and the tables carry the values). "None" (the uncorrected
# baseline) is neutral grey; the six corrections take slots 1-6 in order.
COL <- c(none = "#6b6b68", osca_filter = "#2a78d6", osca_control = "#eb6834", osca_subtract = "#1baf7a",
         soupx_auto = "#eda100", soupx_hb = "#e87ba4", decontx = "#008300")
SHP <- c(none = 16, osca_filter = 15, osca_control = 17, osca_subtract = 18, soupx_auto = 25, soupx_hb = 24, decontx = 23)
INK <- "#1f1f1e"; INK2 <- "#5c5b56"; GRID <- "#e6e5e0"; SURF <- "#fcfcfb"
theme_bench <- function() theme_minimal(base_size = 10) + theme(
  plot.background = element_rect(fill = SURF, colour = NA), panel.background = element_rect(fill = SURF, colour = NA),
  panel.grid.major = element_line(colour = GRID, linewidth = 0.3), panel.grid.minor = element_blank(),
  text = element_text(colour = INK), axis.text = element_text(colour = INK2), strip.text = element_text(colour = INK, face = "bold"),
  legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(face = "bold"),
  plot.caption = element_text(colour = INK2, hjust = 0))
scale_methods <- list(scale_colour_manual(values = COL, labels = LABEL, breaks = METHODS, limits = METHODS),
                      scale_fill_manual(values = COL, labels = LABEL, breaks = METHODS, limits = METHODS),
                      scale_shape_manual(values = SHP, labels = LABEL, breaks = METHODS, limits = METHODS))
fx <- function(x) {   # f and c from the scenario name; f0 belongs to both c panels
  x$f <- as.numeric(sub("^f0$", "0", sub(".*_f", "", x$scenario)))
  x$c <- ifelse(x$scenario == "f0", NA, sub("_.*", "", x$scenario))
  f0 <- x[x$scenario == "f0", ]
  rbind(transform(x[x$scenario != "f0", ], c = ifelse(c == "c1", "c = 1", "c = 6")),
        transform(f0, c = "c = 1"), transform(f0, c = "c = 6"))
}
save_fig <- function(p, dir, name, w, h) {
  save_atomic(p, file.path(dir, paste0(name, ".png")), function(x, f) ggsave(f, x, width = w, height = h, dpi = 200, bg = SURF))
  save_atomic(p, file.path(dir, paste0(name, ".pdf")), function(x, f) ggsave(f, x, width = w, height = h, bg = SURF))
}
line_fig <- function(sv, st, metric, ylab, title, cap, methods = METHODS) {
  m <- fx(st[st$metric == metric & st$n > 0 & st$method %in% methods, ])
  p <- fx(sv[!is.na(sv[[metric]]) & sv$method %in% methods, ])
  ggplot(m, aes(f, mean, colour = method, shape = method, fill = method)) +
    geom_point(data = p, aes(y = .data[[metric]]), size = 1.4, alpha = 0.45, position = position_dodge(width = 0.008)) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.6, colour = SURF, stroke = 0.4) + geom_point(size = 2.2) +
    facet_wrap(~ c, scales = "free_x") + scale_methods + scale_x_continuous(breaks = c(0, 0.02, 0.05, 0.10, 0.20)) +
    labs(x = "Extra ambient fraction f (median group B cell)", y = ylab, title = title, caption = cap) + theme_bench()
}
# "None" can flatten the corrections: a second panel, same layout, without
# it (F1, F3, F5; added 2026-10-05).
CORR <- setdiff(METHODS, "none")
with_zoom <- function(p_all, p_corr) (p_all + theme(legend.position = "top")) / (p_corr + theme(legend.position = "none"))

# ---- Run both versions ------------------------------------------------------
cols_all <- unique(c(unlist(lapply(TABLES, function(t) vapply(t$m, `[`, "", 1)))))
cols_all <- setdiff(cols_all, grep("^FDP_pooled_seeds", cols_all, value = TRUE))
cols_dir <- grep("_(up|down)_", names(seedv), value = TRUE)
for (version in c("primary", "robust")) {
  od <- file.path(out_root, version); fd <- file.path(fig_root, version)
  dir.create(od, recursive = TRUE, showWarnings = FALSE); dir.create(fd, recursive = TRUE, showWarnings = FALSE)
  sv <- if (version == "robust") seedv[excl(seedv), ] else seedv
  st <- rbind(summarise(seedv, c(cols_all, cols_dir), version), pooled(version), rho_stats(version))
  save_atomic(st, file.path(od, "stats.csv"), write.csv, row.names = FALSE)
  save_atomic(sv, file.path(od, "per_seed.csv"), write.csv, row.names = FALSE)

  txt <- c(sprintf("# Phase 4 full grid summary%s, %s version (%s UTC)", if (nzchar(SET)) paste0(", sensitivity set ", SET) else "", version, format(Sys.time(), tz = "UTC")),
           if (version == "robust") "Without seed 3 at c1_f0.02 and seed 5 at c1_f0.10 (known 04k exceptions; design section 11)."
           else "All seeds (1-5).",
           "Cells: mean [min, max] n (seeds contributing); n <= 2: per-seed values (s = seeds); F: failed seeds (never averaged in).",
           "Columns f0 then c = 6 scenarios, then f0 then c = 1. Primary results: T1 excess without Hb and T2 class C at c = 6.", "")
  for (tn in names(TABLES)) {
    txt <- c(txt, paste0("## ", TABLES[[tn]]$title), "")
    for (mm in TABLES[[tn]]$m) txt <- c(txt, block(st, mm[1], as.integer(mm[2]), mm[3]))
    if (tn == "T4") {   # T5 after T4
      txt <- c(txt, "## T5 Rho gap: D - D(f0) vs planted gap (rho methods)", "")
      for (mm in list(c("D_minus_D0", "all samples: D - D(f0)"), c("planted_gap", "all samples: planted gap"),
                      c("D0_err", "all samples: (D - D(f0)) - planted"),
                      c("D_minus_D0_no_pool24", "without pool 24 (headline for SoupX marker-guided): D - D(f0)"),
                      c("planted_gap_no_pool24", "without pool 24: planted gap"),
                      c("D0_err_no_pool24", "without pool 24: (D - D(f0)) - planted"))) {
        w <- st[st$metric == mm[1], ]
        w <- w[w$method %in% c("soupx_auto", "soupx_hb", "decontx"), ]
        txt <- c(txt, paste0("### ", mm[2]))
        for (cset in list(grep("^c6", SCEN, value = TRUE), grep("^c1", SCEN, value = TRUE))) {
          tb <- data.frame(method = LABEL[c("soupx_auto", "soupx_hb", "decontx")], check.names = FALSE)
          for (sc in cset) tb[[sc]] <- vapply(c("soupx_auto", "soupx_hb", "decontx"), function(m) fmt_cell(w[w$scenario == sc & w$method == m, ], 3), "")
          txt <- c(txt, capture.output(print(tb, row.names = FALSE, right = FALSE)), "")
        }
      }
      p24 <- if (version == "robust") rps[excl(rps), ] else rps
      p24 <- p24[p24$pool24, ]
      # A sensitivity set may have no pool 24 sample (no_pool24; 2026-10-06).
      if (!nrow(p24)) {
        txt <- c(txt, "### Pool 24 group B samples: none in this set", "")
      } else {
      a24 <- aggregate(cbind(delta_rho, planted_gap) ~ method + scenario, p24, function(v) c(mean = mean(v), min = min(v), max = max(v), n = length(v)))
      txt <- c(txt, "### Pool 24 group B samples: rho(f) - rho(f0) vs own planted gap (shown separately; not averaged in for SoupX marker-guided)",
               capture.output(print(data.frame(method = a24$method, scenario = a24$scenario,
                 delta_mean = round(a24$delta_rho[, "mean"], 3), delta_range = sprintf("%.3f-%.3f", a24$delta_rho[, "min"], a24$delta_rho[, "max"]),
                 planted_mean = round(a24$planted_gap[, "mean"], 3), n_sample_seeds = a24$delta_rho[, "n"]), row.names = FALSE)), "")
      }
    }
  }
  ccv <- if (version == "robust") cc[excl(cc), ] else cc
  txt <- c(txt, "## T7 Count check and tool failures", "",
           sprintf("Values above input, summed over all samples, scenarios and seeds: SoupX automatic %s; DecontX %s.",
                   format(sum(ccv$soupx_auto_values_above_input, na.rm = TRUE)), format(sum(ccv$decontx_values_above_input, na.rm = TRUE))),
           sprintf("Rows with any value above input: SoupX automatic %d, DecontX %d (of %d sample-scenario rows).",
                   sum(ccv$soupx_auto_values_above_input > 0, na.rm = TRUE), sum(ccv$decontx_values_above_input > 0, na.rm = TRUE), nrow(ccv)),
           "Tool failures (method x scenario x seed; excluded from every average):",
           if (nrow(fl)) capture.output(print(fl, row.names = FALSE)) else "  none", "")
  r8 <- do.call(rbind, lapply(c("soupx_auto", "soupx_hb", "decontx"), function(m) {
    v <- rf0[[paste0(m, "_ratio")]]; p <- rf0$pool == 24
    data.frame(method = LABEL[[m]], median_ratio_not_pool24 = median(v[!p]), range_not_pool24 = sprintf("%.2f-%.2f", min(v[!p]), max(v[!p])),
               median_ratio_pool24 = if (any(p)) median(v[p]) else NA,
               range_pool24 = if (any(p)) sprintf("%.2f-%.2f", min(v[p]), max(v[p])) else "none in this set")
  }))
  txt <- c(txt, "## T8 Rho at f0 vs implied native rho (tool / implied; 11 samples x 5 seeds; report only)",
           capture.output(print(r8, row.names = FALSE, digits = 3)), "")

  # Figures.
  cap0 <- if (version == "robust") "Robust version: without seed 3 at c1_f0.02 and seed 5 at c1_f0.10." else ""
  cap <- if (version == "robust") "Robust version: without seed 3 at c1_f0.02 and seed 5 at c1_f0.10." else
    "Lines: mean over seeds; small points: seeds. c = 1, f = 0.10: default-range methods seeds 3 and 4 only (empty range in 1, 2, 5)."
  save_fig(with_zoom(line_fig(sv, st, "B_FP_noHb_excess", "Excess class B FPs (no Hb)",
                              "F1 Class B false positives (excess over each method's own f = 0)", NULL),
                     line_fig(sv, st, "B_FP_noHb_excess", "Excess class B FPs (no Hb)",
                              "Corrections only (without None), own y-scale", cap, CORR)),
           fd, "F1_classB_FP_excess", 9, 8.4)
  rec <- rbind(transform(st[st$metric == "A_recovery", ], cls = "Class A"), transform(st[st$metric == "C_recovery", ], cls = "Class C"))
  recp <- rbind(transform(sv, v = A_recovery, cls = "Class A"), transform(sv, v = C_recovery, cls = "Class C"))
  p2 <- ggplot(fx(rec[rec$n > 0, ]), aes(f, mean, colour = method, shape = method, fill = method)) +
    geom_point(data = fx(recp), aes(y = v), size = 1.4, alpha = 0.45, position = position_dodge(width = 0.008)) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.6, colour = SURF) + geom_point(size = 2.2) +
    facet_grid(cls ~ c, scales = "free_x") + scale_methods + scale_x_continuous(breaks = c(0, 0.02, 0.05, 0.10, 0.20)) + coord_cartesian(ylim = c(0, 1)) +
    labs(x = "Extra ambient fraction f (median group B cell)", y = "Share of planted genes recovered",
         title = "F2 Recovery of planted changes", caption = cap) + theme_bench()
  save_fig(p2, fd, "F2_recovery", 9, 6.5)
  tr <- c("c6_f0.10", "c6_f0.20", "c1_f0.05")
  trs <- sv[sv$scenario %in% tr, ]; trs$scenario <- factor(trs$scenario, tr)
  trm <- aggregate(cbind(C_recovery, B_FP_noHb_excess) ~ scenario + method, trs, mean)
  p3f <- function(trm, trs, title, cap) ggplot(trm, aes(C_recovery, B_FP_noHb_excess, colour = method, shape = method, fill = method)) +
    geom_point(data = trs, size = 1.4, alpha = 0.45) + geom_point(size = 3.2, colour = SURF) + geom_point(size = 2.8) +
    facet_wrap(~ scenario) + scale_methods + coord_cartesian(xlim = c(0, 1)) +
    labs(x = "Class C recovery", y = "Class B FPs without Hb, excess over own f = 0",
         title = title, caption = cap) + theme_bench()
  p3 <- with_zoom(p3f(trm, trs, "F3 Trade-off: false positives removed vs real changes kept", NULL),
                  p3f(trm[trm$method != "none", ], trs[trs$method != "none", ], "Corrections only (without None), own y-scale",
                      paste(cap0, "Large points: mean over seeds; small points: seeds.")))
  save_fig(p3, fd, "F3_tradeoff", 10, 8.4)
  cal <- st[grepl("^FDP_pooled_seeds_", st$metric), ]
  cal$nominal <- c("01" = 0.01, "05" = 0.05, "10" = 0.10)[sub("FDP_pooled_seeds_", "", cal$metric)]
  cal$scenario <- factor(cal$scenario, SCEN)
  p4 <- ggplot(cal, aes(nominal, mean, colour = method, shape = method, fill = method)) +
    geom_abline(slope = 1, intercept = 0, colour = INK2, linetype = "dashed", linewidth = 0.4) +
    geom_line(linewidth = 0.6) + geom_point(size = 2) + facet_wrap(~ scenario, nrow = 2) + scale_methods +
    scale_x_continuous(breaks = c(0.01, 0.05, 0.10)) +
    labs(x = "Nominal FDR", y = "Observed FDP (pooled over types and seeds)",
         title = "F4 Calibration: nominal FDR vs observed false discovery proportion",
         caption = paste(cap0, "Dashed: observed = nominal. Post-DE OSCA filters keep the uncorrected FDR.")) + theme_bench()
  save_fig(p4, fd, "F4_calibration", 11, 6)
  hl <- geom_hline(yintercept = 0, colour = INK2, linewidth = 0.3)
  save_fig(with_zoom(line_fig(sv, st, "C_lfc_bias", "Class C log2FC bias", "F5 Fold-change bias of class C genes (kept genes; median estimated - planted)", NULL) + hl,
                     line_fig(sv, st, "C_lfc_bias", "Class C log2FC bias", "Corrections only (without None), own y-scale", cap, CORR) + hl),
           fd, "F5_classC_lfc_bias", 9, 8.4)
  rr <- if (version == "robust") rho[excl(rho), ] else rho
  nn <- if (version == "robust") rnp[excl(rnp), ] else rnp
  rh <- rbind(data.frame(method = rr$method, scenario = rr$scenario, planted = rr$planted_gap, est = rr$D_minus_D0, set = "all samples")[rr$scenario != "f0" & rr$method != "soupx_hb", ],
              data.frame(method = nn$method, scenario = nn$scenario, planted = nn$planted_gap_no_pool24, est = nn$D_minus_D0_no_pool24, set = "without pool 24")[nn$method == "soupx_hb", ])
  rh <- rh[!is.na(rh$est), ]; rh$c <- ifelse(grepl("^c1", rh$scenario), "c = 1", "c = 6")
  rh$panel <- factor(paste0(LABEL[rh$method], ifelse(rh$set == "without pool 24", " (without pool 24)", "")),
                     paste0(LABEL[c("soupx_auto", "soupx_hb", "decontx")], c("", " (without pool 24)", "")))
  pp <- if (version == "robust") rps[excl(rps), ] else rps
  pp <- pp[pp$pool24 & pp$method == "soupx_hb", ]; pp$c <- ifelse(grepl("^c1", pp$scenario), "c = 1", "c = 6")
  lim <- range(0, rh$planted, rh$est, pp$planted_gap, pp$delta_rho, na.rm = TRUE)
  p6a <- ggplot(rh, aes(planted, est, colour = method, shape = c)) + geom_abline(slope = 1, intercept = 0, colour = INK2, linetype = "dashed", linewidth = 0.4) +
    geom_point(size = 1.8, alpha = 0.8) + facet_wrap(~ panel, nrow = 1) + scale_colour_manual(values = COL, guide = "none") +
    scale_shape_manual(values = c("c = 1" = 1, "c = 6" = 16)) + coord_equal(xlim = lim, ylim = lim) +
    labs(x = "Planted between-group rho gap", y = "Estimated D - D(f0)", title = "F6 Rho gap: estimated change vs planted (one point per seed x scenario)") + theme_bench()
  p6b <- ggplot(pp, aes(planted_gap, delta_rho, shape = c)) + geom_abline(slope = 1, intercept = 0, colour = INK2, linetype = "dashed", linewidth = 0.4) +
    geom_point(size = 1.8, colour = COL[["soupx_hb"]]) + scale_shape_manual(values = c("c = 1" = 1, "c = 6" = 16)) + coord_equal(xlim = lim, ylim = lim) +
    labs(x = "Own planted gap", y = "rho(f) - rho(f0)", title = "Pool 24 samples in group B, SoupX marker-guided (shown separately)",
         caption = paste(cap0, "One point per sample x seed x scenario. Dashed: estimate = planted.")) + theme_bench()
  if (nrow(pp)) save_fig(p6a / p6b + plot_layout(heights = c(1, 1)), fd, "F6_rho_gap", 10, 8.5) else
    save_fig(p6a + labs(caption = "No pool 24 samples in this set."), fd, "F6_rho_gap", 10, 4.5)   # no_pool24 (2026-10-06)

  txt <- c(txt, sprintf("Figures: %s (F1-F6, .png and .pdf)", fd), sprintf("%d s", round(as.numeric(difftime(Sys.time(), t0, units = "secs")))), "Done.")
  save_atomic(txt, file.path(od, "summary.txt"), writeLines)
  if (version == "primary") cat(txt, sep = "\n")
}
