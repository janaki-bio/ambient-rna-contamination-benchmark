# 04r_soup_window_check.R
# Phase 4, Step 4.6, sensitivity set 3 (SoupX soup ranges; design section
# 4, decided 2026-10-06). Before any SoupX run with another soup range:
#
# (1) Peak window on contaminated data. Every non-cell barcode with native
#     n UMIs becomes n + round(k_j n) (04_sim_generate.R; deterministic),
#     which is strictly increasing in n. So the barcodes of the native peak
#     window [lo, hi] (04e rule, sim_helpers.R empty_window()) are exactly
#     those with contaminated totals in [lo + round(k lo), hi + round(k hi)]
#     (the "true window", = native window x (1 + k_j) up to rounding).
#     The 04e rule is re-applied to the contaminated totals and compared
#     with the true window. Pre-specified: the rule "works" for a sample x
#     scenario if the Jaccard index of the two barcode sets is >= 0.80; if
#     it fails anywhere, every group B sample uses the true window (best
#     case, uses the true k_j; design section 4).
# (2) 0-10 UMIs variant: SoupX soupRange = c(0, 10), i.e. 0 < n < 10, as in
#     Phase 3 check 03c. Barcodes and UMIs left after contamination;
#     "empty" under the design section 7 rule (< 10,000 barcodes or
#     < 100,000 UMIs); "degenerate" if only native n = 1 barcodes are left.
# Cells: contaminated cell totals are L + Poisson(k c t); cells whose
# expected total L + k c t falls in a window would enter SoupX's soup
# profile, so they are counted (expected 0; smallest cell 5,001 UMIs).
# k_j = k_for(f, c, median L, t) (sim_helpers.R, seed-independent); checked
# against every seed plan's k table.
#
# Native data only (base files from 04_sim_prepare.R); no downloads. One
# sample per R process, then SAMPLE=summary:
#   docker run ... -e SAMPLE=16 ... ambient-r:0.3 Rscript analysis/checks/04r_soup_window_check.R
# Outputs: results/checks/04r_soup_window/ (sample<N>.csv, windows.csv,
# summary.txt)

source("analysis/sim_helpers.R")
check_root()
out_dir <- "results/checks/04r_soup_window"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
arg <- Sys.getenv("SAMPLE")
JACCARD_MIN <- 0.80
LOW10 <- c(0, 10)
scen <- primary_scenarios()
scen <- scen[scen$f > 0, ]                  # the Phase 4 grid (Phase 4b step 5: table gained rows)

if (arg == "summary") {
  x <- do.call(rbind, lapply(SIM$samples, function(s) read.csv(file.path(out_dir, sprintf("sample%d.csv", s)))))
  # k cross-check against the plans
  kd <- do.call(rbind, lapply(seq_len(SIM$n_seeds), function(k) readRDS(plan_file(k))$k))
  m <- merge(kd, x[, c("scenario", "sample", "k")], by = c("scenario", "sample"), suffixes = c("_plan", "_04r"))
  kmax <- max(abs(m$k_plan - m$k_04r))
  if (kmax > 1e-9) stop("k differs from the plans by ", kmax)
  write.csv(x, file.path(out_dir, "windows.csv"), row.names = FALSE)
  pr <- function(d) capture.output(print(d, row.names = FALSE))
  x$rule_ok <- x$jaccard >= JACCARD_MIN
  fails <- x[!x$rule_ok, ]
  lowtab <- x[, c("scenario", "sample", "k", "low10_bc", "low10_umis", "low10_max_native_n", "low10_flag")]
  wide <- reshape(x[, c("scenario", "sample", "low10_flag")], idvar = "sample", timevar = "scenario", direction = "wide")
  names(wide) <- sub("low10_flag.", "", names(wide))
  # Per seed: is the 0-10 variant defined in every group B sample at each c = 6 scenario?
  per_seed <- do.call(rbind, lapply(seq_len(SIM$n_seeds), function(k) {
    B <- readRDS(plan_file(k))$group_B
    do.call(rbind, lapply(scen$name, function(sc) {
      y <- x[x$scenario == sc & x$sample %in% B, ]
      data.frame(seed = k, scenario = sc, empty_B = paste(y$sample[y$low10_flag == "empty"], collapse = ","),
                 degenerate_B = paste(y$sample[y$low10_flag == "degenerate"], collapse = ","),
                 defined = all(y$low10_flag != "empty"))
    }))
  }))
  write.csv(per_seed, file.path(out_dir, "low10_per_seed.csv"), row.names = FALSE)
  txt <- c(sprintf("# 04r soup window check (%s UTC)", format(Sys.time(), tz = "UTC")),
           sprintf("k matches every seed plan (max |diff| %.2g).", kmax), "",
           sprintf("## (1) 04e rule on contaminated totals vs the true window (Jaccard >= %.2f = works)", JACCARD_MIN),
           sprintf("Rule works in %d of %d sample x scenario combinations (all 11 samples x 7 scenarios).",
                   sum(x$rule_ok), nrow(x)),
           if (nrow(fails)) "Failures:" else "No failures.",
           if (nrow(fails)) pr(fails[, c("scenario", "sample", "k", "true_lo", "true_hi", "rule_mode", "rule_lo", "rule_hi",
                                         "true_bc", "rule_bc", "jaccard")]) else character(),
           "", sprintf("DECISION RULE: %s", if (nrow(fails))
             "the 04e rule fails on contaminated data -> group B uses the true window (native window x (1 + k_j), best case)"
             else "the 04e rule works everywhere -> it is used as designed"),
           sprintf("Cells with expected total in the true window: max %d; in the 0-10 range: max %d.",
                   max(x$cells_in_true_window), max(x$cells_in_low10)), "",
           "## All windows", pr(x[, c("scenario", "sample", "k", "native_lo", "native_hi", "true_lo", "true_hi", "true_bc",
                                      "true_t", "rule_lo", "rule_hi", "jaccard")]), "",
           "## (2) 0-10 UMIs (0 < n < 10) after contamination: flag per sample x scenario (any group B assignment)",
           pr(wide), "",
           "## 0-10 UMIs: per seed, group B samples empty / degenerate (defined = no empty group B sample)",
           pr(per_seed), "",
           "## 0-10 UMIs detail", pr(lowtab), "", "Done.")
  writeLines(txt, file.path(out_dir, "summary.txt"))
  cat(txt, sep = "\n")
  quit(save = "no")
}

s <- suppressWarnings(as.integer(arg))
if (is.na(s) || !(s %in% SIM$samples)) stop("Set SAMPLE to a sample or summary.")
sh <- readRDS(shared_file())
base <- readRDS(base_file(s))
n <- Matrix::colSums(base$noncell)
L <- base$cell_meta$L
bw <- base$window
rm(base); invisible(gc())
n <- n[n > 0]
w0 <- empty_window(n)
t_j <- sh$t[[as.character(s)]]; med_L <- sh$med_L[[as.character(s)]]
if (w0$lo != bw$lo || w0$hi != bw$hi || w0$t != t_j) stop("Native window / t differ from the base file for sample ", s)
rows <- lapply(seq_len(nrow(scen)), function(i) {
  k <- k_for(scen$f[i], scen$c[i], med_L, t_j)
  nn <- n + round(k * n)
  tlo <- w0$lo + round(k * w0$lo); thi <- w0$hi + round(k * w0$hi)
  in_true <- nn >= tlo & nn <= thi
  if (!identical(in_true, n >= w0$lo & n <= w0$hi)) stop("True window does not map the native window (sample ", s, ")")
  wr <- empty_window(nn)
  inter <- sum(in_true & wr$in_window); uni <- sum(in_true | wr$in_window)
  low <- nn > LOW10[1] & nn < LOW10[2]
  cell_tot <- L + k * scen$c[i] * t_j
  bc <- sum(low); um <- sum(nn[low])
  maxn <- if (any(low)) max(n[low]) else 0
  data.frame(scenario = scen$name[i], c = scen$c[i], f = scen$f[i], sample = s, k = k,
             native_lo = w0$lo, native_hi = w0$hi, true_lo = tlo, true_hi = thi, true_bc = sum(in_true),
             true_t = median(nn[in_true]), rule_mode = round(wr$mode, 1), rule_lo = wr$lo, rule_hi = wr$hi,
             rule_bc = sum(wr$in_window), jaccard = round(inter / uni, 4),
             cells_in_true_window = sum(cell_tot >= tlo & cell_tot <= thi),
             low10_bc = bc, low10_umis = um, low10_max_native_n = maxn,
             low10_flag = if (bc < 10000 || um < 100000) "empty" else if (maxn <= 1) "degenerate" else "ok",
             cells_in_low10 = sum(cell_tot < LOW10[2]), min_cell_L = min(L))
})
x <- do.call(rbind, rows)
nat_low <- n > LOW10[1] & n < LOW10[2]
x$low10_bc_native <- sum(nat_low); x$low10_umis_native <- sum(n[nat_low])
write.csv(x, file.path(out_dir, sprintf("sample%d.csv", s)), row.names = FALSE)
cat(sprintf("Sample %d: native window %d-%d; rule works (Jaccard >= %.2f) in %d of %d scenarios; 0-10 flags: %s\nDone.\n",
            s, w0$lo, w0$hi, JACCARD_MIN, sum(x$jaccard >= JACCARD_MIN), nrow(x), paste(x$low10_flag, collapse = ",")))
