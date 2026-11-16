# 04k_sim_checks.R
# Phase 4, Step 4.2, simulation checks (docs/phase4_design.md v4, section 9,
# step 1). One sample per R process; SEED, LAYER, SAMPLE; then
# SAMPLE=summary (per SEED).
#
# Independence. Every formula checked here is recomputed with this script's
# own code: k, expected cell totals, f, rho, thinning probabilities, the
# soup-range counts and flags. Inputs come from sources other than the
# simulation's own preparation where possible:
#   - t and the median clean-cell library: check 04e's CSVs (separate script);
#   - cell barcodes and the clean flag: colData read directly from the cache;
#   - the soup-range failure thresholds and the scenario table: own copies.
# Shared with analysis/sim_helpers.R (sourced into a separate environment H,
# never into this script's namespace):
#   - file paths (base_file, layer_file, plan_file): reading files only;
#   - the SIM constants, compared here with this script's own copies
#     (scenario names, c, f; samples; tested types; w; thresholds);
#   - load_sim_sample(): not trusted, but tested against direct readRDS
#     assembly in every scenario check, because downstream methods use it.
# The extra-soup profiles q_j are taken from the plan per sample and
# recomputed independently in the summary (from the base files, 04e's
# windows and colData), so the composition check does not rest on the plan.
#
# LAYER=planted (every sample):
#   cells dimnames (barcodes; genes by position) and dims identical to base;
#   only planted genes of the thinned direction change, only in that tested
#   type's clean cells, never upwards; thinning ratio z per gene vs
#   p = 2^-|log2FC| (own computation): pass if max |z| <= qnorm(1 - 0.001 /
#   (2 m)) for m thinned genes.
# LAYER=f0 (every sample): no f0 files exist; the loader returns the planted
#   cells and the base non-cell droplets, identical.
# LAYER=<scenario with f > 0> (every sample):
#   group A: no scenario file; loader output identical to planted cells and
#     base non-cell droplets;
#   group B: dims and dimnames identical to base (cells, non-cell); added
#     counts >= 0; own k = f / (1 - f) * median L / (c t) equals the plan's;
#     non-cell added totals == round(k n) exactly; cell totals vs
#     Poisson(k c t); pooled added composition vs q_j (genes with expected
#     >= 50); ratio added / native = k in non-cell droplets and cells;
#     median clean-cell f (expected == f to 1e-3); own f, rho, planted rho
#     gap vs the generator's record; soup-range counts and flag (own) vs
#     record; loader output identical to the scenario file (compared first,
#     then freed). Totals come from row / column sums and non-negativity
#     from column blocks; no full difference matrix is built.
#   Stochastic tolerances are SE-scaled (2026-10-03; they replace fixed
#   bands such as +-5% on variance / mean, which at n ~ 4,000 cells was only
#   ~2.3 SE and failed by chance): cell mean ratio within 1 +- 4 / sqrt(n
#   mu); variance / mean within 1 +- 4 sqrt(2 / (n - 1) + 1 / (n mu));
#   composition and thinning max |z| <= qnorm(1 - 0.001 / (2 m)) for m
#   genes; non-cell ratio within the exact rounding bound; realised median
#   f within 4 SE, SE from 200 seeded Poisson redraws.
#   Storage: file size, non-zeros native vs simulated vs added.
# LAYER=reproduce, REPRO_LAYER=<planted or scenario>: regenerate one
#   sample with analysis/04_sim_generate.R into a temporary file (OUT_FILE)
#   and require identical() to the stored file.
# LAYER=loader_guard (one group B and one group A sample; 2026-10-04):
#   load_sim_sample() pointed (H$layer_file temporarily redirected) at a
#   missing scenario file for group B, and at an existing file for group A;
#   both must stop with the loader's own error.
# SAMPLE=summary: collates; recomputes q_j independently for group B and
#   compares with the plan; requires the "empty" flag exactly where
#   expected (sample 28 at c1_f0.10 if 28 is in group B, nowhere else) and
#   reports "degenerate" flags vs check 04i's expectations; requires
#   loader_guard rows for both groups; checks from the plan that direction
#   is crossed with |log2FC| (|up - down| <= 1 per type, class and level,
#   and per type and class); storage table. Rows listed in
#   analysis/checks/04k_known_exceptions.csv are reported as KNOWN
#   EXCEPTION under strict matching (see is_known()); other failures exit 1.
# Output: results/checks/04k_sim_checks/seed<k>/<layer>_sample<N>.csv,
# summary.txt, storage.csv.
#
#   docker run --rm --name ambient-chk --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -e SEED=1 -e LAYER=planted -e SAMPLE=16 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/checks/04k_sim_checks.R

if (!file.exists(".project-root")) stop("Run this script from the project root.")
suppressPackageStartupMessages(library(Matrix))
H <- new.env()
sys.source("analysis/sim_helpers.R", envir = H)

# ---- Own copies of the design constants -----------------------------------
SAMPLES <- c(16, 33, 34, 35, 24, 25, 28, 17, 29, 36, 37)
TESTED <- c("Paraxial mesoderm", "Surface ectoderm", "Mesenchyme", "Pharyngeal mesoderm")
ERY <- c("Erythroid1", "Erythroid2", "Erythroid3")
W <- 0.5
SCEN <- data.frame(name = c("f0", "c1_f0.02", "c1_f0.05", "c1_f0.10", "c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20"),
                   c = c(NA, 1, 1, 1, 6, 6, 6, 6), f = c(0, 0.02, 0.05, 0.10, 0.02, 0.05, 0.10, 0.20),
                   stringsAsFactors = FALSE)
FAIL_BC <- 1e4
FAIL_UMIS <- 1e5
# Phase 4b step 5: compared with the Phase 4 rows (family "primary"); the
# Phase 4b rows are checked by their own scripts.
P <- H$primary_scenarios()
constants_match <- identical(SCEN$name, P$name) && identical(SCEN$c, P$c) &&
  isTRUE(all.equal(SCEN$f, P$f)) && identical(SAMPLES, H$SIM$samples) &&
  identical(TESTED, H$SIM$tested) && identical(ERY, H$SIM$ery) && W == H$SIM$w &&
  FAIL_BC == H$SIM$soup_fail_bc && FAIL_UMIS == H$SIM$soup_fail_umis
if (!constants_match) stop("sim_helpers.R constants differ from 04k's own copies.")

seed <- as.integer(Sys.getenv("SEED"))
layer <- Sys.getenv("LAYER")
arg <- Sys.getenv("SAMPLE")
if (is.na(seed)) stop("Set SEED.")
out_dir <- file.path("results/checks/04k_sim_checks", sprintf("seed%d", seed))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
plan <- readRDS(H$plan_file(seed))

ref04e <- function(s) {                         # independent t, median L, window
  r <- read.csv(sprintf("results/checks/04e_empty_droplet_rho/atlas_sample%d.csv", s))
  list(t = r$t_typical, med_L = r$lib_median, lo = r$win_lo, hi = r$win_hi)
}
coldata <- function(s) {                        # barcodes and clean flag, from the cache
  eh <- suppressMessages(ExperimentHub::ExperimentHub(localHub = TRUE))
  q <- AnnotationHub::query(eh, c("MouseGastrulationData", "atlas"))
  id <- names(q)[q$rdatapath == sprintf("MouseGastrulationData/atlas/1.0.0/coldata-sample%d.rds", s)]
  cd <- as.data.frame(eh[[id]])
  ct <- as.character(cd$celltype)
  clean <- !(is.na(ct) | ct %in% c("Doublet", "Stripped") |
               (as.logical(cd$doublet) %in% TRUE) | (as.logical(cd$stripped) %in% TRUE))
  data.frame(barcode = cd$barcode, celltype = ct, clean = clean, stringsAsFactors = FALSE)
}
own_k <- function(f, c, s) { r <- ref04e(s); f / (1 - f) * r$med_L / (c * r$t) }
own_soup <- function(n) {
  sx <- n > 0 & n < 100
  os <- n > 0 & n <= 100
  c(soupx_bc = sum(sx), soupx_umis = sum(n[sx]), osca_bc = sum(os), osca_umis = sum(n[os]))
}
own_flag <- function(cnt, max_native_left) {
  if (cnt[["soupx_bc"]] < FAIL_BC || cnt[["soupx_umis"]] < FAIL_UMIS ||
      cnt[["osca_bc"]] < FAIL_BC || cnt[["osca_umis"]] < FAIL_UMIS) "empty"
  else if (max_native_left <= 1) "degenerate" else "ok"
}
# Max-|z| threshold for m tests: family-wise 0.001 (two-sided), i.e.
# qnorm(1 - 0.001 / (2 m)); about 4.6 for 270 genes, 5.2 for 3,000.
z_thr <- function(m) qnorm(1 - 0.001 / (2 * m))
z_comp <- function(added_counts, q) {
  N <- sum(added_counts)
  ex <- N * q
  k <- ex >= 50
  z <- (added_counts[k] - ex[k]) / sqrt(ex[k] * (1 - q[k]))
  c(genes = sum(k), max_abs_z = max(abs(z)), thr = z_thr(sum(k)))
}
# Column-block pass over two same-shape dgCMatrices: negatives and non-zeros
# of (sim - nat), never holding the full difference.
diff_blocks <- function(sim, nat, block = 20000) {
  neg <- 0
  nz <- 0
  for (st in seq(1, ncol(sim), by = block)) {
    cols <- st:min(ncol(sim), st + block - 1)
    d <- sim[, cols, drop = FALSE] - nat[, cols, drop = FALSE]
    neg <- neg + sum(d@x < 0)
    nz <- nz + sum(d@x != 0)
  }
  c(negative = neg, added_nnz = nz)
}
mb <- function(f) round(file.size(f) / 2^20, 1)
nnz <- function(m) length(m@x)

# Known exceptions (2026-10-05): analysis/checks/04k_known_exceptions.csv
# (seed, layer, sample, check, value, limit, reason, date). A pass = FALSE
# row is reported as KNOWN EXCEPTION, not PASS, and does not fail the
# summary, only if it is listed, the listed check is the only one of its
# components that fails (recomputed from the row's columns, as in the
# group B pass rule below) and the row's value equals the listed value.
# Anything else still fails. Only group B scenario rows can be listed.
exc <- read.csv("analysis/checks/04k_known_exceptions.csv", stringsAsFactors = FALSE)
EXC_VALUE <- c(var_ratio = "cell_var_ratio", mean_ratio = "cell_mean_ratio", f_med = "f_med_z", cell_comp = "cell_comp_max_z")
row_fails <- function(x) {
  ok <- c(base = x$base_matches_coldata, dimnames = x$dimnames_identical, k_plan = x$k_plan_match,
          nc_negative = x$nc_negative == 0, nc_totals = x$nc_totals_exact, cell_negative = x$cell_negative == 0,
          mean_ratio = abs(x$cell_mean_ratio - 1) <= x$mean_tol, var_ratio = abs(x$cell_var_ratio - 1) <= x$var_tol,
          nc_comp = x$nc_comp_max_z <= x$nc_comp_thr, cell_comp = x$cell_comp_max_z <= x$cell_comp_thr,
          ratio_nc = abs(x$ratio_nc - 1) <= x$ratio_nc_bound, ratio_cells = abs(x$ratio_cells - 1) <= x$mean_tol,
          f_expected = abs(x$f_med_expected / x$f - 1) <= 1e-3, f_med = abs(x$f_med_z) <= 4,
          rho_gap_record = x$rho_gap_record_match, soup_record = x$soup_record_match,
          flag_record = x$flag_record_match, loader = x$loader_eq_file)
  names(ok)[!ok]
}
exc_row <- function(x) exc[exc$seed == x$seed & exc$layer == x$layer & exc$sample == x$sample, ]
is_known <- function(x) {
  e <- exc_row(x)
  if (nrow(e) != 1 || !("var_tol" %in% names(x)) || !(e$check %in% names(EXC_VALUE))) return(FALSE)
  f <- row_fails(x)
  length(f) == 1 && f == e$check && isTRUE(all.equal(x[[EXC_VALUE[[e$check]]]], e$value, tolerance = 1e-9))
}
known_line <- function(x) { e <- exc_row(x)
  sprintf("  KNOWN EXCEPTION: seed %d, %s, sample %d: %s = %s (limit %s); %s (%s)",
          e$seed, e$layer, e$sample, e$check, format(e$value), e$limit, e$reason, e$date) }

# ---- Summary ---------------------------------------------------------------
if (arg == "summary") {
  files <- list.files(out_dir, pattern = "^.+_sample[0-9]+\\.csv$", full.names = TRUE)
  layers <- sub("_sample[0-9]+\\.csv$", "", basename(files))
  tabs <- lapply(files, read.csv, stringsAsFactors = FALSE)
  txt <- c(sprintf("# 04k simulation checks, seed %d (%s UTC)", seed, format(Sys.time(), tz = "UTC")),
           paste("Group A:", paste(plan$group_A, collapse = ", ")),
           paste("Group B:", paste(plan$group_B, collapse = ", ")),
           sprintf("Pool 24 in group B: %d (two in group %s)", plan$pool24_in_B, plan$pool24_two_in), "")
  all_pass <- TRUE
  known_txt <- character()
  # Group A and group B rows of a scenario layer have different columns, so
  # each layer is printed as one table per group (only same-shape rows bound).
  for (ly in unique(layers)) {
    tl <- tabs[layers == ly]
    grp <- vapply(tl, function(x) if ("group" %in% names(x)) x$group[1] else "all", "")
    txt <- c(txt, paste0("## ", ly))
    for (g in sort(unique(grp))) {
      x <- do.call(rbind, tl[grp == g])
      x <- x[order(match(x$sample, SAMPLES)), ]
      known <- !x$pass & vapply(seq_len(nrow(x)), function(i) is_known(x[i, ]), FALSE)
      all_pass <- all_pass && all(x$pass | known)
      if (any(known)) known_txt <- c(known_txt, vapply(which(known), function(i) known_line(x[i, ]), ""))
      txt <- c(txt, paste0("### group ", g), capture.output(print(x, row.names = FALSE)), "")
    }
  }

  exc_seed <- exc[exc$seed == seed, ]
  txt <- c(txt, "## Known exceptions (analysis/checks/04k_known_exceptions.csv)",
           if (length(known_txt)) known_txt else "  none failing",
           if (nrow(exc_seed) > length(known_txt))
             sprintf("  %d listed row(s) for seed %d not failing (now pass or not present)",
                     nrow(exc_seed) - length(known_txt), seed), "")

  # Loader guard rows for both groups (2026-10-04).
  lg <- tabs[layers == "loader_guard"]
  guard_ok <- all(c("A", "B") %in% vapply(lg, function(x) x$group[1], ""))
  # Direction crossed with |log2FC| (2026-10-04), recounted from the plan.
  pt <- plan$planted
  bal_l <- table(paste(pt$celltype, pt$class, pt$abs_log2fc), factor(pt$direction, c("up", "down")))
  bal_c <- table(paste(pt$celltype, pt$class), factor(pt$direction, c("up", "down")))
  cross_ok <- all(abs(bal_l[, "up"] - bal_l[, "down"]) <= 1) && all(abs(bal_c[, "up"] - bal_c[, "down"]) <= 1)
  all_pass <- all_pass && guard_ok && cross_ok
  bal_tab <- as.data.frame.matrix(bal_l)
  txt <- c(txt, "## Loader guard rows for group A and group B",
           paste0("  ", length(lg), " row(s), groups ", paste(sort(vapply(lg, function(x) x$group[1], "")), collapse = ", "),
                  " -> ", if (guard_ok) "PASS" else "FAIL"), "",
           "## Planted direction crossed with |log2FC| (up / down per type, class, level)",
           capture.output(print(bal_tab)),
           paste0("  |up - down| <= 1 per level and per type x class -> ", if (cross_ok) "PASS" else "FAIL"), "")

  # Independent q_j for group B: s_j from base non-cell droplets in 04e's
  # window; e from clean erythroid cells (colData) over all 11 base files.
  e_counts <- 0
  s_peak <- list()
  for (s in SAMPLES) {
    b <- readRDS(H$base_file(s))
    cd <- coldata(s)
    if (!identical(cd$barcode, colnames(b$cells))) stop("base cells barcodes differ from colData, sample ", s)
    e_counts <- e_counts + as.vector(b$cells %*% as.numeric(cd$clean & cd$celltype %in% ERY))
    if (s %in% plan$group_B) {
      r <- ref04e(s)
      n <- colSums(b$noncell)
      s_peak[[as.character(s)]] <- as.vector(b$noncell %*% as.numeric(n >= r$lo & n <= r$hi))
    }
    rm(b)
  }
  e <- e_counts / sum(e_counts)
  q_diff <- vapply(names(s_peak), function(s) {
    q_own <- (1 - W) * s_peak[[s]] / sum(s_peak[[s]]) + W * e
    max(abs(q_own - plan$q_j[[s]]))
  }, 0)
  q_ok <- all(q_diff < 1e-12)
  all_pass <- all_pass && q_ok
  txt <- c(txt, "## Extra-soup profiles q_j recomputed independently (max |own - plan|)",
           paste0("  ", names(q_diff), ": ", signif(q_diff, 3), collapse = "\n"),
           if (q_ok) "  q_j: PASS" else "  q_j: FAIL", "")

  # Soup-range flags: "empty" exactly at (28, c1_f0.10) if 28 is in group B.
  sc_rows <- do.call(rbind, lapply(tabs[layers %in% SCEN$name[SCEN$f > 0]], function(x)
    if ("soup_range_flag" %in% names(x)) x[, c("layer", "sample", "soup_range_flag")] else NULL))
  expected_empty <- if (28 %in% plan$group_B) "c1_f0.10/28" else character()
  # paste0() of zero-length columns gives "/", not character() (2026-10-05).
  flag_cells <- function(fl) { x <- sc_rows[sc_rows$soup_range_flag == fl, ]
    if (nrow(x)) paste0(x$layer, "/", x$sample) else character() }
  got_empty <- flag_cells("empty")
  flags_ok <- setequal(got_empty, expected_empty)
  exp_degen <- intersect(c("c1_f0.05/28", "c1_f0.10/16", "c1_f0.10/24"),
                         paste0(rep(c("c1_f0.05", "c1_f0.10"), each = length(plan$group_B)), "/", plan$group_B))
  got_degen <- flag_cells("degenerate")
  all_pass <- all_pass && flags_ok
  txt <- c(txt, "## Soup-range flags",
           paste0("  empty: ", if (length(got_empty)) paste(got_empty, collapse = ", ") else "none",
                  " (expected: ", if (length(expected_empty)) expected_empty else "none", ") -> ",
                  if (flags_ok) "PASS" else "FAIL"),
           paste0("  degenerate: ", if (length(got_degen)) paste(got_degen, collapse = ", ") else "none",
                  " (04i expected, group B only: ", if (length(exp_degen)) paste(exp_degen, collapse = ", ") else "none",
                  ")"), "")

  # Variance-to-mean ratios of cell added totals across all group B
  # scenario rows: rpois() should scatter them around 1. Flag a consistent
  # lean above 1 (sign test p < 0.05 with more above, or mean z > 3 SE of
  # the mean, i.e. 3 / sqrt(N)) even if every row passes.
  vr <- do.call(rbind, lapply(tabs, function(x) if ("var_z" %in% names(x)) x[, c("layer", "sample", "cell_var_ratio", "var_z")] else NULL))
  n_above <- sum(vr$cell_var_ratio > 1)
  n_below <- sum(vr$cell_var_ratio < 1)
  sign_p <- binom.test(n_above, n_above + n_below)$p.value
  lean <- (sign_p < 0.05 && n_above > n_below) || mean(vr$var_z) > 3 / sqrt(nrow(vr))
  txt <- c(txt, "## Variance-to-mean ratio of cell added totals (all group B scenario rows)",
           sprintf("  N = %d; mean %.4f; range %.4f-%.4f; above 1: %d, below 1: %d (sign test p = %.3f); mean z %.2f (SE of mean %.2f) -> %s",
                   nrow(vr), mean(vr$cell_var_ratio), min(vr$cell_var_ratio), max(vr$cell_var_ratio),
                   n_above, n_below, sign_p, mean(vr$var_z), 1 / sqrt(nrow(vr)),
                   if (lean) "FLAG: leans above 1" else "no lean"), "")

  # Storage. Planted rows lack the added and non-cell columns; fill with NA.
  st_cols <- c("layer", "sample", "file_mb", "nnz_cells_native", "nnz_cells_sim", "nnz_cells_added",
               "nnz_noncell_native", "nnz_noncell_sim", "nnz_noncell_added")
  st <- do.call(rbind, lapply(tabs, function(x) if ("file_mb" %in% names(x)) {
    x[setdiff(st_cols, names(x))] <- NA
    x[, st_cols]
  } else NULL))
  base_mb <- sum(vapply(SAMPLES, function(s) mb(H$base_file(s)), 0))
  H$save_atomic(st, file.path(out_dir, "storage.csv"), write.csv, row.names = FALSE)
  agg <- aggregate(file_mb ~ layer, st, sum)
  txt <- c(txt, "## Storage (MB)", sprintf("  base files (11 samples): %.0f MB", base_mb),
           capture.output(print(agg, row.names = FALSE)),
           sprintf("  seed %d total (planted + scenarios): %.0f MB", seed, sum(st$file_mb)), "")
  txt <- c(txt, if (!all_pass) "SOME CHECKS FAIL (see pass = FALSE rows above)."
           else if (length(known_txt)) sprintf("ALL OTHER CHECKS PASS; %d KNOWN EXCEPTION(S) (see above).", length(known_txt))
           else "ALL CHECKS PASS.",
           if (lean) "Variance-to-mean ratios lean above 1 (flag; see above)." else "", "Done.")
  H$save_atomic(txt, file.path(out_dir, "summary.txt"), writeLines)
  cat(txt, sep = "\n")
  if (!all_pass) quit(save = "no", status = 1)
  quit(save = "no")
}

s <- as.integer(arg)
if (is.na(s) || !(s %in% SAMPLES) || !nzchar(layer)) stop("Set LAYER and SAMPLE.")
t0 <- Sys.time()
in_B <- s %in% plan$group_B

# ---- Reproduce ---------------------------------------------------------------
if (layer == "reproduce") {
  rl <- Sys.getenv("REPRO_LAYER")
  orig <- H$layer_file(seed, rl, s)
  if (!file.exists(orig)) stop("No stored file to reproduce: ", orig)
  tmp <- tempfile(fileext = ".rds")
  rc <- system2("Rscript", "analysis/04_sim_generate.R",
                env = c(sprintf("SEED=%d", seed), sprintf("LAYER=%s", rl), sprintf("SAMPLE=%d", s),
                        sprintf("OUT_FILE=%s", tmp)))
  same <- rc == 0 && file.exists(tmp) && identical(readRDS(orig), readRDS(tmp))
  res <- data.frame(seed = seed, layer = paste0("reproduce_", rl), sample = s, regenerated_identical = same)
  res$pass <- same
  unlink(tmp)
  res$seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  H$save_atomic(res, file.path(out_dir, sprintf("reproduce_%s_sample%d.csv", rl, s)), write.csv, row.names = FALSE)
  print(res, row.names = FALSE)
  cat("Done.\n")
  quit(save = "no")
}

# ---- Loader guard (2026-10-04) --------------------------------------------------
# load_sim_sample() must take group membership from the plan, not from which
# files exist. H$layer_file is temporarily redirected for one scenario
# (GUARD_SCENARIO, default c6_f0.10) and restored afterwards:
#   group B sample: to a path that does not exist -> must stop ("Missing");
#   group A sample: to an existing file (this sample's base file) -> must
#     stop ("Unexpected"), i.e. a stale scenario file is not used silently.
if (layer == "loader_guard") {
  scen <- Sys.getenv("GUARD_SCENARIO", "c6_f0.10")
  if (!(scen %in% SCEN$name[SCEN$f > 0])) stop("GUARD_SCENARIO must be a scenario with f > 0")
  orig_lf <- H$layer_file
  target <- if (in_B) file.path(tempdir(), "no_such_dir", sprintf("sample%d.rds", s)) else H$base_file(s)
  H$layer_file <- function(seed, layer, s) if (layer == scen) target else orig_lf(seed, layer, s)
  msg <- tryCatch({ H$load_sim_sample(seed, scen, s); "" }, error = conditionMessage)
  H$layer_file <- orig_lf
  expect <- if (in_B) "^Missing scenario file" else "^Unexpected scenario file"
  res <- data.frame(seed = seed, layer = layer, sample = s, group = if (in_B) "B" else "A", scenario = scen,
                    redirected_to = if (in_B) "missing path" else "existing file",
                    errored = nzchar(msg), error_message = msg,
                    restored = identical(H$layer_file, orig_lf))
  res$pass <- res$errored && grepl(expect, msg) && res$restored
  res$seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  H$save_atomic(res, file.path(out_dir, sprintf("loader_guard_sample%d.csv", s)), write.csv, row.names = FALSE)
  print(res, row.names = FALSE)
  cat("Done.\n")
  quit(save = "no")
}

base <- readRDS(H$base_file(s))
cd <- coldata(s)
base_ok <- identical(cd$barcode, colnames(base$cells)) && identical(cd$clean, base$cell_meta$clean)
L <- colSums(base$cells)

if (layer == "planted") {
  pf <- H$layer_file(seed, "planted", s)
  pl <- readRDS(pf)
  dims_ok <- identical(dimnames(pl$cells), dimnames(base$cells)) && identical(dim(pl$cells), dim(base$cells))
  thin_dir <- if (in_B) "down" else "up"
  dd <- summary(drop0(pl$cells - base$cells))
  allowed <- other_dir <- rep(FALSE, nrow(dd))
  zs <- c()
  for (ct in TESTED) {
    cols <- which(cd$clean & cd$celltype == ct)
    p_ct <- plan$planted[plan$planted$celltype == ct, ]
    th <- p_ct[p_ct$direction == thin_dir, ]
    nt <- p_ct[p_ct$direction != thin_dir, ]
    p_own <- 2^-th$abs_log2fc
    in_cols <- dd$j %in% cols
    allowed <- allowed | (in_cols & dd$i %in% th$gene_index)
    other_dir <- other_dir | (in_cols & dd$i %in% nt$gene_index)
    before <- rowSums(base$cells[th$gene_index, cols, drop = FALSE])
    after <- rowSums(pl$cells[th$gene_index, cols, drop = FALSE])
    ok <- before > 0
    zs <- c(zs, (after[ok] - p_own[ok] * before[ok]) / sqrt(before[ok] * p_own[ok] * (1 - p_own[ok])))
  }
  res <- data.frame(seed = seed, layer = layer, sample = s, group = if (in_B) "B" else "A",
                    base_matches_coldata = base_ok, dimnames_identical = dims_ok,
                    thinned_genes = length(zs), max_abs_z = round(max(abs(zs)), 2), z_threshold = round(z_thr(length(zs)), 2),
                    n_abs_z_gt3 = sum(abs(zs) > 3),
                    increases = sum(dd$x > 0), outside_changed = sum(abs(dd$x[!allowed])),
                    other_direction_changed = sum(abs(dd$x[other_dir & !allowed])),
                    file_mb = mb(pf), nnz_cells_native = nnz(base$cells), nnz_cells_sim = nnz(pl$cells))
  res$pass <- base_ok && dims_ok && res$max_abs_z <= res$z_threshold && res$increases == 0 &&
    res$outside_changed == 0 && res$other_direction_changed == 0
} else if (layer == "f0") {
  pl <- readRDS(H$layer_file(seed, "planted", s))
  ld <- H$load_sim_sample(seed, "f0", s)
  f0_files <- length(list.files(file.path(H$SIM$sim_dir, sprintf("seed%d", seed), "f0")))
  res <- data.frame(seed = seed, layer = layer, sample = s, group = if (in_B) "B" else "A",
                    f0_files_on_disk = f0_files,
                    loader_cells_eq_planted = identical(ld$cells, pl$cells),
                    loader_noncell_eq_base = identical(ld$noncell, base$noncell))
  res$pass <- res$f0_files_on_disk == 0 && res$loader_cells_eq_planted && res$loader_noncell_eq_base
} else {
  sc <- SCEN[SCEN$name == layer, ]
  if (nrow(sc) != 1 || sc$f == 0) stop("LAYER must be planted, f0, reproduce, loader_guard or a scenario with f > 0")
  f_sc <- H$layer_file(seed, layer, s)
  if (!in_B) {
    pl <- readRDS(H$layer_file(seed, "planted", s))
    ld <- H$load_sim_sample(seed, layer, s)
    res <- data.frame(seed = seed, layer = layer, sample = s, group = "A",
                      scenario_file_exists = file.exists(f_sc),
                      loader_cells_eq_planted = identical(ld$cells, pl$cells),
                      loader_noncell_eq_base = identical(ld$noncell, base$noncell))
    res$pass <- !res$scenario_file_exists && res$loader_cells_eq_planted && res$loader_noncell_eq_base
  } else {
    # Loader first, then free it before anything else is loaded.
    ld <- H$load_sim_sample(seed, layer, s)
    sim <- readRDS(f_sc)
    loader_eq <- identical(ld$cells, sim$cells) && identical(ld$noncell, sim$noncell)
    rm(ld)
    invisible(gc())
    pl_cells <- readRDS(H$layer_file(seed, "planted", s))$cells
    r <- ref04e(s)
    k <- own_k(sc$f, sc$c, s)
    k_plan <- plan$k$k[plan$k$scenario == layer & plan$k$sample == s]
    q <- plan$q_j[[as.character(s)]]
    # Totals from column / row sums (no full difference matrix).
    n_native <- colSums(base$noncell)
    n_new <- colSums(sim$noncell)
    add_n <- n_new - n_native
    add_nc_genes <- rowSums(sim$noncell) - rowSums(base$noncell)
    A_c <- colSums(sim$cells) - colSums(pl_cells)
    add_c_genes <- rowSums(sim$cells) - rowSums(pl_cells)
    db_nc <- diff_blocks(sim$noncell, base$noncell)
    db_c <- diff_blocks(sim$cells, pl_cells)
    n <- length(A_c)
    mu <- k * sc$c * r$t
    f_c <- mu / (L + mu)
    rho_c <- sc$c * r$t / L
    zc_nc <- z_comp(add_nc_genes, q)
    zc_c <- z_comp(add_c_genes, q)
    cnt <- own_soup(n_new)
    in_sx <- n_new > 0 & n_new < 100
    flag <- own_flag(cnt, if (any(in_sx)) max(n_native[in_sx]) else 0)
    rec <- sim$meta
    # SE-scaled tolerances (4 SE): A_c ~ Poisson(mu), n cells.
    se_mean <- 1 / sqrt(n * mu)
    se_var <- sqrt(2 / (n - 1) + 1 / (n * mu))
    # Exact rounding bound for sum(round(k n)) vs k * sum(n).
    nc_ratio_bound <- 0.5 * sum(n_native > 0) / (k * sum(n_native))
    # Realised median clean-cell f: SE from 200 seeded Poisson redraws.
    set.seed(seed * 1000 + s)
    f_med_null <- replicate(200, { a <- rpois(sum(cd$clean), mu); median(a / (L[cd$clean] + a)) })
    se_fmed <- sd(f_med_null)
    f_real <- median((A_c / (L + A_c))[cd$clean])
    f_exp <- median(f_c[cd$clean])
    gap_own <- mean((f_c * (1 - rho_c))[cd$clean])
    res <- data.frame(
      seed = seed, layer = layer, sample = s, group = "B", base_matches_coldata = base_ok,
      dimnames_identical = identical(dimnames(sim$cells), dimnames(base$cells)) &&
        identical(dimnames(sim$noncell), dimnames(base$noncell)) &&
        identical(dim(sim$cells), dim(base$cells)) && identical(dim(sim$noncell), dim(base$noncell)),
      k_own = signif(k, 6), k_plan_match = isTRUE(abs(k_plan / k - 1) < 1e-9),
      nc_negative = db_nc[["negative"]], nc_totals_exact = all(add_n == round(k * n_native)),
      cell_negative = db_c[["negative"]], n_cells = n, mu = round(mu, 2),
      cell_mean_ratio = round(mean(A_c) / mu, 5), mean_tol = round(4 * se_mean, 5),
      cell_var_ratio = round(var(A_c) / mean(A_c), 4), var_tol = round(4 * se_var, 4),
      var_z = round((var(A_c) / mean(A_c) - 1) / se_var, 2),
      nc_comp_max_z = round(zc_nc[["max_abs_z"]], 2), nc_comp_thr = round(zc_nc[["thr"]], 2),
      cell_comp_max_z = round(zc_c[["max_abs_z"]], 2), cell_comp_thr = round(zc_c[["thr"]], 2),
      ratio_nc = round(sum(add_n) / sum(n_native) / k, 6), ratio_nc_bound = signif(nc_ratio_bound, 3),
      ratio_cells = round(mean(A_c) / (sc$c * r$t) / k, 5),
      f = sc$f, f_med_expected = round(f_exp, 6), f_med_realised = round(f_real, 6),
      f_med_z = round((f_real - mean(f_med_null)) / se_fmed, 2),
      rho_gap_own = signif(gap_own, 5),
      rho_gap_record_match = isTRUE(abs(rec$planted_rho_gap / gap_own - 1) < 1e-9),
      soupx_bc = cnt[["soupx_bc"]], soupx_umis = cnt[["soupx_umis"]], osca_bc = cnt[["osca_bc"]], osca_umis = cnt[["osca_umis"]],
      soup_record_match = all(cnt == unlist(rec[names(cnt)])), soup_range_flag = flag,
      flag_record_match = flag == rec$soup_range_flag, loader_eq_file = loader_eq,
      file_mb = mb(f_sc), nnz_cells_native = nnz(base$cells), nnz_cells_sim = nnz(sim$cells),
      nnz_cells_added = db_c[["added_nnz"]], nnz_noncell_native = nnz(base$noncell),
      nnz_noncell_sim = nnz(sim$noncell), nnz_noncell_added = db_nc[["added_nnz"]])
    res$pass <- base_ok && res$dimnames_identical && res$k_plan_match && res$nc_negative == 0 &&
      res$nc_totals_exact && res$cell_negative == 0 &&
      abs(mean(A_c) / mu - 1) <= 4 * se_mean && abs(var(A_c) / mean(A_c) - 1) <= 4 * se_var &&
      res$nc_comp_max_z <= res$nc_comp_thr && res$cell_comp_max_z <= res$cell_comp_thr &&
      abs(sum(add_n) / sum(n_native) / k - 1) <= nc_ratio_bound &&
      abs(mean(A_c) / (sc$c * r$t) / k - 1) <= 4 * se_mean &&
      abs(f_exp / sc$f - 1) <= 1e-3 && abs(res$f_med_z) <= 4 &&
      res$rho_gap_record_match && res$soup_record_match && res$flag_record_match && res$loader_eq_file
  }
}
res$seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
H$save_atomic(res, file.path(out_dir, sprintf("%s_sample%d.csv", layer, s)), write.csv, row.names = FALSE)
print(res, row.names = FALSE)
cat("Done.\n")
