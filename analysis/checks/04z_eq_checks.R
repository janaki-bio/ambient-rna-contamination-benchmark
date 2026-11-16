# 04z_eq_checks.R
# Phase 4b step 6 (docs/phase4b_design.md B, "Guard tests"; implementation
# note 2026-10-14): checks of the equal-contamination data (c = 6, f = 0.05,
# both groups) before any method touches it. One unit per R process; then
# LAYER=summary. Any failing unit exits 1 (scripts/run_steps.sh stops).
# There is no known-exception mechanism here: a failure stops the work and
# is reported; only the author can decide on it (frozen 4b policy).
#
# Independence, as in 04k: k, q_j, the expected totals, f and the soup-range
# counts are recomputed with this script's own code and constants; t and
# the median clean-cell library come from check 04e's CSVs; barcodes and
# the clean flag from colData read directly from the cache. Shared with
# analysis/sim_helpers.R (sourced into a separate environment H): file paths
# and load_sim_sample() (tested, not trusted).
#
# LAYER=qref: own q_j for all 11 samples: s_j = base non-cell counts in
#   04e's peak window, e = clean erythroid cells (colData) over all 11 base
#   files, q_j = (1 - w) s_j / sum(s_j) + w e. Writes q_own.rds.
# LAYER=added SAMPLE=N: the added layer (eq_added):
#   dims / dimnames = base; added counts non-negative integers; stored q =
#   own q_j (max |diff| < 1e-12); own k = f / (1 - f) med_L / (c t) = meta k
#   (rel 1e-9); RNG seed = 20261003 + 1000 x 9 + N (own formula: seed slot
#   0, layer 9); non-cell added totals == round(k n) exactly; cell totals =
#   cell_added$A_c and consistent with Poisson(k c t) (mean ratio within 1
#   +- 4 / sqrt(n mu), variance / mean within 1 +- 4 sqrt(2 / (n - 1) +
#   1 / (n mu)), as 04k); pooled composition of the cells' and of the
#   non-cell additions vs own q_j (genes with expected >= 50; max |z| <=
#   qnorm(1 - 0.001 / (2 m)), as 04k); median clean-cell f expected = 0.05
#   to 1e-3, realised (base libraries) within 4 SE of 200 seeded Poisson
#   redraws and within 0.05 +- 0.002; soup-range counts and flag (own) =
#   record.
# LAYER=eq SEED=k SAMPLE=N (every sample, both groups) and LAYER=eq_null
#   SAMPLE=N: the scenario file:
#   dims / dimnames = base; cells identical to planted cells (eq) or base
#   cells (eq_null) + cells_added, non-cell identical to base non-cell +
#   noncell_added; cell_added identical to the added layer's; meta: md5 of
#   the added-layer file = the recorded added_file_md5, every added-layer
#   meta column identical (same RNG seed, k, totals: cells and empty
#   droplets carry matching layers), group = plan (eq) / NA (null);
#   realised median added fraction of clean cells on this version's own
#   libraries (own computation) = the recorded value and within 0.05 +-
#   0.002 (STOP outside); load_sim_sample() returns this file's cells and
#   non-cell droplets (both groups; null with seed = NA).
# LAYER=reproduce REPRO_LAYER=<eq_added | eq_c6_f0.05 | eq_null_c6_f0.05>
#   [SEED=k] SAMPLE=N: regenerate with analysis/04_sim_generate.R into a
#   temporary file (OUT_FILE); identical() and md5 equal to the stored file.
# LAYER=summary: every expected row present (11 added, 55 eq, 11 eq_null,
#   the reproduce rows of results/checks/04z_eq_checks/reproduce_list.txt)
#   and passing; realised-f table (realised_f.csv: per sample, seed, group,
#   null, added layer); variance / mean lean test over the 11 added layers
#   (as 04k: flag only); summary.txt. Exits 1 on any failure.
# Output: results/checks/04z_eq_checks/<layer>[_seed<k>]_sample<N>.csv,
#   q_own.rds, realised_f.csv, summary.txt.
# PROFILE=common (opt-in; default "own" unchanged): the same checks on the
#   common-profile control (eqcp_added, eqcp_null_c6_f0.05; docs/decision_log.md,
#   2026-10-17): qref writes the own common q = (1 - w) s-bar + w e (s-bar =
#   mean over the 11 samples of own s_j / sum(s_j)) for every sample, so
#   every later q comparison is against it; RNG = 20261003 + 1000 x 16 + N;
#   added rows also require k identical (rel 1e-9) to the eq added layer's
#   recorded k (same k_j); LAYER=eq_null checks eqcp_null_c6_f0.05; no
#   LAYER=eq; reproduce takes REPRO_LAYER=eqcp_added | eqcp_null_c6_f0.05;
#   summary expects 11 added + 11 null rows + its reproduce_list.txt.
#   Output folder results/checks/04z_eqcp_checks.
# OUT_DIR (opt-in) replaces the output folder (regression of this script).
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -e LAYER=added -e SAMPLE=16 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/04z_eq_checks.R

if (!file.exists(".project-root")) stop("Run this script from the project root.")
suppressPackageStartupMessages(library(Matrix))
H <- new.env()
sys.source("analysis/sim_helpers.R", envir = H)

# ---- Own copies of the constants (design B) ---------------------------------
SAMPLES <- c(16, 33, 34, 35, 24, 25, 28, 17, 29, 36, 37)
ERY <- c("Erythroid1", "Erythroid2", "Erythroid3")
W <- 0.5; C_EQ <- 6; F_EQ <- 0.05; TOL_F <- 0.002
EQ <- "eq_c6_f0.05"; EQN <- "eq_null_c6_f0.05"
CP <- Sys.getenv("PROFILE", "own") == "common"
if (!Sys.getenv("PROFILE", "own") %in% c("own", "common")) stop("PROFILE must be own or common.")
EQCP <- "eqcp_null_c6_f0.05"
own_rng <- function(s) as.integer(20261003L + 1000L * (if (CP) 16L else 9L) + s)
FAIL_BC <- 1e4; FAIL_UMIS <- 1e5
eq_row <- H$SIM$scenarios[H$SIM$scenarios$name == EQ, ]
if (!(eq_row$c == C_EQ && eq_row$f == F_EQ && H$SIM$w == W && identical(H$SIM$samples, SAMPLES) &&
      identical(H$SIM$ery, ERY) && eq_row$rng_layer == 9 && eq_row$groups == "both"))
  stop("sim_helpers.R constants differ from 04z's own copies.")
cp_row <- H$SIM$scenarios[H$SIM$scenarios$name == EQCP, ]
if (CP && !(nrow(cp_row) == 1 && cp_row$c == C_EQ && cp_row$f == F_EQ && cp_row$rng_layer == 16 &&
            cp_row$groups == "both" && cp_row$source == "base" && cp_row$family == "eq"))
  stop("sim_helpers.R common-profile row differs from 04z's own copy.")

out_dir <- Sys.getenv("OUT_DIR", if (CP) "results/checks/04z_eqcp_checks" else "results/checks/04z_eq_checks")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
layer <- Sys.getenv("LAYER")
seed <- as.integer(Sys.getenv("SEED"))
s <- as.integer(Sys.getenv("SAMPLE"))
t0 <- Sys.time()

ref04e <- function(s) {
  r <- read.csv(sprintf("results/checks/04e_empty_droplet_rho/atlas_sample%d.csv", s))
  list(t = r$t_typical, med_L = r$lib_median, lo = r$win_lo, hi = r$win_hi)
}
coldata <- function(s) {
  eh <- suppressMessages(ExperimentHub::ExperimentHub(localHub = TRUE))
  q <- AnnotationHub::query(eh, c("MouseGastrulationData", "atlas"))
  id <- names(q)[q$rdatapath == sprintf("MouseGastrulationData/atlas/1.0.0/coldata-sample%d.rds", s)]
  cd <- as.data.frame(eh[[id]])
  ct <- as.character(cd$celltype)
  clean <- !(is.na(ct) | ct %in% c("Doublet", "Stripped") |
               (as.logical(cd$doublet) %in% TRUE) | (as.logical(cd$stripped) %in% TRUE))
  data.frame(barcode = cd$barcode, celltype = ct, clean = clean, stringsAsFactors = FALSE)
}
own_k <- function(s) { r <- ref04e(s); F_EQ / (1 - F_EQ) * r$med_L / (C_EQ * r$t) }
own_soup <- function(n) {
  sx <- n > 0 & n < 100; os <- n > 0 & n <= 100
  c(soupx_bc = sum(sx), soupx_umis = sum(n[sx]), osca_bc = sum(os), osca_umis = sum(n[os]))
}
own_flag <- function(cnt, max_native_left) {
  if (cnt[["soupx_bc"]] < FAIL_BC || cnt[["soupx_umis"]] < FAIL_UMIS ||
      cnt[["osca_bc"]] < FAIL_BC || cnt[["osca_umis"]] < FAIL_UMIS) "empty"
  else if (max_native_left <= 1) "degenerate" else "ok"
}
z_thr <- function(m) qnorm(1 - 0.001 / (2 * m))
z_comp <- function(added_counts, q) {
  N <- sum(added_counts); ex <- N * q; k <- ex >= 50
  z <- (added_counts[k] - ex[k]) / sqrt(ex[k] * (1 - q[k]))
  c(genes = sum(k), max_abs_z = max(abs(z)), thr = z_thr(sum(k)))
}
is_int_nonneg <- function(m) all(m@x >= 0) && all(m@x == round(m@x))
md5 <- function(f) unname(tools::md5sum(f))
out_csv <- function(res, name) {
  res$seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  H$save_atomic(res, file.path(out_dir, name), write.csv, row.names = FALSE)
  print(res, row.names = FALSE)
  if (!isTRUE(res$pass)) { message("04z ", name, ": FAIL"); quit(save = "no", status = 1) }
  cat("Done.\n"); quit(save = "no")
}

# ---- Own q_j ------------------------------------------------------------------
if (layer == "qref") {
  e_counts <- 0; s_peak <- list()
  for (j in SAMPLES) {
    b <- readRDS(H$base_file(j)); cd <- coldata(j)
    if (!identical(cd$barcode, colnames(b$cells))) stop("base barcodes differ from colData, sample ", j)
    e_counts <- e_counts + as.vector(b$cells %*% as.numeric(cd$clean & cd$celltype %in% ERY))
    r <- ref04e(j); n <- colSums(b$noncell)
    s_peak[[as.character(j)]] <- as.vector(b$noncell %*% as.numeric(n >= r$lo & n <= r$hi))
    rm(b)
  }
  e <- e_counts / sum(e_counts)
  q_own <- lapply(s_peak, function(sp) (1 - W) * sp / sum(sp) + W * e)
  if (CP) {
    sbar <- Reduce(`+`, lapply(s_peak, function(sp) sp / sum(sp))) / length(s_peak)
    q_own <- lapply(s_peak, function(sp) (1 - W) * sbar + W * e)
  }
  H$save_atomic(q_own, file.path(out_dir, "q_own.rds"))
  cat(sprintf("Own q_j for %d samples (sums %s); %d s\nDone.\n", length(q_own),
              paste(signif(vapply(q_own, sum, 0), 12), collapse = ", "),
              round(as.numeric(difftime(Sys.time(), t0, units = "secs")))))
  quit(save = "no")
}

# ---- Added layer ------------------------------------------------------------------
if (layer == "added") {
  q_own <- readRDS(file.path(out_dir, "q_own.rds"))[[as.character(s)]]
  af <- if (CP) H$eqcp_added_file(s) else H$eq_added_file(s)
  ad <- readRDS(af)
  base <- readRDS(H$base_file(s)); cd <- coldata(s)
  base_ok <- identical(cd$barcode, colnames(base$cells)) && identical(cd$clean, base$cell_meta$clean)
  r <- ref04e(s); k <- own_k(s)
  # Common profile: same k_j as the eq added layer (its recorded meta CSV).
  k_eq_ok <- !CP || isTRUE(abs(ad$meta$k / read.csv(sprintf("results/04_sim/%s/added_sample%d.csv", EQ, s))$k - 1) < 1e-9)
  L <- colSums(base$cells); n_native <- colSums(base$noncell)
  dims_ok <- identical(dim(ad$cells_added), dim(base$cells)) && identical(dimnames(ad$cells_added), dimnames(base$cells)) &&
    identical(dim(ad$noncell_added), dim(base$noncell)) && identical(dimnames(ad$noncell_added), dimnames(base$noncell))
  add_n <- colSums(ad$noncell_added)
  A_c <- colSums(ad$cells_added)
  n <- length(A_c); mu <- k * C_EQ * r$t
  se_mean <- 1 / sqrt(n * mu); se_var <- sqrt(2 / (n - 1) + 1 / (n * mu))
  zc_nc <- z_comp(rowSums(ad$noncell_added), q_own)
  zc_c <- z_comp(rowSums(ad$cells_added), q_own)
  f_c <- mu / (L + mu)
  set.seed(1000 * 9 + s)
  f_med_null <- replicate(200, { a <- rpois(sum(cd$clean), mu); median(a / (L[cd$clean] + a)) })
  f_real <- median((A_c / (L + A_c))[cd$clean]); f_exp <- median(f_c[cd$clean])
  n_new <- n_native + add_n
  cnt <- own_soup(n_new); in_sx <- n_new > 0 & n_new < 100
  flag <- own_flag(cnt, if (any(in_sx)) max(n_native[in_sx]) else 0)
  rec <- ad$meta
  res <- data.frame(layer = "added", seed = NA, sample = s, group = NA, base_matches_coldata = base_ok,
    dims_dimnames = dims_ok, nonneg_integer = is_int_nonneg(ad$cells_added) && is_int_nonneg(ad$noncell_added),
    q_max_diff = signif(max(abs(ad$q - q_own)), 3), k_own = signif(k, 6), k_match = isTRUE(abs(rec$k / k - 1) < 1e-9),
    rng_seed = rec$rng_seed, rng_match = identical(as.integer(rec$rng_seed), own_rng(s)),
    nc_totals_exact = all(add_n == round(k * n_native)),
    A_c_match = identical(as.numeric(A_c), as.numeric(ad$cell_added$A_c)),
    n_cells = n, mu = round(mu, 2), cell_mean_ratio = round(mean(A_c) / mu, 5), mean_tol = round(4 * se_mean, 5),
    cell_var_ratio = round(var(A_c) / mean(A_c), 4), var_tol = round(4 * se_var, 4),
    var_z = round((var(A_c) / mean(A_c) - 1) / se_var, 2),
    nc_comp_genes = zc_nc[["genes"]], nc_comp_max_z = round(zc_nc[["max_abs_z"]], 2), nc_comp_thr = round(zc_nc[["thr"]], 2),
    cell_comp_genes = zc_c[["genes"]], cell_comp_max_z = round(zc_c[["max_abs_z"]], 2), cell_comp_thr = round(zc_c[["thr"]], 2),
    f_med_expected = round(f_exp, 6), f_med_realised = round(f_real, 6),
    f_med_z = round((f_real - mean(f_med_null)) / sd(f_med_null), 2),
    f_record_match = isTRUE(all.equal(rec$f_median_clean_realised, f_real, tolerance = 1e-12)),
    soup_record_match = all(cnt == unlist(rec[names(cnt)])), soup_range_flag = flag,
    flag_record_match = flag == rec$soup_range_flag, file_mb = round(file.size(af) / 2^20, 1))
  if (CP) res$k_equals_eq_layer <- k_eq_ok
  res$pass <- k_eq_ok && base_ok && dims_ok && res$nonneg_integer && max(abs(ad$q - q_own)) < 1e-12 && res$k_match &&
    res$rng_match && res$nc_totals_exact && res$A_c_match &&
    abs(mean(A_c) / mu - 1) <= 4 * se_mean && abs(var(A_c) / mean(A_c) - 1) <= 4 * se_var &&
    res$nc_comp_max_z <= res$nc_comp_thr && res$cell_comp_max_z <= res$cell_comp_thr &&
    abs(f_exp / F_EQ - 1) <= 1e-3 && abs(res$f_med_z) <= 4 && abs(f_real - F_EQ) <= TOL_F &&
    res$f_record_match && res$soup_record_match && res$flag_record_match
  out_csv(res, sprintf("added_sample%d.csv", s))
}

# ---- Scenario files (eq per seed; eq_null) -------------------------------------
if (layer %in% c("eq", "eq_null")) {
  is_null <- layer == "eq_null"
  if (CP && !is_null) stop("PROFILE=common has no LAYER=eq (null version only).")
  scen <- if (CP) EQCP else if (is_null) EQN else EQ
  if (!is_null && is.na(seed)) stop("Set SEED for LAYER=eq.")
  f_sc <- if (is_null) H$null_file(scen, s) else H$layer_file(seed, EQ, s)
  grp <- if (is_null) NA_character_ else if (s %in% readRDS(H$plan_file(seed))$group_B) "B" else "A"
  # Loader first (both groups; null with seed = NA), then freed.
  ld <- H$load_sim_sample(if (is_null) NA else seed, scen, s)
  sim <- readRDS(f_sc)
  loader_ok <- identical(ld$cells, sim$cells) && identical(ld$noncell, sim$noncell) && "A_c" %in% names(ld$cell_meta)
  rm(ld); invisible(gc())
  af <- if (CP) H$eqcp_added_file(s) else H$eq_added_file(s)
  ad <- readRDS(af)
  base <- readRDS(H$base_file(s)); cd <- coldata(s)
  base_ok <- identical(cd$barcode, colnames(base$cells)) && identical(cd$clean, base$cell_meta$clean)
  dims_ok <- identical(dim(sim$cells), dim(base$cells)) && identical(dimnames(sim$cells), dimnames(base$cells)) &&
    identical(dim(sim$noncell), dim(base$noncell)) && identical(dimnames(sim$noncell), dimnames(base$noncell))
  nc_ok <- identical(sim$noncell, base$noncell + ad$noncell_added)
  sim$noncell <- NULL; base$noncell <- NULL; ad$noncell_added <- NULL; invisible(gc())
  cells0 <- if (is_null) base$cells else readRDS(H$layer_file(seed, "planted", s))$cells
  base$cells <- NULL
  cells_ok <- identical(sim$cells, cells0 + ad$cells_added)
  sim$cells <- NULL; ad$cells_added <- NULL; invisible(gc())
  A_c <- ad$cell_added$A_c
  L_own <- colSums(cells0)
  f_own <- median((A_c / (L_own + A_c))[cd$clean])
  rm(cells0); invisible(gc())
  rec <- sim$meta
  meta_cols_ok <- all(vapply(names(ad$meta), function(nm) identical(rec[[nm]], ad$meta[[nm]]), TRUE))
  res <- data.frame(layer = layer, seed = if (is_null) NA else seed, sample = s, group = grp,
    base_matches_coldata = base_ok, dims_dimnames = dims_ok, cells_eq_source_plus_added = cells_ok,
    noncell_eq_base_plus_added = nc_ok, cell_added_identical = identical(sim$cell_added, ad$cell_added),
    added_md5_match = identical(rec$added_file_md5, md5(af)), added_meta_identical = meta_cols_ok,
    rng_seed = rec$rng_seed, rng_match = identical(as.integer(rec$rng_seed), own_rng(s)),
    group_record_match = identical(as.character(rec$group), grp) || (is.na(grp) && is.na(rec$group)),
    f_realised_own_L = round(f_own, 6), f_dev = round(f_own - F_EQ, 6),
    f_within_tol = abs(f_own - F_EQ) <= TOL_F,
    f_record_match = isTRUE(all.equal(rec$f_median_clean_realised_own_L, f_own, tolerance = 1e-12)),
    loader_eq_file = loader_ok, file_mb = round(file.size(f_sc) / 2^20, 1))
  res$pass <- base_ok && dims_ok && cells_ok && nc_ok && res$cell_added_identical && res$added_md5_match &&
    meta_cols_ok && res$rng_match && res$group_record_match && res$f_within_tol && res$f_record_match && loader_ok
  out_csv(res, if (is_null) sprintf("eq_null_sample%d.csv", s) else sprintf("eq_seed%d_sample%d.csv", seed, s))
}

# ---- Regeneration identity ----------------------------------------------------
if (layer == "reproduce") {
  rl <- Sys.getenv("REPRO_LAYER")
  if (CP != (rl %in% c("eqcp_added", EQCP))) stop("REPRO_LAYER ", rl, " does not match PROFILE")
  orig <- switch(rl, eq_added = H$eq_added_file(s), eq_c6_f0.05 = H$layer_file(seed, EQ, s),
                 eq_null_c6_f0.05 = H$null_file(EQN, s), eqcp_added = H$eqcp_added_file(s),
                 eqcp_null_c6_f0.05 = H$null_file(EQCP, s),
                 stop("REPRO_LAYER must be eq_added, eq_c6_f0.05, eq_null_c6_f0.05, eqcp_added or eqcp_null_c6_f0.05"))
  if (!file.exists(orig)) stop("No stored file to reproduce: ", orig)
  tmp <- tempfile(fileext = ".rds")
  env <- c(if (rl == "eq_c6_f0.05") sprintf("SEED=%d", seed), sprintf("LAYER=%s", rl), sprintf("SAMPLE=%d", s),
           sprintf("OUT_FILE=%s", tmp))
  rc <- system2("Rscript", "analysis/04_sim_generate.R", env = env)
  same <- rc == 0 && file.exists(tmp) && identical(readRDS(orig), readRDS(tmp))
  same_md5 <- rc == 0 && file.exists(tmp) && identical(md5(orig), md5(tmp))
  unlink(tmp)
  res <- data.frame(layer = paste0("reproduce_", rl), seed = if (rl == "eq_c6_f0.05") seed else NA, sample = s,
                    group = NA, regenerated_identical = same, md5_identical = same_md5)
  res$pass <- same && same_md5
  out_csv(res, sprintf("reproduce_%s%s_sample%d.csv", rl, if (rl == "eq_c6_f0.05") paste0("_seed", seed) else "", s))
}

# ---- Summary -----------------------------------------------------------------
if (layer == "summary") {
  rl <- readLines(file.path(out_dir, "reproduce_list.txt"))
  expected <- c(sprintf("added_sample%d.csv", SAMPLES),
                if (!CP) as.vector(outer(SAMPLES, 1:5, function(s, k) sprintf("eq_seed%d_sample%d.csv", k, s))),
                sprintf("eq_null_sample%d.csv", SAMPLES), rl)
  missing <- expected[!file.exists(file.path(out_dir, expected))]
  rd <- function(f) read.csv(file.path(out_dir, f), stringsAsFactors = FALSE)
  have <- setdiff(expected, missing)
  pass <- vapply(have, function(f) isTRUE(rd(f)$pass), FALSE)
  ad <- do.call(rbind, lapply(sprintf("added_sample%d.csv", SAMPLES), rd))
  eqs <- do.call(rbind, lapply(intersect(have, grep("^eq_", expected, value = TRUE)), function(f) rd(f)))
  rp <- do.call(rbind, lapply(intersect(have, rl), rd))
  rf <- rbind(data.frame(version = "added layer (base L)", seed = NA, sample = ad$sample, group = NA,
                         f_realised = ad$f_med_realised),
              data.frame(version = ifelse(eqs$layer == "eq_null", "eq_null (base L)", "eq (planted L)"),
                         seed = eqs$seed, sample = eqs$sample, group = eqs$group, f_realised = eqs$f_realised_own_L))
  rf$dev <- rf$f_realised - F_EQ
  H$save_atomic(rf, file.path(out_dir, "realised_f.csv"), write.csv, row.names = FALSE)
  if (!CP) {
    wide <- reshape(rf[rf$version == "eq (planted L)", c("sample", "seed", "f_realised")], idvar = "sample",
                    timevar = "seed", direction = "wide")
    grp_tab <- reshape(rf[rf$version == "eq (planted L)", c("sample", "seed", "group")], idvar = "sample",
                       timevar = "seed", direction = "wide")
  }
  n_above <- sum(ad$cell_var_ratio > 1); n_below <- sum(ad$cell_var_ratio < 1)
  sign_p <- binom.test(n_above, n_above + n_below)$p.value
  lean <- (sign_p < 0.05 && n_above > n_below) || mean(ad$var_z) > 3 / sqrt(nrow(ad))
  all_ok <- !length(missing) && all(pass)
  txt <- c(sprintf("# 04z equal-contamination checks%s (%s UTC)", if (CP) ", common-profile control" else "", format(Sys.time(), tz = "UTC")),
           sprintf("Rows expected %d, present %d, missing %d%s; failing %d%s", length(expected), length(have),
                   length(missing), if (length(missing)) paste0(" (", paste(missing, collapse = ", "), ")") else "",
                   sum(!pass), if (any(!pass)) paste0(" (", paste(names(pass)[!pass], collapse = ", "), ")") else ""), "",
           sprintf("## Added layers (one draw per sample; RNG layer %d, seed slot 0)", if (CP) 16L else 9L),
           capture.output(print(ad[, c("sample", "rng_seed", "k_own", "n_cells", "mu", "cell_mean_ratio", "mean_tol",
                                       "cell_var_ratio", "var_tol", "var_z", "nc_comp_genes", "nc_comp_max_z", "nc_comp_thr",
                                       "cell_comp_genes", "cell_comp_max_z", "cell_comp_thr", "f_med_realised", "f_med_z",
                                       "soup_range_flag", "pass")], row.names = FALSE)), "",
           sprintf("Variance / mean of cell added totals (11 added layers): mean %.4f, range %.4f-%.4f; above 1: %d, below: %d (sign test p = %.3f); mean z %.2f (SE %.2f) -> %s",
                   mean(ad$cell_var_ratio), min(ad$cell_var_ratio), max(ad$cell_var_ratio), n_above, n_below, sign_p,
                   mean(ad$var_z), 1 / sqrt(nrow(ad)), if (lean) "FLAG: leans above 1" else "no lean"), "",
           sprintf("## Realised median added fraction of clean cells (target %.2f +- %.3f)", F_EQ, TOL_F),
           if (!CP) c("### eq_c6_f0.05, planted libraries (columns = seeds)", capture.output(print(wide, row.names = FALSE)),
                      "### group per seed", capture.output(print(grp_tab, row.names = FALSE))),
           "### eq_null (base libraries) and added layer (base libraries)",
           capture.output(print(rf[rf$version != "eq (planted L)", c("version", "sample", "f_realised", "dev")], row.names = FALSE)),
           sprintf("All versions: deviation from 0.05 %.6f to %.6f (tolerance +- %.3f)", min(rf$dev), max(rf$dev), TOL_F), "",
           "## Scenario files: identity, matching layers, loader (all rows)",
           sprintf("  %d rows; all identity / meta / loader / f checks pass: %s", nrow(eqs), all(eqs$pass)), "",
           "## Regeneration identity", capture.output(print(rp, row.names = FALSE)), "",
           if (all_ok) "ALL CHECKS PASS." else "SOME CHECKS FAIL OR ROWS ARE MISSING (stop and review).",
           if (lean) "Variance / mean leans above 1 (flag)." else "", "Done.")
  H$save_atomic(txt, file.path(out_dir, "summary.txt"), writeLines)
  cat(txt, sep = "\n")
  if (!all_ok) quit(save = "no", status = 1)
  quit(save = "no")
}
stop("Set LAYER to qref, added, eq, eq_null, reproduce or summary.")
