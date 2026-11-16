# 04b_null_de.R
# Phase 4b step 8, part B (docs/phase4b_design.md B; docs/decision_log.md,
# 2026-10-16): null DE for every method on a null version, 10 splits x 4
# tested types = 40 runs per method, primary model ~ stage + batch + group,
# edgeR legacy = FALSE, FDR 0.05 (the shared de_pseudobulk()).
#
# SCENARIO=null_f0 (base data, no added soup: every method's own f = 0
#   null) or eq_null_c6_f0.05 (base data + the equal-contamination layer)
#   or eqcp_null_c6_f0.05 (base data + the common-profile control layer;
#   docs/decision_log.md, 2026-10-17).
# METHODS (default: the seven Phase 4 methods and the three FastCAR
#   variants). Inputs: per-sample results under seed0/ of
#   04_methods_sample.R and 04b_fastcar_sample.R. A method that failed on
#   any sample fails all 40 runs (one row in failures.csv, no runs).
# Methods are applied as in 04_methods_de.R: osca_filter / osca_control
#   remove genes from the "none" DE afterwards (OSCA profiles of the 11
#   samples); osca_subtract subtracts before DE; the others are DE on their
#   own pseudo-bulks.
# Splits: the 10 Phase 4 null splits as stored by 04_null.R
#   (data/intermediate/04_null/de_tables.rds: group B, pool-24-heavy side),
#   so the runs are those of the Phase 4 null.
# Regression (always, SCENARIO=null_f0, method none): every one of the 40
#   DE tables must be identical() to the stored 04_null.R table (stop
#   otherwise); i.e. the stored Phase 4 null is reproduced. Row names only
#   may differ: the new ones must be exactly genes$ensembl, the stored ones
#   exactly "1".."n"; identical() is applied with the stored row names put
#   in (docs/decision_log.md, 2026-10-16; checks/04zh_step8_null_rownames_diag.R).
# Per run: calls at FDR <= 0.05, direction (up in group B; up in the
#   pool-24-heavy group), ambient enrichment r = q / p_T of the calls (q =
#   mean over the 11 samples of 0.5 s_j / sum(s_j) + 0.5 e, the
#   equal-contamination soup; r >= 10 counted), Hb calls (wide flag).
#   logFC shift vs none (same split and type) by r band, genes tested in
#   both.
# Outputs: results/04b_null/<SCENARIO>/runs.csv, calls.csv, failures.csv,
#   logfc_shift.csv, summary.txt.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp -e SCENARIO=null_f0 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/04b_null_de.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
scenario <- Sys.getenv("SCENARIO")
if (!(scenario %in% c("null_f0", "eq_null_c6_f0.05", "eqcp_null_c6_f0.05"))) stop("SCENARIO must be null_f0, eq_null_c6_f0.05 or eqcp_null_c6_f0.05")
ALL_METHODS <- c("none", "osca_filter", "osca_control", "osca_subtract", "soupx_auto", "soupx_hb", "decontx")
FASTCAR <- c(fastcar_primary = "primary", fastcar_secondary = "secondary", fastcar_recommended = "recommended")
methods <- strsplit(Sys.getenv("METHODS", paste(c(ALL_METHODS, names(FASTCAR)), collapse = ",")), ",")[[1]]
if (!all(methods %in% c(ALL_METHODS, names(FASTCAR)))) stop("Unknown method: ", paste(setdiff(methods, c(ALL_METHODS, names(FASTCAR))), collapse = ", "))
POST_DE <- c("osca_filter", "osca_control")
OSCA <- c("osca_filter", "osca_control", "osca_subtract")
RHO <- c(soupx_auto = "soupx", soupx_hb = "soupx_hb", decontx = "decontx")
res_dir <- if (nzchar(Sys.getenv("RES_DIR"))) Sys.getenv("RES_DIR") else file.path("results/04b_null", scenario)
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
secs <- function() round(as.numeric(difftime(Sys.time(), t0, units = "secs")))

sh <- readRDS(shared_file())
genes <- sh$genes
meta <- sh$meta
hb_idx <- hb_marker_index(genes$symbol)
hb_wide <- grepl("^Hb[ab]-", genes$symbol) | grepl("^Hbq1[ab]$", genes$symbol)
pool24 <- meta$sample[meta$pool == 24]
q_all <- Reduce(`+`, lapply(SIM$samples, function(s) { sp <- sh$soup_peak[[as.character(s)]]; (1 - SIM$w) * sp / sum(sp) + SIM$w * sh$e })) / length(SIM$samples)
stored <- readRDS("data/intermediate/04_null/de_tables.rds")
splits <- stored$splits
if (length(splits) != 10) stop("Expected 10 stored null splits")

# Per-sample inputs.
dat <- lapply(SIM$samples, function(s) {
  f <- file.path("data/intermediate/04_methods/seed0", scenario, sprintf("sample%d.rds", s))
  if (!file.exists(f)) stop("Missing ", f)
  x <- readRDS(f)
  if (!identical(as.integer(c(x$seed, x$sample)), c(0L, as.integer(s))) || !identical(x$scenario, scenario)) stop("File does not match: ", f)
  for (m in intersect(methods, names(FASTCAR))) {
    ff <- file.path("data/intermediate/04b_fastcar", FASTCAR[[m]], "seed0", scenario, sprintf("sample%d.rds", s))
    if (!file.exists(ff)) stop("Missing ", ff)
    v <- readRDS(ff)
    if (!identical(as.integer(c(v$seed, v$sample)), c(0L, as.integer(s))) || !identical(v$scenario, scenario) || !identical(v$variant, FASTCAR[[m]]))
      stop("File does not match: ", ff)
    x$pb[[m]] <- v$pb
    x$fastcar[[m]] <- list(ok = isTRUE(v$ok), error = v$outcome)
  }
  x
})
names(dat) <- as.character(SIM$samples)

failure <- function(m) {
  if (m == "none") return(NULL)
  if (m %in% OSCA) {
    bad <- names(dat)[vapply(dat, function(y) sum(y$ambient_osca) == 0, TRUE)]
    reason <- "undefined OSCA profile (no UMIs in <= 100)"
  } else if (m %in% names(FASTCAR)) {
    bad <- names(dat)[!vapply(dat, function(y) isTRUE(y$fastcar[[m]]$ok), TRUE)]
    reason <- paste(unique(vapply(dat[bad], function(y) y$fastcar[[m]]$error, "")), collapse = " | ")
  } else {
    bad <- names(dat)[!vapply(dat, function(y) isTRUE(y[[RHO[[m]]]]$ok), TRUE)]
    reason <- paste(unique(vapply(dat[bad], function(y) y[[RHO[[m]]]]$error, "")), collapse = " | ")
  }
  if (!length(bad)) return(NULL)
  data.frame(scenario = scenario, method = m, failed_samples = paste(bad, collapse = ","), reason = reason, stringsAsFactors = FALSE)
}
pb_mat <- function(key, ct) {
  x <- vapply(dat, function(y) y$pb[[key]][, ct], numeric(nrow(genes)))
  colnames(x) <- as.character(SIM$samples)
  x
}
amb <- vapply(dat, function(y) y$ambient_osca, numeric(nrow(genes)))
rband <- function(r) as.character(cut(r, c(-Inf, 1, 3, 10, Inf), right = FALSE, labels = c("r<1", "1<=r<3", "3<=r<10", "r>=10")))

runs <- list(); calls <- list(); fails <- list(); shifts <- list(); de_cache <- list()
regress_n <- 0L
pb_cols <- list()   # sample (column) names of the matrix each run's DE used; checked before any output
for (m in methods) {
  fl <- failure(m)
  if (!is.null(fl)) { fails[[length(fails) + 1]] <- fl; next }
  for (sp in splits) {
    cd <- de_coldata(SIM$samples, meta, sp$group_B)
    for (ct in SIM$tested) {
      pb <- pb_mat(if (m %in% c(POST_DE, "osca_subtract")) "none" else m, ct)
      keep_m <- rep(TRUE, nrow(genes))
      if (m == "osca_filter") keep_m <- osca_filter_keep(pb, amb)$keep
      if (m == "osca_control") keep_m <- osca_control_keep(pb, amb, hb_idx)$keep
      if (m == "osca_subtract") {
        # osca_subtract() drops dimnames; restore the matrix's own (docs/decision_log.md, 2026-10-16).
        cn <- colnames(pb); rn <- rownames(pb)
        pb <- osca_subtract(pb, amb, hb_idx)
        colnames(pb) <- cn; rownames(pb) <- rn
      }
      key <- paste(sp$split, if (m %in% POST_DE) "none" else m, ct)
      if (is.null(de_cache[[key]])) de_cache[[key]] <- de_pseudobulk(pb, cd)$table
      tab <- de_cache[[key]]
      pb_cols[[length(pb_cols) + 1]] <- list(method = m, run = paste(sp$split, ct), cols = colnames(pb))
      if (m == "none" && scenario == "null_f0") {
        ref <- stored$tables[[sprintf("split%d|%s", sp$split, ct)]]
        # Row names only may differ (docs/decision_log.md, 2026-10-16): these pseudo-bulks
        # carry Ensembl IDs, 04_null.R's stored tables "1".."n".
        if (!identical(rownames(tab), genes$ensembl) || !identical(rownames(ref), as.character(seq_len(nrow(ref)))))
          stop("Regression: null_f0 none, split ", sp$split, ", ", ct, ": unexpected row names")
        tab_cmp <- tab
        rownames(tab_cmp) <- rownames(ref)
        if (!identical(tab_cmp, ref)) stop("Regression: null_f0 none, split ", sp$split, ", ", ct, " differs from the stored 04_null.R table")
        regress_n <- regress_n + 1L
      }
      called <- which(tab$tested & tab$FDR <= DE$fdr & keep_m)
      p_T <- sh$types[[ct]]$p_T
      r <- ifelse(p_T > 0, q_all / p_T, Inf)
      up_B <- tab$logFC > 0
      up_heavy <- if (sp$heavy_is_B) up_B else !up_B
      runs[[length(runs) + 1]] <- data.frame(
        scenario = scenario, method = m, split = sp$split, celltype = ct, pool24_heavy_is_B = sp$heavy_is_B,
        n_tested = sum(tab$tested & keep_m), n_calls = length(called), calls_up_in_B = sum(up_B[called]),
        calls_up_in_pool24_heavy = sum(up_heavy[called]), calls_r_ge10 = sum(r[called] >= 10), calls_hb = sum(hb_wide[called]),
        min_FDR = min(tab$FDR[tab$tested & keep_m], na.rm = TRUE), stringsAsFactors = FALSE)
      if (length(called)) calls[[length(calls) + 1]] <- data.frame(
        scenario = scenario, method = m, split = sp$split, celltype = ct, gene_index = called, symbol = genes$symbol[called],
        logFC = tab$logFC[called], FDR = tab$FDR[called], up_in_B = up_B[called], up_in_pool24_heavy = up_heavy[called],
        pool24_heavy_is_B = sp$heavy_is_B, r = r[called], hb = hb_wide[called], stringsAsFactors = FALSE)
      if (!(m %in% c("none", POST_DE))) {
        b <- de_cache[[paste(sp$split, "none", ct)]]
        if (!is.null(b)) {
          ok <- tab$tested & b$tested; d <- tab$logFC - b$logFC; g <- rband(r)
          for (k in sort(unique(g[ok]))) { w <- ok & g == k
            shifts[[length(shifts) + 1]] <- data.frame(scenario = scenario, method = m, split = sp$split, celltype = ct, r_band = k,
              n = sum(w), median_shift = median(d[w]), mean_shift = mean(d[w]), stringsAsFactors = FALSE) }
        }
      }
    }
  }
}
# Guard before any output: every non-failed method has all 40 split x type
# runs, once each, and every run used the same sample (column) names.
failed_m <- vapply(fails, function(x) x$method, "")
expected_runs <- as.vector(outer(vapply(splits, function(x) as.character(x$split), ""), SIM$tested, paste))
if (!length(pb_cols) || is.null(pb_cols[[1]]$cols)) stop("Guard: no runs, or the first run's matrix has no column names")
for (m in setdiff(methods, failed_m)) {
  e <- Filter(function(x) x$method == m, pb_cols)
  got <- vapply(e, function(x) x$run, "")
  if (length(got) != 40 || anyDuplicated(got) || !setequal(got, expected_runs))
    stop("Guard: method ", m, " has ", length(unique(got)), " distinct of 40 split x type runs (", length(got), " in total)")
  if (!all(vapply(e, function(x) identical(x$cols, pb_cols[[1]]$cols), TRUE)))
    stop("Guard: method ", m, ": sample (column) names differ from the first run's")
}
runs <- do.call(rbind, runs)
calls <- if (length(calls)) do.call(rbind, calls) else data.frame()
fails <- if (length(fails)) do.call(rbind, fails) else data.frame(scenario = character(), method = character(), failed_samples = character(), reason = character())
shifts <- if (length(shifts)) do.call(rbind, shifts) else data.frame()
save_atomic(runs, file.path(res_dir, "runs.csv"), write.csv, row.names = FALSE)
save_atomic(calls, file.path(res_dir, "calls.csv"), write.csv, row.names = FALSE)
save_atomic(fails, file.path(res_dir, "failures.csv"), write.csv, row.names = FALSE)
save_atomic(shifts, file.path(res_dir, "logfc_shift.csv"), write.csv, row.names = FALSE)

per_m <- do.call(rbind, lapply(split(runs, runs$method), function(x) data.frame(
  method = x$method[1], runs = nrow(x), runs_with_call = sum(x$n_calls > 0), calls = sum(x$n_calls),
  up_in_B = sum(x$calls_up_in_B), up_in_pool24_heavy = sum(x$calls_up_in_pool24_heavy), r_ge10 = sum(x$calls_r_ge10),
  hb = sum(x$calls_hb), runs_with_call_heavy_B = sum(x$n_calls > 0 & x$pool24_heavy_is_B),
  runs_with_call_heavy_A = sum(x$n_calls > 0 & !x$pool24_heavy_is_B))))
per_m <- per_m[order(match(per_m$method, methods)), ]
pr <- function(x) capture.output(print(x, row.names = FALSE))
txt <- c(sprintf("# Null DE for every method, %s (%s UTC)", scenario, format(Sys.time(), tz = "UTC")),
         sprintf("Methods: %s; 10 stored Phase 4 null splits x 4 types", paste(methods, collapse = ", ")),
         if (scenario == "null_f0") sprintf("Regression: none reproduces the stored 04_null.R tables in %d / 40 runs (identical())", regress_n),
         "", "## Tool failures (all 40 runs of the method)", if (nrow(fails)) pr(fails) else "  none", "",
         "## Per method (no result is scored here; E1 compares with null_f0 in the statement step)", pr(per_m), "",
         sprintf("%d s", secs()), "Done.")
save_atomic(txt, file.path(res_dir, "summary.txt"), writeLines)
cat(txt, sep = "\n")
