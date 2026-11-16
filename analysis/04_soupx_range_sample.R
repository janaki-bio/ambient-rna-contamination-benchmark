# 04_soupx_range_sample.R
# Phase 4, Step 4.6, sensitivity set 3 (docs/phase4_design.md section 4):
# SoupX automatic and marker-guided with other soup ranges. One sample of
# one scenario per R process; data loaded once for both variants.
#
# SEED=<k> SCENARIO=<f0 or a scenario> SAMPLE=<N> VARIANTS=<peak,low10>:
#   peak:  the empty-droplet peak window. Check 04r showed the 04e rule
#          misidentifies the peak on contaminated data (13 of 77 sample x
#          scenario combinations work), so (decided 2026-10-06) group B at
#          f > 0 uses the true window [lo + round(k lo), hi + round(k hi)]:
#          exactly the barcodes of the native window (native window x
#          (1 + k_j)); a best case, it uses the true k_j. f0 (and group A,
#          which reuses f0) uses the native window (04e rule, base file).
#          Inclusive bounds (lo <= UMIs <= hi).
#   low10: 0 < UMIs < 10 (SoupX soupRange = c(0, 10), Phase 3 check 03c).
#          Run on f0 and the c = 6 scenarios only. For a group B scenario
#          it runs only if 04r found the range defined in every group B
#          sample of that seed x scenario (results/checks/04r_soup_window/
#          low10_per_seed.csv); otherwise a failure record is written
#          without running SoupX ("empty 0-10 range (04r)"), so the DE step
#          scores it as a tool failure (design section 7).
# Either variant: a range with < 10,000 barcodes or < 100,000 UMIs (design
# section 7 rule) is a failure on this sample; SoupX is not run.
# SoupX steps, clusters and rounding seeds (rng_seed(seed, 60 / 61, sample))
# exactly as analysis/04_methods_sample.R, so differences from the primary
# run come from the soup range only.
# Writes data/intermediate/04_sens/soupx_<variant>/seed<k>/<scenario>/
# sample<N>.rds (seed, scenario, sample, group, variant, soup_range, pb =
# list(soupx_auto, soupx_hb), soupx, soupx_hb, count_check), read by
# analysis/04_methods_de.R with SOUPX_IN_DIR; and a one-line CSV in
# results/04_sens/soupx_<variant>/per_sample/seed<k>/<scenario>/sample<N>.csv
# (count check for 04_grid_summary.R via CC_DIR).
#
#   docker run --rm --name ambient-sxr --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e SEED=1 -e SCENARIO=c6_f0.10 -e SAMPLE=33 -e VARIANTS=peak,low10 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/04_soupx_range_sample.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
seed <- as.integer(Sys.getenv("SEED"))
scenario <- Sys.getenv("SCENARIO")
s <- as.integer(Sys.getenv("SAMPLE"))
variants <- strsplit(Sys.getenv("VARIANTS", "peak,low10"), ",")[[1]]
if (is.na(seed) || is.na(s) || !(s %in% SIM$samples) || !nzchar(scenario)) stop("Set SEED, SCENARIO and SAMPLE.")
if (!all(variants %in% c("peak", "low10"))) stop("VARIANTS must be peak and / or low10")
i_sc <- scenario_index(scenario)
c_sc <- SIM$scenarios$c[i_sc]; f_sc <- SIM$scenarios$f[i_sc]
if ("low10" %in% variants && f_sc > 0 && c_sc != 6) stop("low10 runs only on f0 and c = 6 scenarios")
t0 <- Sys.time()
secs <- function() round(as.numeric(difftime(Sys.time(), t0, units = "secs")))

genes <- readRDS(shared_file())$genes
plan <- readRDS(plan_file(seed))
in_B <- s %in% plan$group_B
group <- if (in_B) "B" else "A"
if (f_sc > 0 && !in_B) stop("Group A at f > 0 reuses its f0 result; run f0 instead.")
bw <- readRDS(base_file(s))$window
k <- 0
if (f_sc > 0) {
  kr <- plan$k[plan$k$scenario == scenario & plan$k$sample == s, ]
  if (nrow(kr) != 1) stop("No k in the plan for ", scenario, ", sample ", s)
  k <- kr$k
}
ranges <- list(peak = c(lo = bw$lo + round(k * bw$lo), hi = bw$hi + round(k * bw$hi)),   # inclusive
               low10 = c(lo = 1, hi = 9))                                                  # 0 < n < 10

skip_low10 <- ""
if ("low10" %in% variants && f_sc > 0) {
  lp <- read.csv("results/checks/04r_soup_window/low10_per_seed.csv", stringsAsFactors = FALSE)
  r <- lp[lp$seed == seed & lp$scenario == scenario, ]
  if (nrow(r) != 1) stop("No 04r row for seed ", seed, ", ", scenario)
  if (!isTRUE(r$defined)) skip_low10 <- paste0("empty 0-10 range (04r) in group B sample(s) ", r$empty_B, "; not run")
}

d <- load_sim_sample(seed, scenario, s)
cells <- d$cells; noncell <- d$noncell; cell_meta <- d$cell_meta
rm(d)
rownames(cells) <- rownames(noncell) <- genes$ensembl
clusters <- ifelse(is.na(cell_meta$celltype), "unlabelled", cell_meta$celltype)
hb_genes <- genes$ensembl[hb_marker_index(genes$symbol)]

# Soup profiles for every variant while the non-cell droplets are loaded
# (soup_profile_split() uses lo < n < hi, so inclusive [lo, hi] is passed as
# (lo - 1, hi + 1)).
soups <- lapply(setNames(variants, variants), function(v) {
  sp <- soup_profile_split(cells, noncell, soupRange = unname(ranges[[v]] + c(-1, 1)))
  n_all <- sp$nDropUMIs
  inr <- n_all >= ranges[[v]][["lo"]] & n_all <= ranges[[v]][["hi"]]
  list(soup = sp, bc = sum(inr), umis = sum(sp$profile$counts), cells_in = sum(inr[seq_len(ncol(cells))]))
})
rm(noncell); invisible(gc())

fail_rec <- function(err) list(ok = FALSE, error = err, rho = NA_real_, rhoEst = NA_real_, rhoFWHM = c(NA_real_, NA_real_),
                               cells_used = NA_integer_, excluded = "", warnings = character(), corrected = NULL)
summ <- list()
for (v in variants) {
  sv <- soups[[v]]
  reason <- if (v == "low10" && nzchar(skip_low10)) skip_low10 else
    if (sv$bc < 10000 || sv$umis < 100000) sprintf("empty soup range (%d barcodes, %.0f UMIs; design section 7 rule)", sv$bc, sv$umis) else ""
  if (nzchar(reason)) {
    sh_hb <- fail_rec(reason); sx <- fail_rec(reason)
  } else {
    sh_hb <- soupx_hb_sample(cells, sv$soup, clusters, hb_genes, rng = rng_seed(seed, 61, s))
    invisible(gc())
    sx <- soupx_auto_sample(cells, sv$soup, clusters, rng = rng_seed(seed, 60, s))
  }
  pb_hb <- if (sh_hb$ok) pb_sample(sh_hb$corrected, cell_meta) else NULL
  sh_hb$corrected <- NULL
  pb_sx <- NULL
  count_check <- c(values_above_input = NA, frac_counts_removed = NA, noninteger = NA)
  if (sx$ok) {
    if (!identical(dim(sx$corrected), dim(cells)) || !identical(colnames(sx$corrected), colnames(cells)))
      stop("SoupX output does not match the input cells")
    pb_sx <- pb_sample(sx$corrected, cell_meta)
    dd <- sx$corrected - cells
    count_check <- c(values_above_input = sum(dd@x > 0), frac_counts_removed = 1 - sum(sx$corrected) / sum(cells),
                     noninteger = sum(sx$corrected@x != round(sx$corrected@x)))
    rm(dd)
  }
  sx$corrected <- NULL
  invisible(gc())
  soup_range <- c(lo = ranges[[v]][["lo"]], hi = ranges[[v]][["hi"]], k = k, bc = sv$bc, umis = sv$umis, cells_in = sv$cells_in)
  out_file <- file.path("data/intermediate/04_sens", paste0("soupx_", v), sprintf("seed%d", seed), scenario, sprintf("sample%d.rds", s))
  res_file <- file.path("results/04_sens", paste0("soupx_", v), "per_sample", sprintf("seed%d", seed), scenario, sprintf("sample%d.csv", s))
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(res_file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(seed = seed, scenario = scenario, sample = s, group = group, variant = v, soup_range = soup_range,
               pb = list(soupx_auto = pb_sx, soupx_hb = pb_hb), soupx = sx, soupx_hb = sh_hb, count_check = count_check),
          out_file)
  row <- data.frame(seed = seed, scenario = scenario, sample = s, group = group, variant = v, t(soup_range),
                    soupx_ok = sx$ok, soupx_rho = sx$rho, soupx_rhoEst = sx$rhoEst, soupx_error = sx$error,
                    soupx_warnings = paste(sx$warnings, collapse = " | "), t(count_check),
                    soupx_hb_ok = sh_hb$ok, soupx_hb_rho = sh_hb$rho, soupx_hb_cells_used = sh_hb$cells_used,
                    soupx_hb_error = sh_hb$error, decontx_values_above_input = NA, seconds = secs())
  write.csv(row, res_file, row.names = FALSE)
  st <- function(o) if (o$ok) sprintf("ok rho %.4f", o$rho) else paste0("FAILED (", o$error, ")")
  summ[[v]] <- sprintf("  %s: range %d-%d UMIs, %d barcodes, %.0f UMIs; SoupX auto %s; SoupX Hb %s",
                       v, soup_range[["lo"]], soup_range[["hi"]], sv$bc, sv$umis, st(sx), st(sh_hb))
}
cat(sprintf("Seed %d, %s, sample %d (group %s), k = %.3f; %d s\n", seed, scenario, s, group, k, secs()),
    paste0(unlist(summ), "\n"), "Done.\n", sep = "")
if (Sys.getenv("STOP_ON_FAIL") == "1" && "peak" %in% variants) {
  r <- read.csv(file.path("results/04_sens/soupx_peak/per_sample", sprintf("seed%d", seed), scenario, sprintf("sample%d.csv", s)))
  if (!r$soupx_ok || !r$soupx_hb_ok) { message("STOP_ON_FAIL=1 and a peak-window SoupX run failed: exiting 1."); quit(status = 1) }
}
